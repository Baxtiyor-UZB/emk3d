# -*- coding: utf-8 -*-
"""
emc3d/gpu.py — linear solvers on the GPU (CuPy, FP64). v0.7.

The core (core.Solver) assembles the equations on the CPU; `solve_lin` sends the coefficients to the GPU and returns the solution.
Accuracy: all arithmetic in FP64; the solvers iterate to the same criterion as the CPU version (||r|| <= tol * ||r0||),
so the converged solution differs only at the level of the convergence criterion.

  * the 7-point matrix structure (CSR indptr/indices) is built once; afterwards only the values change
  * momentum, k, eps, c: BiCGSTAB + Jacobi preconditioner
  * pressure: CG + AMG (the pyamg smoothed aggregation hierarchy is built on the CPU and moved to the GPU;
    the coarse operators R A P are updated on the GPU at every call; smoother — weighted Jacobi, symmetric V-cycle)
"""
from __future__ import annotations
import numpy as np
import scipy.sparse as sp
import cupy as cp
import cupyx.scipy.sparse as csp

try:
    import pyamg
    HAVE_PYAMG = True
except Exception:
    HAVE_PYAMG = False


def _norm(x):
    return float(cp.linalg.norm(x))


class GPULinear:
    def __init__(self, g, nu_pre=2, nu_post=2, max_coarse=300, bicg_maxiter=2000, cg_maxiter=1000):
        self.g = g; self.N = g.N
        self.nu_pre, self.nu_post, self.max_coarse = nu_pre, nu_post, max_coarse
        self.bicg_maxiter, self.cg_maxiter = bicg_maxiter, cg_maxiter
        idx = g.idx
        pairs = [(idx[:-1], idx[1:]), (idx[1:], idx[:-1]), (idx[:, :-1], idx[:, 1:]), (idx[:, 1:], idx[:, :-1]),
                 (idx[:, :, :-1], idx[:, :, 1:]), (idx[:, :, 1:], idx[:, :, :-1])]
        rows = np.concatenate([idx.ravel()] + [r.ravel() for r, _ in pairs])
        cols = np.concatenate([idx.ravel()] + [c.ravel() for _, c in pairs])
        ids = np.arange(1, rows.size + 1, dtype=np.float64)
        A = sp.csr_matrix((ids, (rows, cols)), shape=(self.N, self.N))
        A.sort_indices()
        assert A.nnz == rows.size, "duplicate entry — invalid structure"
        self.perm_h = (A.data.astype(np.int64) - 1)          # CSR data[k] = vals[perm[k]]
        self.indptr_h, self.indices_h = A.indptr.copy(), A.indices.copy()
        self.perm = cp.asarray(self.perm_h); self.indptr = cp.asarray(A.indptr); self.indices = cp.asarray(A.indices)
        self.amg = None; self.amg_d = None; self.n_amg_setup = 0
        self.amg_rebuild_tol = 10.0; self.amg_max_age = 2000   # v0.8: aggregates rebuilt rarely; Galerkin updated at every call
        self.iters = {}

    # ------------------------------------------------------------------ matrix
    def _vals(self, aP, nb):
        aE, aW, aN, aS, aT, aB = nb
        return np.concatenate([aP.ravel(), -aE[:-1].ravel(), -aW[1:].ravel(), -aN[:, :-1].ravel(), -aS[:, 1:].ravel(),
                               -aT[:, :, :-1].ravel(), -aB[:, :, 1:].ravel()])

    def matrix_gpu(self, vals_h):
        data = cp.asarray(vals_h)[self.perm]
        return csp.csr_matrix((data, self.indices, self.indptr), shape=(self.N, self.N))

    def matrix_cpu(self, vals_h):
        return sp.csr_matrix((vals_h[self.perm_h], self.indices_h, self.indptr_h), shape=(self.N, self.N))

    # ------------------------------------------------------------------ BiCGSTAB + Jacobi
    def bicgstab(self, A, b, x, atol, maxiter):
        dg = A.diagonal(); Minv = cp.where(dg != 0, 1.0 / cp.where(dg != 0, dg, 1.0), 1.0)
        r = b - A @ x
        if _norm(r) <= atol: return x, 0, 0
        rhat = r.copy(); rho = alpha = omega = 1.0
        v = cp.zeros_like(b); p = cp.zeros_like(b)
        for i in range(1, maxiter + 1):
            rho_new = float(cp.dot(rhat, r))
            if rho_new == 0.0: return x, -1, i
            if i == 1: p = r.copy()
            else: p = r + (rho_new / rho) * (alpha / omega) * (p - omega * v)
            ph = Minv * p; v = A @ ph
            den = float(cp.dot(rhat, v))
            if den == 0.0: return x, -1, i
            alpha = rho_new / den
            s = r - alpha * v
            if _norm(s) <= atol:
                x = x + alpha * ph; return x, 0, i
            sh = Minv * s; t = A @ sh
            tt = float(cp.dot(t, t))
            omega = float(cp.dot(t, s)) / tt if tt > 0 else 0.0
            x = x + alpha * ph + omega * sh
            r = s - omega * t; rho = rho_new
            if _norm(r) <= atol: return x, 0, i
            if omega == 0.0: return x, -1, i
        return x, maxiter, maxiter

    # ------------------------------------------------------------------ AMG (pyamg hierarchy, GPU V-cycle)
    def amg_setup(self, A_h):
        ml = pyamg.smoothed_aggregation_solver(A_h, max_coarse=self.max_coarse, strength="symmetric")
        self.P = [csp.csr_matrix(lv.P.tocsr()) for lv in ml.levels[:-1]]
        self.R = [csp.csr_matrix(lv.P.T.tocsr()) for lv in ml.levels[:-1]]
        self.n_amg_setup += 1

    def _galerkin(self, A):
        A_l = [A]; pool = cp.get_default_memory_pool()
        for P, R in zip(self.P, self.R):
            AP = A_l[-1] @ P                           # first A·P (N×Nc), then R·(A·P): smaller cuSPARSE buffer
            A_l.append((R @ AP).tocsr()); del AP
            if self.N > 3_000_000: pool.free_all_blocks()   # only on large grids (memory peak)
        return A_l

    def amg_refresh(self, A):
        """Coarse operators from the current A (Galerkin), Jacobi weight (spectral radius of D^-1 A), coarse-level inverse.
        If GPU memory runs out (the cuSPARSE spgemm buffer is ~6 GB on a large grid): frees the pool and retries; if it still runs out —
        the previous coarse levels are kept (preconditioner only; CG still solves to the criterion — no effect on accuracy)."""
        pool = cp.get_default_memory_pool()
        try:
            A_l = self._galerkin(A)
        except cp.cuda.memory.OutOfMemoryError:
            pool.free_all_blocks()
            try:
                A_l = self._galerkin(A)
            except cp.cuda.memory.OutOfMemoryError:
                if getattr(self, "A_l", None) is None or len(self.A_l) < 2:
                    raise
                pool.free_all_blocks(); self.n_oom_stale = getattr(self, "n_oom_stale", 0) + 1
                self.A_l[0] = A
                dg = A.diagonal(); self.Dinv[0] = cp.where(dg != 0, 1.0 / cp.where(dg != 0, dg, 1.0), 0.0)
                return
        self.A_l = A_l
        self.Dinv = []; self.omega = []
        for Al in self.A_l[:-1]:
            dg = Al.diagonal(); Di = cp.where(dg != 0, 1.0 / cp.where(dg != 0, dg, 1.0), 0.0); self.Dinv.append(Di)   # pyamg coarse levels may have zero diagonal entries
            x = cp.random.default_rng(0).standard_normal(Al.shape[0]); x /= cp.linalg.norm(x); lam = 1.0
            for _ in range(15):
                y = Di * (Al @ x); lam = float(cp.linalg.norm(y)); x = y / max(lam, 1e-300)
            self.omega.append(4.0 / (3.0 * lam))
        Ac = self.A_l[-1].toarray()
        self.Ac_inv = cp.linalg.pinv(Ac)

    def vcycle(self, l, b):
        if l == len(self.A_l) - 1:
            return self.Ac_inv @ b
        A, Di, w = self.A_l[l], self.Dinv[l], self.omega[l]
        x = w * Di * b
        for _ in range(self.nu_pre - 1): x = x + w * Di * (b - A @ x)
        r = b - A @ x
        x = x + self.P[l] @ self.vcycle(l + 1, self.R[l] @ r)
        for _ in range(self.nu_post): x = x + w * Di * (b - A @ x)
        return x

    def pcg(self, A, b, x, atol, maxiter):
        r = b - A @ x
        if _norm(r) <= atol: return x, 0, 0
        z = self.vcycle(0, r); p = z.copy(); rz = float(cp.dot(r, z))
        for i in range(1, maxiter + 1):
            Ap = A @ p; alpha = rz / float(cp.dot(p, Ap))
            x = x + alpha * p; r = r - alpha * Ap
            if _norm(r) <= atol: return x, 0, i
            z = self.vcycle(0, r); rz_new = float(cp.dot(r, z))
            p = z + (rz_new / rz) * p; rz = rz_new
        return x, maxiter, maxiter

    # ------------------------------------------------------------------ entry point
    def solve(self, aP, nb, b, x0, tol, symmetric, key, amg_rebuild_tol=0.1):
        vals = self._vals(aP, nb)
        A = self.matrix_gpu(vals)
        on_dev = isinstance(x0, cp.ndarray)   # v0.8: no transfer if the fields are already on the GPU
        bg = cp.asarray(b.ravel()); xg = cp.asarray(x0.ravel())
        r0 = _norm(bg - A @ xg)
        if r0 == 0.0:
            return x0.copy(), 0
        atol = tol * r0
        if symmetric and HAVE_PYAMG:
            d = cp.asnumpy(aP.ravel()) if isinstance(aP, cp.ndarray) else aP.ravel()
            # the hierarchy (aggregates, P) is rebuilt rarely: the coarse operators come from the current A at every call (Galerkin),
            # the convergence criterion is always checked — this does not affect accuracy, only the number of CG iterations
            self.amg_age = getattr(self, "amg_age", 0) + 1
            if (self.amg is None or self.amg_d is None or self.amg_age > self.amg_max_age
                    or np.max(np.abs(d - self.amg_d) / np.maximum(np.abs(self.amg_d), 1e-300)) > self.amg_rebuild_tol):
                self.amg_setup(self.matrix_cpu(cp.asnumpy(vals) if isinstance(vals, cp.ndarray) else vals)); self.amg = True; self.amg_d = d.copy(); self.amg_age = 0
            self.amg_refresh(A)
            x, info, n = self.pcg(A, bg, xg, atol, self.cg_maxiter)
        else:
            x, info, n = self.bicgstab(A, bg, xg, atol, self.bicg_maxiter)
        self.iters[key] = self.iters.get(key, 0) + n
        return (x.reshape(x0.shape) if on_dev else cp.asnumpy(x).reshape(x0.shape)), info
