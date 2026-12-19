#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
emc3d/core.py — 3D steady RANS k–ε core (EMC project, 3D paper); v0.9: Kato–Launder, rough ground (z0), top shear stress
=======================================================================
Three-dimensional extension of the 2D FV scheme verified in the authors' earlier 2D paper (Computation, 2026).

  * structured non-uniform Cartesian grid, collocated finite volumes, buildings — blocked cells
  * SIMPLE + Rhie–Chow face velocities; implicit upwind + deferred-correction TVD(van Leer)/QUICK/ROUND-A+
  * standard k–ε + wall functions (6 directions), wall P_k formula — the correct form from the authors' earlier 2D paper
  * direction-adaptive open boundaries: depending on the wind angle θ, each lateral face
    becomes inflow / outflow / symmetry
  * passive scalar (conservative, M-matrix), mass balance diagnostics
  * linear solvers: BiCGSTAB+ILU (momentum, k, ε, c), pyamg or CG+ILU (pressure)

All arrays are in (nx, ny, nz) order; face arrays: Fx (nx+1,ny,nz), Fy (nx,ny+1,nz), Fz (nx,ny,nz+1).
"""
from __future__ import annotations
import os
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

try:
    import pyamg  # noqa
    HAVE_PYAMG = True
except Exception:
    HAVE_PYAMG = False

# --------------------------------------------------------------------------- constants
CMU, C1, C2, SIGK, SIGE = 0.09, 1.44, 1.92, 1.0, 1.3
KAPPA, EWALL = 0.41, 9.793
SCT = 0.7
YPLUS_LAM = 11.63


# --------------------------------------------------------------------------- grid
def stretch(x0, x1, d0, ratio, exact=False):
    """Faces from x0 towards x1, starting with step d0 and growing geometrically (until x1 is reached).
    exact=True: the last cell is not truncated — the growth factor (around <= ratio) is chosen so that x1 is reached exactly (v0.6)."""
    sgn = 1.0 if x1 > x0 else -1.0
    if exact:
        L = abs(x1 - x0)
        n = max(1, int(round(np.log(1 + L * (ratio - 1) / d0) / np.log(ratio))))
        if n * d0 >= L:
            return np.linspace(x0, x1, max(1, int(round(L / d0))) + 1)
        f = lambda q: d0 * (q ** n - 1) / (q - 1) - L
        lo, hi = 1.0 + 1e-9, 2.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if f(mid) > 0: hi = mid
            else: lo = mid
        q = 0.5 * (lo + hi)
        xs = x0 + sgn * np.concatenate([[0.0], np.cumsum(d0 * q ** np.arange(n))])
        xs[-1] = x1
        return xs
    xs = [x0]; d = d0
    while (x1 - xs[-1]) * sgn > 1e-12:
        xs.append(xs[-1] + sgn * d); d *= ratio
    xs[-1] = x1
    return np.array(xs)


def uniform(x0, x1, n):
    return np.linspace(x0, x1, n + 1)


class Grid:
    def __init__(self, xf, yf, zf):
        self.xf, self.yf, self.zf = map(np.asarray, (xf, yf, zf))
        self.nx, self.ny, self.nz = len(xf) - 1, len(yf) - 1, len(zf) - 1
        self.dx, self.dy, self.dz = np.diff(xf), np.diff(yf), np.diff(zf)
        self.xc = 0.5 * (self.xf[1:] + self.xf[:-1])
        self.yc = 0.5 * (self.yf[1:] + self.yf[:-1])
        self.zc = 0.5 * (self.zf[1:] + self.zf[:-1])
        self.DX = self.dx[:, None, None] * np.ones((1, self.ny, self.nz))
        self.DY = self.dy[None, :, None] * np.ones((self.nx, 1, self.nz))
        self.DZ = self.dz[None, None, :] * np.ones((self.nx, self.ny, 1))
        self.V = self.DX * self.DY * self.DZ
        # face areas (A) — shaped like the face arrays
        self.Ax = (self.dy[:, None] * self.dz[None, :])[None, :, :] * np.ones((self.nx + 1, 1, 1))
        self.Ay = (self.dx[:, None] * self.dz[None, :])[:, None, :] * np.ones((1, self.ny + 1, 1))
        self.Az = (self.dx[:, None] * self.dy[None, :])[:, :, None] * np.ones((1, 1, self.nz + 1))
        # distance between cell centres (interior faces) and half a cell for boundary faces
        self.dxc = np.empty(self.nx + 1); self.dxc[1:-1] = np.diff(self.xc); self.dxc[0] = 0.5 * self.dx[0]; self.dxc[-1] = 0.5 * self.dx[-1]
        self.dyc = np.empty(self.ny + 1); self.dyc[1:-1] = np.diff(self.yc); self.dyc[0] = 0.5 * self.dy[0]; self.dyc[-1] = 0.5 * self.dy[-1]
        self.dzc = np.empty(self.nz + 1); self.dzc[1:-1] = np.diff(self.zc); self.dzc[0] = 0.5 * self.dz[0]; self.dzc[-1] = 0.5 * self.dz[-1]
        self.N = self.nx * self.ny * self.nz
        self.idx = np.arange(self.N).reshape(self.nx, self.ny, self.nz)
        self.solid = np.zeros((self.nx, self.ny, self.nz), bool)

    def set_solid(self, mask):
        self.solid = np.asarray(mask, bool).copy()
        self.fluid = ~self.solid
        s = self.solid; f = self.fluid
        nx, ny, nz = self.nx, self.ny, self.nz
        # interior face mask: does the face touch a solid cell (no convection/diffusion)
        self.sx = np.zeros((nx + 1, ny, nz), bool); self.sx[1:-1] = s[1:] | s[:-1]
        self.sy = np.zeros((nx, ny + 1, nz), bool); self.sy[:, 1:-1] = s[:, 1:] | s[:, :-1]
        self.sz = np.zeros((nx, ny, nz + 1), bool); self.sz[:, :, 1:-1] = s[:, :, 1:] | s[:, :, :-1]
        # wall faces as seen from the fluid cell (internal solid blocks)
        self.wE = np.zeros_like(s); self.wE[:-1] = f[:-1] & s[1:]
        self.wW = np.zeros_like(s); self.wW[1:] = f[1:] & s[:-1]
        self.wN = np.zeros_like(s); self.wN[:, :-1] = f[:, :-1] & s[:, 1:]
        self.wS = np.zeros_like(s); self.wS[:, 1:] = f[:, 1:] & s[:, :-1]
        self.wT = np.zeros_like(s); self.wT[:, :, :-1] = f[:, :, :-1] & s[:, :, 1:]
        self.wB = np.zeros_like(s); self.wB[:, :, 1:] = f[:, :, 1:] & s[:, :, :-1]


# --------------------------------------------------------------------------- helpers
def face_avg_x(phi):
    return 0.5 * (phi[1:] + phi[:-1])


def face_avg_y(phi):
    return 0.5 * (phi[:, 1:] + phi[:, :-1])


def face_avg_z(phi):
    return 0.5 * (phi[:, :, 1:] + phi[:, :, :-1])


def vanleer(r):
    return (r + np.abs(r)) / (1.0 + np.abs(r))


def round_aplus(zc):
    """ROUND-A+ normalised face value (Deng 2023, J. Comput. Phys. 481, 112052, Eq. 7.7; as in RoundFunction.c of
    github.com/ROUNDschemes/1DROUND). zc: normalised upwind-cell value; outside (0, 1) the scheme is first-order upwind."""
    g = zc.copy()
    q = (zc - 0.5) ** 4
    w1 = 1.0 / (1.0 + 1100.0 * q) ** 2; w2 = 1.0 / (1.0 + 800.0 * q) ** 2
    lo = (zc > 0.0) & (zc <= 0.5); hi = (zc > 0.5) & (zc < 1.0)
    third = 1.0 / 3.0 + 5.0 / 6.0 * zc          # third-order upwind-biased reconstruction
    g = np.where(lo, np.minimum(third * w1 + 2.0 * zc * (1.0 - w1), 2.0 * zc), g)
    g = np.where(hi, np.minimum(third * w2 + (0.15 * zc + 0.85) * (1.0 - w2), 0.15 * zc + 0.85), g)
    return g


def ho_face(phi, F, axis, scheme):
    """High-order face value at interior faces (along axis). F: interior face fluxes (n-1 of them)."""
    ph = np.moveaxis(phi, axis, 0)
    Fm = np.moveaxis(F, axis, 0)
    n = ph.shape[0]
    P = ph[:-1]; E = ph[1:]
    pos = Fm >= 0
    U = np.where(pos, P, E); D = np.where(pos, E, P)
    UU = U.copy()
    if n > 2:
        # face i (P=i, E=i+1): pos → UU = ph[i-1] (i>=1); otherwise UU = ph[i+2] (i<=n-3)
        UU[1:] = np.where(pos[1:], ph[:-2], UU[1:])
        UU[:-1] = np.where(~pos[:-1], ph[2:], UU[:-1])
    denom = D - U; small = np.abs(denom) < 1e-30
    if scheme == "tvd":
        r = np.where(small, 1.0, (U - UU) / np.where(small, 1.0, denom))
        f = U + 0.5 * vanleer(r) * (D - U)
    elif scheme == "round":
        den = D - UU; sm = np.abs(den) < 1e-30
        zc = np.where(sm, 0.0, (U - UU) / np.where(sm, 1.0, den))
        f = UU + round_aplus(zc) * (D - UU)
        f = np.where(sm, U, f)
    elif scheme == "quick":
        f = 0.375 * D + 0.75 * U - 0.125 * UU
    else:
        f = U
    return np.moveaxis(f, 0, axis)


# --------------------------------------------------------------------------- boundary types
INLET, OUTLET, WALL, SYMM = "inlet", "outlet", "wall", "symmetry"
FACES = ("xm", "xp", "ym", "yp", "zm", "zp")


def wind_bcs(theta_deg, tol=1e-6):
    """Types of the lateral faces for wind angle θ (from the x axis, in degrees)."""
    cx, cy = np.cos(np.radians(theta_deg)), np.sin(np.radians(theta_deg))
    bc = {"zm": WALL, "zp": SYMM}
    bc["xm"] = INLET if cx > tol else (OUTLET if cx < -tol else SYMM)
    bc["xp"] = INLET if cx < -tol else (OUTLET if cx > tol else SYMM)
    bc["ym"] = INLET if cy > tol else (OUTLET if cy < -tol else SYMM)
    bc["yp"] = INLET if cy < -tol else (OUTLET if cy > tol else SYMM)
    return bc


# --------------------------------------------------------------------------- solver
class Solver:
    def __init__(self, g: Grid, rho=1.204, nu=1.5e-5, scheme="tvd", turbulence=True, bcs=None,
                 lin_tol=0.05, verbose=True, eps_mode="fix", backend=None, turb_model=None):
        # v0.7: eps_mode defaults to "fix" — "post" (solve, then overwrite the wall cell) makes the converged solution
        # depend on the linear solver tolerance (cube b/8: X_R/b 2.08–2.18); with "fix", CPU = GPU to 8 digits.
        self.g = g; self.rho = rho; self.nu = nu; self.scheme = scheme
        self.turb = turbulence; self.lin_tol = lin_tol; self.verbose = verbose
        self.bc = dict(bcs or {"xm": INLET, "xp": OUTLET, "ym": SYMM, "yp": SYMM, "zm": WALL, "zp": SYMM})
        nx, ny, nz = g.nx, g.ny, g.nz
        z = np.zeros((nx, ny, nz))
        self.u, self.v, self.w, self.p = z.copy(), z.copy(), z.copy(), z.copy()
        self.k, self.eps, self.c = z.copy() + 1e-10, z.copy() + 1e-10, z.copy()
        self.mut = z.copy()
        # boundary values (Dirichlet): for each face a 2D array (face-sized) or None
        self.bval = {f: {} for f in FACES}
        # wall velocity (moving lid, etc.)
        self.wall_vel = {f: (0.0, 0.0, 0.0) for f in FACES}
        self.Fx = np.zeros((nx + 1, ny, nz)); self.Fy = np.zeros((nx, ny + 1, nz)); self.Fz = np.zeros((nx, ny, nz + 1))
        self.hist = []
        self._pamg = None
        self.eps_mode = eps_mode
        # v0.9 (merge): the turbulence model can also be set in the constructor ("std" = "ske") or via EMC3D_TURB;
        # as before, it can also be set as an attribute (s.turb_model = "kl")
        tm = turb_model or os.environ.get("EMC3D_TURB")
        if tm is not None:
            self.turb_model = {"std": "ske"}.get(tm, tm)
            assert self.turb_model in ("ske", "kl"), self.turb_model
        # v0.7: GPU (CuPy, FP64) linear solvers — backend="gpu" or environment variable EMC3D_BACKEND=gpu
        self.gpu = None
        if (backend or os.environ.get("EMC3D_BACKEND", "cpu")) == "gpu":
            from .gpu import GPULinear
            self.gpu = GPULinear(g)

    # ----------------------------------------------------------------- v0.8: full GPU (assembly too)
    @property
    def xp(self):
        """Current array module: cupy during a GPU computation, otherwise numpy."""
        if getattr(self, "_on_dev", False):
            import cupy
            return cupy
        return np

    _HOST_ONLY = ("g", "gpu", "_ilu", "_ilu_it", "_pamg", "_pamg_d", "hist", "lin_stats", "bc", "wall_vel")

    def _conv(self, obj, f):
        if isinstance(obj, dict):
            return {k: self._conv(v, f) for k, v in obj.items()}
        return f(obj)

    def _to_device(self):
        """Move the state (fields, fluxes, boundary values) and the grid arrays to the GPU (v0.8)."""
        if self.gpu is None or getattr(self, "_on_dev", False) or self.g.N < getattr(self, "gpu_assemble_min_N", 50000):
            return   # small problem: assembly on the CPU (GPU kernel-launch overhead dominates; channel nz=32: 723 s → 2052 s),
                     # the linear solver still runs on the GPU for N >= 12000 (v0.7 mode)
        import cupy as cp
        dev = lambda a: cp.asarray(a) if isinstance(a, np.ndarray) else a
        for k, v in list(self.g.__dict__.items()):
            if isinstance(v, np.ndarray): setattr(self.g, k, cp.asarray(v))
        for k, v in list(self.__dict__.items()):
            if k not in self._HOST_ONLY: self.__dict__[k] = self._conv(v, dev)
        self._on_dev = True

    def _to_host(self):
        if not getattr(self, "_on_dev", False):
            return
        import cupy as cp
        host = lambda a: cp.asnumpy(a) if isinstance(a, cp.ndarray) else a
        for k, v in list(self.g.__dict__.items()):
            if isinstance(v, cp.ndarray): setattr(self.g, k, cp.asnumpy(v))
        for k, v in list(self.__dict__.items()):
            if k not in self._HOST_ONLY: self.__dict__[k] = self._conv(v, host)
        self._on_dev = False

    # ----------------------------------------------------------------- boundary helpers
    def set_inlet(self, face, u=None, v=None, w=None, k=None, eps=None, c=0.0):
        """Inflow values: face-sized arrays (or scalars)."""
        shp = self._face_shape(face)
        for name, val in (("u", u), ("v", v), ("w", w), ("k", k), ("eps", eps), ("c", c)):
            if val is None:
                val = 0.0
            self.bval[face][name] = np.broadcast_to(np.asarray(val, float), shp).copy()
        self.bc[face] = INLET

    def _face_shape(self, face):
        g = self.g
        return {"xm": (g.ny, g.nz), "xp": (g.ny, g.nz), "ym": (g.nx, g.nz), "yp": (g.nx, g.nz),
                "zm": (g.nx, g.ny), "zp": (g.nx, g.ny)}[face]

    def _bslice(self, face, arr):
        """View of the cell layer adjacent to the boundary."""
        return {"xm": arr[0], "xp": arr[-1], "ym": arr[:, 0], "yp": arr[:, -1], "zm": arr[:, :, 0], "zp": arr[:, :, -1]}[face]

    def _bset(self, face, arr, val):
        if face == "xm": arr[0] = val
        elif face == "xp": arr[-1] = val
        elif face == "ym": arr[:, 0] = val
        elif face == "yp": arr[:, -1] = val
        elif face == "zm": arr[:, :, 0] = val
        else: arr[:, :, -1] = val

    def _bA(self, face):
        g = self.g
        return {"xm": g.Ax[0], "xp": g.Ax[-1], "ym": g.Ay[:, 0], "yp": g.Ay[:, -1], "zm": g.Az[:, :, 0], "zp": g.Az[:, :, -1]}[face]

    def _bdist(self, face):
        g = self.g
        return {"xm": 0.5 * g.DX[0], "xp": 0.5 * g.DX[-1], "ym": 0.5 * g.DY[:, 0], "yp": 0.5 * g.DY[:, -1],
                "zm": 0.5 * g.DZ[:, :, 0], "zp": 0.5 * g.DZ[:, :, -1]}[face]

    def _normal_comp(self, face):
        return {"xm": "u", "xp": "u", "ym": "v", "yp": "v", "zm": "w", "zp": "w"}[face]

    def _bfluid(self, face):
        return self._bslice(face, self.g.fluid)

    def init_fields(self):
        """Spread the inflow profiles over the whole domain (initial guess)."""
        g = self.g
        for f in FACES:
            if self.bc[f] == INLET:
                bv = self.bval[f]
                for name, arr in (("u", self.u), ("v", self.v), ("w", self.w), ("k", self.k), ("eps", self.eps)):
                    val = bv[name]
                    if f in ("xm", "xp"): arr[:] = val[None, :, :]
                    elif f in ("ym", "yp"): arr[:] = val[:, None, :]
                    else: arr[:] = val[:, :, None]
                break
        for arr in (self.u, self.v, self.w): arr[g.solid] = 0
        self.k = np.maximum(self.k, 1e-10); self.eps = np.maximum(self.eps, 1e-10)
        self.update_mut()
        self.face_fluxes_from_cells()

    def face_fluxes_from_cells(self):
        g = self.g; rho = self.rho
        self.Fx[1:-1] = rho * face_avg_x(self.u) * g.Ax[1:-1]
        self.Fy[:, 1:-1] = rho * face_avg_y(self.v) * g.Ay[:, 1:-1]
        self.Fz[:, :, 1:-1] = rho * face_avg_z(self.w) * g.Az[:, :, 1:-1]
        self.Fx[g.sx] = 0; self.Fy[g.sy] = 0; self.Fz[g.sz] = 0
        self.boundary_fluxes()

    def boundary_fluxes(self):
        """Mass fluxes on boundary faces (inflow — prescribed, outflow — from the cell, all others 0)."""
        g = self.g; rho = self.rho
        comp = {"u": self.u, "v": self.v, "w": self.w}
        for f in FACES:
            A = self._bA(f); n = self._normal_comp(f)
            sign = -1.0 if f.endswith("m") else 1.0   # outward normal direction: xm → -x
            if self.bc[f] == INLET:
                un = self.bval[f][n]
                flux = rho * un * A * sign      # outgoing positive
            elif self.bc[f] == OUTLET:
                flux = rho * self._bslice(f, comp[n]) * A * sign
                flux = np.maximum(flux, 0.0)   # no backflow allowed at the outflow
            else:
                flux = np.zeros_like(A)
            flux = np.where(self._bfluid(f), flux, 0.0)
            self._set_bflux(f, flux)
        # global mass balance: match the outflow flux to the inflow
        fin = 0.0; fout = 0.0
        for f in FACES:
            fl = self._get_bflux(f)
            if self.bc[f] == INLET: fin += -float(fl.sum())
            elif self.bc[f] == OUTLET: fout += float(fl.sum())
        if fout > 1e-30 and fin > 0 and getattr(self, "outlet_mode", "pressure") == "mass":
            for f in FACES:
                if self.bc[f] == OUTLET:
                    self._set_bflux(f, self._get_bflux(f) * fin / fout)
        self.mass_in = fin

    def _set_bflux(self, f, flux):
        """Face flux from the 'outgoing positive' convention to the array convention (positive x, y, z direction)."""
        if f == "xm": self.Fx[0] = -flux
        elif f == "xp": self.Fx[-1] = flux
        elif f == "ym": self.Fy[:, 0] = -flux
        elif f == "yp": self.Fy[:, -1] = flux
        elif f == "zm": self.Fz[:, :, 0] = -flux
        else: self.Fz[:, :, -1] = flux

    def _get_bflux(self, f):
        if f == "xm": return -self.Fx[0]
        if f == "xp": return self.Fx[-1]
        if f == "ym": return -self.Fy[:, 0]
        if f == "yp": return self.Fy[:, -1]
        if f == "zm": return -self.Fz[:, :, 0]
        return self.Fz[:, :, -1]

    # ----------------------------------------------------------------- turbulence
    def update_mut(self):
        if not self.turb:
            self.mut[:] = 0.0; return
        k = np.maximum(self.k, 1e-12); e = np.maximum(self.eps, 1e-12)
        self.mut = self.rho * CMU * k ** 2 / e
        self.mut[self.g.solid] = 0.0
        self.mut = np.minimum(self.mut, getattr(self, "mut_cap", 1e5) * self.rho * self.nu)   # mut_cap: limit on mu_t/mu (v0.6: configurable)

    def wall_coeff(self, y):
        """Wall function: linear coefficient tau_w/u_t, u_tau, y+ (y: distance to the wall, per cell)."""
        rho, nu = self.rho, self.nu
        if self.turb:
            kP = np.maximum(self.k, 1e-12)
            ustar = CMU ** 0.25 * np.sqrt(kP)
        else:
            ustar = np.zeros_like(y)
        yplus = np.maximum(ustar * y / nu, 1e-9)
        lam = yplus < YPLUS_LAM
        coef = np.where(lam, rho * nu / np.maximum(y, 1e-30), rho * ustar * KAPPA / np.log(np.maximum(EWALL * yplus, 1.0001)))
        return coef, ustar, yplus

    # ----------------------------------------------------------------- wall sources
    def wall_sources(self):
        """Wall sources for momentum (Sp, Sc) and data for the wall-adjacent cells.
        Returns: dict comp -> (Sp, Sc); ywall (distance to the nearest wall); tauw*ut (for P_k)."""
        g = self.g; nx, ny, nz = g.nx, g.ny, g.nz
        Sp = {c: self.xp.zeros((nx, ny, nz)) for c in "uvw"}
        Sc = {c: self.xp.zeros((nx, ny, nz)) for c in "uvw"}
        ywall = self.xp.full((nx, ny, nz), np.inf)
        Pk_wall = self.xp.zeros((nx, ny, nz)); nw = self.xp.zeros((nx, ny, nz))
        comps = {"u": self.u, "v": self.v, "w": self.w}
        # list: (mask, distance, area, normal component, wall velocity)
        items = []
        # internal solid blocks
        items += [(g.wE, 0.5 * g.DX, g.DY * g.DZ, "u", (0, 0, 0)), (g.wW, 0.5 * g.DX, g.DY * g.DZ, "u", (0, 0, 0)),
                  (g.wN, 0.5 * g.DY, g.DX * g.DZ, "v", (0, 0, 0)), (g.wS, 0.5 * g.DY, g.DX * g.DZ, "v", (0, 0, 0)),
                  (g.wT, 0.5 * g.DZ, g.DX * g.DY, "w", (0, 0, 0)), (g.wB, 0.5 * g.DZ, g.DX * g.DY, "w", (0, 0, 0))]
        # domain boundaries of wall type
        for f in FACES:
            if self.bc[f] != WALL: continue
            m = self.xp.zeros((nx, ny, nz), bool); self._bset(f, m, True); m &= g.fluid
            dist = self.xp.zeros((nx, ny, nz)); self._bset(f, dist, self._bdist(f))
            A = self.xp.zeros((nx, ny, nz)); self._bset(f, A, self._bA(f))
            items.append((m, dist, A, self._normal_comp(f), self.wall_vel[f], f))
        wv = {"u": 0, "v": 1, "w": 2}
        z0g = getattr(self, "ground_z0", None)   # v0.9: rough ground (domain bottom 'zm' only); building walls/roofs are smooth
        for item in items:
            m, dist, A, ncomp, vel = item[:5]; face = item[5] if len(item) > 5 else None
            if not m.any(): continue
            if face == "zm" and z0g is not None and self.turb:   # z0g: scalar or (nx, ny, 1) array (z0 varying by zone)
                # wall function consistent with Richards & Hoxey (1993): u = u*/kappa ln((z+z0)/z0), u* = Cmu^1/4 k^1/2;
                # tau_w = rho kappa u* u_P / ln((z_P+z0)/z0);  eps_P = u*^3/(kappa (z_P+z0));  P_k = tau_w u*/(kappa (z_P+z0))
                ustar = CMU ** 0.25 * np.sqrt(np.maximum(self.k, 1e-12))
                dist = dist + z0g                       # effective distance (for eps and P_k)
                coef = self.rho * KAPPA * ustar / np.log(np.where(m, dist, 2.0 * z0g) / z0g)
                dist_n = np.maximum(dist - z0g, 1e-30)  # geometric distance for the normal component
            else:
                coef, ustar, yplus = self.wall_coeff(np.where(m, dist, 1.0)); dist_n = dist
            for cname in "uvw":
                if cname == ncomp:
                    # normal component: laminar linear (Dirichlet) — small contribution
                    cf = self.rho * self.nu / np.maximum(dist_n, 1e-30)
                else:
                    cf = coef
                Sp[cname] -= np.where(m, cf * A, 0.0)
                Sc[cname] += np.where(m, cf * A * vel[wv[cname]], 0.0)
            # wall P_k formula (authors' earlier 2D paper, corrected): tau_w * u_tau / (kappa * y_P) [per unit volume]
            ut2 = sum((comps[cn] - vel[wv[cn]]) ** 2 for cn in "uvw" if cn != ncomp)
            tauw = coef * np.sqrt(ut2)
            Pk_wall += np.where(m, tauw * ustar / (KAPPA * np.maximum(dist, 1e-30)), 0.0)
            nw += m
            ywall = np.where(m & (dist < ywall), dist, ywall)
        tt = getattr(self, "top_tau", None)   # v0.9: prescribed shear stress at the top boundary (tau_x, tau_y), Pa — for an equilibrium ABL
        if tt is not None and self.bc["zp"] == SYMM:
            Atop = self._bA("zp")
            Sc["u"][:, :, -1] += tt[0] * Atop; Sc["v"][:, :, -1] += tt[1] * Atop
        return Sp, Sc, ywall, Pk_wall, nw > 0

    # ----------------------------------------------------------------- generic equation
    def assemble(self, phi, Gam, Sc, Sp, name, alpha, fix=None, fixval=None, dirichlet_walls=False):
        """7-point equation: aP phi_P = sum anb phi_nb + b. name: 'u','v','w','k','eps','c'."""
        g = self.g; nx, ny, nz = g.nx, g.ny, g.nz
        Z = lambda: self.xp.zeros((nx, ny, nz))
        aE, aW, aN, aS, aT, aB = Z(), Z(), Z(), Z(), Z(), Z()
        b = Sc * g.V; aP = -Sp * g.V
        # diffusion (harmonic mean) at interior faces
        if getattr(self, "gamma_face", "arith") == "harmonic":
            Gx = 2 * Gam[1:] * Gam[:-1] / np.maximum(Gam[1:] + Gam[:-1], 1e-30)
            Gy = 2 * Gam[:, 1:] * Gam[:, :-1] / np.maximum(Gam[:, 1:] + Gam[:, :-1], 1e-30)
            Gz = 2 * Gam[:, :, 1:] * Gam[:, :, :-1] / np.maximum(Gam[:, :, 1:] + Gam[:, :, :-1], 1e-30)
        else:   # arithmetic mean (same as the code of the authors' earlier 2D paper; more accurate near walls, where ν_t varies linearly)
            Gx = face_avg_x(Gam); Gy = face_avg_y(Gam); Gz = face_avg_z(Gam)
        Dx = Gx * g.Ax[1:-1] / g.dxc[1:-1][:, None, None]
        Dy = Gy * g.Ay[:, 1:-1] / g.dyc[1:-1][None, :, None]
        Dz = Gz * g.Az[:, :, 1:-1] / g.dzc[1:-1][None, None, :]
        Fx, Fy, Fz = self.Fx[1:-1], self.Fy[:, 1:-1], self.Fz[:, :, 1:-1]
        sx, sy, sz = g.sx[1:-1], g.sy[:, 1:-1], g.sz[:, :, 1:-1]
        Dx = np.where(sx, 0, Dx); Dy = np.where(sy, 0, Dy); Dz = np.where(sz, 0, Dz)
        Fx = np.where(sx, 0, Fx); Fy = np.where(sy, 0, Fy); Fz = np.where(sz, 0, Fz)
        aE[:-1] += Dx + np.maximum(-Fx, 0); aW[1:] += Dx + np.maximum(Fx, 0)
        aN[:, :-1] += Dy + np.maximum(-Fy, 0); aS[:, 1:] += Dy + np.maximum(Fy, 0)
        aT[:, :, :-1] += Dz + np.maximum(-Fz, 0); aB[:, :, 1:] += Dz + np.maximum(Fz, 0)
        # convection "sum F" term: aP = sum anb + (sum F_out - sum F_in) — stability where continuity is not satisfied
        netF = Z()
        netF[:-1] += Fx; netF[1:] -= Fx
        netF[:, :-1] += Fy; netF[:, 1:] -= Fy
        netF[:, :, :-1] += Fz; netF[:, :, 1:] -= Fz
        # boundary faces
        for f in FACES:
            typ = self.bc[f]; A = self._bA(f); dist = self._bdist(f)
            fl_out = self._get_bflux(f)                       # outgoing positive
            GamB = self._bslice(f, Gam)
            bP = self._bslice(f, aP); bb = self._bslice(f, b)
            if typ == INLET:
                val = self.bval[f].get(name, np.zeros_like(A))
                if name in ("u", "v", "w", "k", "eps", "c"):
                    pass
                Din = GamB * A / dist
                a_in = Din + np.maximum(-fl_out, 0)
                bP += a_in; bb += a_in * val
                bP += fl_out  # (sum F) term: at the inflow fl_out<0 → aP decreases, but together with -fl_out in a_in the sum is 0 (upwind)
                # The two lines above together: aP += Din + |F_in| - |F_in| = Din; b += (Din+|F_in|) val
                # — upwind convection: F_in*val goes to b, nothing to aP. Left as is.
            elif typ == OUTLET:
                # zero gradient, upwind: phi_f = phi_P; convective contribution aP += F_out, netF += F_out → total 0 (below)
                netF_b = self._bslice(f, netF); netF_b += fl_out
            elif typ == WALL:
                if name in ("k", "c"):
                    pass      # zero flux
                elif name == "eps":
                    pass      # fixed in the wall cell (fix)
                else:
                    pass      # momentum: wall source via Sp (wall_sources)
                if dirichlet_walls and name in ("u", "v", "w"):
                    pass
            elif typ == SYMM:
                # normal component: 0 (Dirichlet, via diffusion); others: zero gradient
                if name == self._normal_comp(f):
                    Dn = GamB * A / dist
                    bP += Dn
        aP += aE + aW + aN + aS + aT + aB + netF
        # internal note on inflow: inflow-face correction in the (sum F) term: at the inflow fl_out<0 was added (bP += fl_out) —
        # this is consistent with netF (outflow positive, inflow negative) — the sum with +|F| in a_in is 0 → correct upwind.
        # deferred correction
        if self.scheme != "upwind" and name != "eps_nocorr":
            fx = ho_face(phi, Fx, 0, self.scheme); fy = ho_face(phi, Fy, 1, self.scheme); fz = ho_face(phi, Fz, 2, self.scheme)
            ux = np.where(Fx >= 0, phi[:-1], phi[1:]); uy = np.where(Fy >= 0, phi[:, :-1], phi[:, 1:]); uz = np.where(Fz >= 0, phi[:, :, :-1], phi[:, :, 1:])
            cx = Fx * (ux - fx); cy = Fy * (uy - fy); cz = Fz * (uz - fz)
            b[:-1] += cx; b[1:] -= cx
            b[:, :-1] += cy; b[:, 1:] -= cy
            b[:, :, :-1] += cz; b[:, :, 1:] -= cz
        # solid cells
        big = 1e30; s = g.solid
        aP[s] = big; b[s] = 0.0
        for a in (aE, aW, aN, aS, aT, aB): a[s] = 0.0
        if fix is not None:
            aP[fix] = big; b[fix] = big * fixval[fix]
            for a in (aE, aW, aN, aS, aT, aB): a[fix] = 0.0
        aPr = aP / alpha
        b = b + (1 - alpha) * aPr * phi
        return aPr, (aE, aW, aN, aS, aT, aB), b, aP

    # ----------------------------------------------------------------- linear system
    def matrix(self, aP, nb):
        g = self.g; idx = g.idx; aE, aW, aN, aS, aT, aB = nb
        rows = [idx.ravel()]; cols = [idx.ravel()]; vals = [aP.ravel()]
        def add(r, c, v):
            rows.append(r.ravel()); cols.append(c.ravel()); vals.append(-v.ravel())
        add(idx[:-1], idx[1:], aE[:-1]); add(idx[1:], idx[:-1], aW[1:])
        add(idx[:, :-1], idx[:, 1:], aN[:, :-1]); add(idx[:, 1:], idx[:, :-1], aS[:, 1:])
        add(idx[:, :, :-1], idx[:, :, 1:], aT[:, :, :-1]); add(idx[:, :, 1:], idx[:, :, :-1], aB[:, :, 1:])
        A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(g.N, g.N))
        return A

    @staticmethod
    def stencil_mv(aP, nb, phi):
        """A @ phi (7-point), without building the matrix: aP phi_P - sum a_nb phi_nb."""
        aE, aW, aN, aS, aT, aB = nb
        r = aP * phi
        r[:-1] -= aE[:-1] * phi[1:]; r[1:] -= aW[1:] * phi[:-1]
        r[:, :-1] -= aN[:, :-1] * phi[:, 1:]; r[:, 1:] -= aS[:, 1:] * phi[:, :-1]
        r[:, :, :-1] -= aT[:, :, :-1] * phi[:, :, 1:]; r[:, :, 1:] -= aB[:, :, 1:] * phi[:, :, :-1]
        return r

    def _stat(self, name, flag):
        """Counter of linear-solver non-convergence events."""
        if flag:
            if not hasattr(self, "lin_stats"): self.lin_stats = {}
            self.lin_stats[name] = self.lin_stats.get(name, 0) + 1

    def solve_lin(self, aP, nb, b, x0, tol=None, symmetric=False, maxiter=200, key=None):
        """Linear system.
        Momentum/k/ε/c: BiCGSTAB + ILU(0..) preconditioner; the ILU is rebuilt every `pc_rebuild` iterations
        (the coefficients change slowly) and cached by `key`. Tolerance — relative to the initial residual.
        Pressure (symmetric=True): pyamg AMG + CG, the hierarchy is reused as well; without pyamg, CG + ILU."""
        g = self.g
        # aP=1e30 rows (solid/fixed cells): rescaled without changing the solution; otherwise
        # r0 ~ 1e21, and the tolerance criterion relative to r0 stops the solver immediately (v0.4 fix).
        stiff = aP >= 1e20
        if stiff.any() and not stiff.all():
            scale = np.median(aP[~stiff]); b = b.copy(); b[stiff] *= scale / aP[stiff]
            aP = aP.copy(); aP[stiff] = scale
        tol = tol or self.lin_tol
        if self.gpu is not None and g.N >= 12000:   # v0.7: GPU (FP64), the same relative tolerance criterion
            x, info = self.gpu.solve(aP, nb, b, x0, tol, symmetric, key or ("p" if symmetric else "x"),
                                     getattr(self, "amg_rebuild_tol", 0.1))
            self._stat(f"{key or 'p'}_nonconv", info != 0)
            return x
        A = self.matrix(aP, nb)
        rhs = b.ravel()
        if g.N < 12000:
            return spla.spsolve(A.tocsc(), rhs).reshape(g.nx, g.ny, g.nz)
        it = len(self.hist); rebuild = getattr(self, "pc_rebuild", 25)  # v0.4: periodic rebuild + immediate rebuild on non-convergence (below)
        x0r = x0.ravel(); r0 = np.linalg.norm(rhs - A @ x0r)
        if r0 == 0:
            return x0.copy()
        if symmetric and HAVE_PYAMG:
            # The hierarchy is only a preconditioner: the system is always solved with the current A. Solving with the old hierarchy itself
            # (ml.solve) gave the pressure correction with stale coefficients and made the k-e run blow up (v0.2).
            rtol_amg = getattr(self, "amg_rebuild_tol", 0.1)
            d = aP.ravel()
            if (self._pamg is None or getattr(self, "_pamg_d", None) is None
                    or np.max(np.abs(d - self._pamg_d) / np.maximum(np.abs(self._pamg_d), 1e-300)) > rtol_amg):
                self._pamg = pyamg.smoothed_aggregation_solver(A.tocsr(), max_coarse=300, strength="symmetric")
                self._pamg_d = d.copy()
                self.n_amg_setup = getattr(self, "n_amg_setup", 0) + 1
            x, info = spla.cg(A, rhs, x0=x0r, rtol=1e-12, atol=tol * r0, maxiter=maxiter, M=self._pamg.aspreconditioner())
            self._stat("p_nonconv", info != 0)
        else:
            if not hasattr(self, "_ilu"): self._ilu = {}; self._ilu_it = {}
            # periodic rebuild — at most once per outer iteration for each key (v0.6: in the scalar
            # loop len(hist) does not change; if the flow run ended at an it divisible by 25, the ILU was rebuilt at every scalar it, a 40× slowdown)
            if key not in self._ilu or (it % rebuild == 0 and self._ilu_it.get(key) != it):
                self._ilu[key] = spla.spilu(A.tocsc(), drop_tol=1e-2, fill_factor=3); self._ilu_it[key] = it
            M = spla.LinearOperator(A.shape, self._ilu[key].solve)
            if symmetric:
                x, info = spla.cg(A, rhs, x0=x0r, rtol=1e-12, atol=tol * r0, maxiter=maxiter * 5, M=M)
            else:
                x, info = spla.bicgstab(A, rhs, x0=x0r, rtol=1e-12, atol=tol * r0, maxiter=maxiter, M=M)
            self._stat(f"{key}_nonconv", info != 0)
            if info != 0 or (not np.all(np.isfinite(x))) or np.linalg.norm(rhs - A @ x) > r0:
                self.n_fallback = getattr(self, "n_fallback", 0) + 1
                self._ilu[key] = spla.spilu(A.tocsc(), drop_tol=1e-4, fill_factor=10)
                M = spla.LinearOperator(A.shape, self._ilu[key].solve)
                x, info = spla.bicgstab(A, rhs, x0=x0r, rtol=1e-12, atol=tol * r0, maxiter=maxiter, M=M)
                self._stat(f"{key}_retry_nonconv", info != 0)
                if not np.all(np.isfinite(x)):
                    x = spla.spsolve(A.tocsc(), rhs)
        return x.reshape(g.nx, g.ny, g.nz)

    # ----------------------------------------------------------------- pressure gradient
    def gradp(self, p):
        g = self.g
        # On a face touching a solid cell p_f = p_fluid (zero gradient): the solid-cell pressure (0) must not enter the average (v0.4).
        def blocked(fp, pl, pr, sl, sr):
            return np.where(sl & ~sr, pr, np.where(~sl & sr, pl, fp))
        sd = g.solid
        pf = self.xp.empty((g.nx + 1, g.ny, g.nz)); pf[1:-1] = blocked(face_avg_x(p), p[:-1], p[1:], sd[:-1], sd[1:]); pf[0] = p[0]; pf[-1] = p[-1]
        dpdx = (pf[1:] - pf[:-1]) / g.DX
        pf = self.xp.empty((g.nx, g.ny + 1, g.nz)); pf[:, 1:-1] = blocked(face_avg_y(p), p[:, :-1], p[:, 1:], sd[:, :-1], sd[:, 1:]); pf[:, 0] = p[:, 0]; pf[:, -1] = p[:, -1]
        dpdy = (pf[:, 1:] - pf[:, :-1]) / g.DY
        pf = self.xp.empty((g.nx, g.ny, g.nz + 1)); pf[:, :, 1:-1] = blocked(face_avg_z(p), p[:, :, :-1], p[:, :, 1:], sd[:, :, :-1], sd[:, :, 1:]); pf[:, :, 0] = p[:, :, 0]; pf[:, :, -1] = p[:, :, -1]
        dpdz = (pf[:, :, 1:] - pf[:, :, :-1]) / g.DZ
        if getattr(self, "outlet_mode", "pressure") == "pressure":   # p_f = 0 on the outflow face (recompute dp)
            for f, grad, h, ax in (("xm", dpdx, g.DX, 0), ("xp", dpdx, g.DX, 0), ("ym", dpdy, g.DY, 1), ("yp", dpdy, g.DY, 1), ("zm", dpdz, g.DZ, 2), ("zp", dpdz, g.DZ, 2)):
                if self.bc[f] == OUTLET:
                    i = 0 if f.endswith("m") else -1
                    sl = [slice(None)] * 3; sl[ax] = i; sl = tuple(sl)
                    sgn = -1.0 if f.endswith("m") else 1.0
                    # face value 0 instead of the old p_P: difference = -sgn*p_P/h
                    grad[sl] = grad[sl] - sgn * p[sl] / (h[sl] if np.ndim(h) == 3 else h[i])
        return dpdx, dpdy, dpdz

    def strain_sq(self, with_vorticity=False):
        """S^2 = 2 S_ij S_ij; with_vorticity=True: (S^2, W^2), W^2 = 2 W_ij W_ij (for Kato–Launder)."""
        g = self.g
        grads = []
        for f in (self.u, self.v, self.w):
            grads.append([np.gradient(f, g.xc, axis=0), np.gradient(f, g.yc, axis=1), np.gradient(f, g.zc, axis=2)])
        (ux, uy, uz), (vx, vy, vz), (wx, wy, wz) = grads
        S2 = 2 * (ux ** 2 + vy ** 2 + wz ** 2) + (uy + vx) ** 2 + (uz + wx) ** 2 + (vz + wy) ** 2
        if not with_vorticity:
            return S2
        W2 = (uy - vx) ** 2 + (uz - wx) ** 2 + (vz - wy) ** 2
        return S2, W2

    # ----------------------------------------------------------------- SIMPLE iteration
    def iterate(self, alpha_u=0.7, alpha_p=0.3, alpha_k=0.5):
        g = self.g; rho = self.rho; nx, ny, nz = g.nx, g.ny, g.nz
        mu_eff = rho * self.nu + self.mut
        dpdx, dpdy, dpdz = self.gradp(self.p)
        Sp, Sc, ywall, Pk_wall, nearwall = self.wall_sources()
        # --- momentum
        new = {}; dP = {}
        self.res_mom = 0.0
        Umag = np.sqrt(self.u ** 2 + self.v ** 2 + self.w ** 2)   # v0.7: the same scale for all components
        u_old, v_old, w_old = self.u.copy(), self.v.copy(), self.w.copy()   # for the Majumdar correction (previous iteration)
        for name, phi, dp in (("u", self.u, dpdx), ("v", self.v, dpdy), ("w", self.w, dpdz)):
            extra = self.mom_src[name] if getattr(self, "mom_src", None) else 0.0   # MMS/external source (per unit volume)
            aP, nb, b, aP0 = self.assemble(phi, mu_eff, Sc[name] / g.V - dp + extra, Sp[name] / g.V, name, alpha_u)
            # scaled momentum residual (Fluent style): sum|aP phi - sum anb phi_nb - b| / sum|aP phi|
            r = float(np.abs(self.stencil_mv(aP, nb, phi) - b)[g.fluid].sum())   # v0.7: without building the matrix (identical to A @ phi)
            scale = float(np.abs(aP * Umag)[g.fluid].sum())   # v0.7: |aP·|U||; previously |aP·phi| — spurious residual of 0.6 for a phi≈0 component (v in the channel)
            self.res_mom = max(self.res_mom, r / max(scale, 1e-12 * max(float(abs(b).sum()), 1e-30)))
            x = self.solve_lin(aP, nb, b, phi, key=name)
            x[g.solid] = 0
            new[name] = x; dP[name] = g.V / aP
        u, v, w = new["u"], new["v"], new["w"]
        # --- Rhie–Chow face velocities (interior faces)
        Fx = self.Fx.copy(); Fy = self.Fy.copy(); Fz = self.Fz.copy()
        dfx = face_avg_x(dP["u"]); pg = (self.p[1:] - self.p[:-1]) / g.dxc[1:-1][:, None, None]
        uf = face_avg_x(u) - dfx * (pg - face_avg_x(dpdx)); uf[g.sx[1:-1]] = 0
        dfy = face_avg_y(dP["v"]); pg = (self.p[:, 1:] - self.p[:, :-1]) / g.dyc[1:-1][None, :, None]
        vf = face_avg_y(v) - dfy * (pg - face_avg_y(dpdy)); vf[g.sy[:, 1:-1]] = 0
        dfz = face_avg_z(dP["w"]); pg = (self.p[:, :, 1:] - self.p[:, :, :-1]) / g.dzc[1:-1][None, None, :]
        wf = face_avg_z(w) - dfz * (pg - face_avg_z(dpdz)); wf[g.sz[:, :, 1:-1]] = 0
        # v0.7: Majumdar (1988) correction — relaxation-independent Rhie–Chow: + (1-αu)(u_f^old - ū^old).
        # Without it the converged solution depends on αu (cube b/8 X_R/b: αu 0.5/0.7/0.85 → 2.2419/2.2479/2.2506).
        if getattr(self, "rc_relax_fix", True):
            au1 = 1.0 - alpha_u
            uf = uf + au1 * (self.Fx[1:-1] / (rho * g.Ax[1:-1]) - face_avg_x(u_old)); uf[g.sx[1:-1]] = 0
            vf = vf + au1 * (self.Fy[:, 1:-1] / (rho * g.Ay[:, 1:-1]) - face_avg_y(v_old)); vf[g.sy[:, 1:-1]] = 0
            wf = wf + au1 * (self.Fz[:, :, 1:-1] / (rho * g.Az[:, :, 1:-1]) - face_avg_z(w_old)); wf[g.sz[:, :, 1:-1]] = 0
        Fx[1:-1] = rho * uf * g.Ax[1:-1]; Fy[:, 1:-1] = rho * vf * g.Ay[:, 1:-1]; Fz[:, :, 1:-1] = rho * wf * g.Az[:, :, 1:-1]
        # boundary fluxes (outflow — from the new velocity, rescaled)
        self.u, self.v, self.w = u, v, w
        self.Fx, self.Fy, self.Fz = Fx, Fy, Fz
        self.boundary_fluxes()
        Fx, Fy, Fz = self.Fx, self.Fy, self.Fz
        # --- pressure correction
        imb = self.xp.zeros((nx, ny, nz))
        imb[:] -= Fx[1:]; imb[:] += Fx[:-1]
        imb[:] -= Fy[:, 1:]; imb[:] += Fy[:, :-1]
        imb[:] -= Fz[:, :, 1:]; imb[:] += Fz[:, :, :-1]
        cx = rho * dfx * g.Ax[1:-1] / g.dxc[1:-1][:, None, None]; cx[g.sx[1:-1]] = 0
        cy = rho * dfy * g.Ay[:, 1:-1] / g.dyc[1:-1][None, :, None]; cy[g.sy[:, 1:-1]] = 0
        cz = rho * dfz * g.Az[:, :, 1:-1] / g.dzc[1:-1][None, None, :]; cz[g.sz[:, :, 1:-1]] = 0
        Z = lambda: self.xp.zeros((nx, ny, nz))
        aE, aW, aN, aS, aT, aB = Z(), Z(), Z(), Z(), Z(), Z()
        aE[:-1] = cx; aW[1:] = cx; aN[:, :-1] = cy; aS[:, 1:] = cy; aT[:, :, :-1] = cz; aB[:, :, 1:] = cz
        aPp = aE + aW + aN + aS + aT + aB
        aPp[g.solid] = 1.0; imb[g.solid] = 0.0
        has_outlet = any(self.bc[f] == OUTLET for f in FACES)
        if has_outlet:
            for f in FACES:
                if self.bc[f] == OUTLET:
                    bP = self._bslice(f, aPp)
                    if getattr(self, "outlet_mode", "pressure") == "pressure":
                        cb = rho * self._bslice(f, dP[self._normal_comp(f)]) * self._bA(f) / self._bdist(f)
                        bP += np.where(self._bfluid(f), cb, 0)
                    else:
                        bP += 1e-2 * np.where(self._bfluid(f), bP, 0)  # soft pinning of p'=0
        else:
            # closed domain: one point is pinned
            i0 = tuple(int(v) for v in np.argwhere(g.fluid)[0])
            aPp[i0] *= 2.0
            imb[g.fluid] -= imb[g.fluid].mean()
        pc = self.solve_lin(aPp, (aE, aW, aN, aS, aT, aB), imb, self.xp.zeros((nx, ny, nz)), tol=1e-3, symmetric=True)
        pc[g.solid] = 0
        if not has_outlet:
            pc -= pc[g.fluid].mean()
        # --- correction
        self.p += alpha_p * pc
        gx, gy, gz = self.gradp(pc)
        self.u -= dP["u"] * gx; self.v -= dP["v"] * gy; self.w -= dP["w"] * gz
        for a in (self.u, self.v, self.w): a[g.solid] = 0
        self.Fx[1:-1] -= cx * (pc[1:] - pc[:-1]); self.Fy[:, 1:-1] -= cy * (pc[:, 1:] - pc[:, :-1]); self.Fz[:, :, 1:-1] -= cz * (pc[:, :, 1:] - pc[:, :, :-1])
        if getattr(self, "outlet_mode", "pressure") == "pressure":
            for f in FACES:
                if self.bc[f] == OUTLET:
                    cb = rho * self._bslice(f, dP[self._normal_comp(f)]) * self._bA(f) / self._bdist(f)
                    self._set_bflux(f, np.where(self._bfluid(f), np.maximum(self._get_bflux(f) + cb * self._bslice(f, pc), 0.0), 0.0))
        # normalisation: inflow mass flux; if there is none or it is round-off noise (MMS: net flux 0 — 1e-33 on the GPU) — max|Fx|
        Fref = max(float(np.abs(self.Fx).max()), 1e-30)
        den = self.mass_in if self.mass_in > 1e-8 * Fref else Fref
        cont = float(np.abs(imb[g.fluid]).sum()) / den
        # --- turbulence
        if self.turb:
            # v0.9: turb_model = "ske" (standard k–ε) | "kl" (Kato & Launder 1993: P_k = mu_t S W — removes the excess
            # k production at the stagnation point; one of the modified k–ε variants recommended by AIJ (Tominaga 2008))
            if getattr(self, "turb_model", "ske") == "kl":
                S2, W2 = self.strain_sq(with_vorticity=True)
                Pk = self.mut * np.sqrt(S2 * W2)
            else:
                S2 = self.strain_sq()
                Pk = self.mut * S2
            Pk = np.where(nearwall, Pk_wall, Pk)
            k = np.maximum(self.k, 1e-12); e = np.maximum(self.eps, 1e-12)
            Gk = rho * self.nu + self.mut / SIGK; Ge = rho * self.nu + self.mut / getattr(self, "sig_eps", SIGE)
            aP, nb, b, _ = self.assemble(self.k, Gk, Pk, -rho * e / k, "k", alpha_k)
            k_new = np.maximum(self.solve_lin(aP, nb, b, self.k, key="k"), 1e-10)
            yw = np.where(nearwall, ywall, 1.0)
            eps_wall = CMU ** 0.75 * k_new ** 1.5 / (KAPPA * yw)
            if getattr(self, "eps_mode", "fix") == "fix":
                aP, nb, b, _ = self.assemble(self.eps, Ge, C1 * e / k * Pk, -C2 * rho * e / k, "eps", alpha_k, fix=nearwall, fixval=eps_wall)
                e_new = np.maximum(self.solve_lin(aP, nb, b, self.eps, key="eps"), 1e-10)
            else:   # method of the authors' earlier 2D paper: solve, then overwrite in the wall cell
                aP, nb, b, _ = self.assemble(self.eps, Ge, C1 * e / k * Pk, -C2 * rho * e / k, "eps", alpha_k)
                e_new = np.maximum(self.solve_lin(aP, nb, b, self.eps, key="eps"), 1e-10)
                e_new = np.where(nearwall, eps_wall, e_new)
            self.k, self.eps = k_new, e_new
            self.k[g.solid] = 1e-10; self.eps[g.solid] = 1e-10
            self.update_mut()
        self.hist.append(cont)
        self.res = max(cont, self.res_mom)
        return self.res

    def run(self, iters=2000, tol=1e-4, alpha_u=0.7, alpha_p=0.3, alpha_k=0.5, ramp=50, log_every=50):
        t0 = time.time()
        self._to_device()   # v0.8: with the GPU backend the whole computation runs on the GPU; the state returns to the CPU at the end
        try:
            for it in range(1, iters + 1):
                au = min(alpha_u, 0.3 + (alpha_u - 0.3) * it / ramp)
                ap = min(alpha_p, 0.2 + (alpha_p - 0.2) * it / ramp)
                cont = self.iterate(au, ap, alpha_k)
                if self.verbose and (it % log_every == 0 or it == 1):
                    print(f"it {it:5d}  res {cont:.3e} (cont {self.hist[-1]:.1e}, mom {self.res_mom:.1e})  |u|max {float(np.abs(self.u).max()):.3f}  {time.time()-t0:.0f}s", flush=True)
                if it > ramp and cont < tol:
                    if self.verbose: print(f"Converged: it={it}, cont={cont:.2e}, {time.time()-t0:.0f}s")
                    break
        finally:
            self._to_host()
        return cont

    # ----------------------------------------------------------------- scalar
    def solve_scalar(self, S, D_mol=None, alpha=0.8, iters=2000, tol=1e-6, bal_tol=1e-9, stall_tol=1e-15, lin_tol_c=1e-6):
        """Passive scalar. S: source array (kg/s, per cell). Conservative; M-matrix (upwind implicit).
        Stopping: max|dc|/c_max < tol AND |mass balance| < bal_tol (since c_max is large in the source cell,
        the first condition alone is not sufficient). Result status: self.scalar_info."""
        self._to_device()
        try:
            self._solve_scalar(S, D_mol, alpha, iters, tol, bal_tol, stall_tol, lin_tol_c)
        finally:
            self._to_host()
        return self.c   # CPU array (after to_host)

    def _solve_scalar(self, S, D_mol, alpha, iters, tol, bal_tol, stall_tol, lin_tol_c):
        g = self.g; S = self.xp.asarray(S)
        Dm = D_mol if D_mol is not None else self.nu / 0.7
        Gc = self.rho * Dm + self.mut / getattr(self, "sct", SCT)   # v0.9: Sc_t is configurable (self.sct)
        Sc = S / g.V
        for f in FACES:
            if self.bc[f] == INLET and "c" not in self.bval[f]:
                self.bval[f]["c"] = self.xp.zeros(self._face_shape(f))
        reason = "iters"; n = 0; ch = bal = np.inf
        for it in range(iters):
            aP, nb, b, _ = self.assemble(self.c, Gc, Sc, np.zeros_like(Sc), "c", alpha)
            cn = self.solve_lin(aP, nb, b, self.c, tol=lin_tol_c, key="c")   # v0.8: 1e-3 → 1e-6 (balance ≤1e-9 on large grids too)
            cn[g.solid] = 0
            ch = float(np.abs(cn - self.c).max()) / max(float(np.abs(cn).max()), 1e-30)
            self.c = np.maximum(cn, 0); n = it + 1
            bal = self.scalar_balance(S)
            if ch < tol and abs(bal) < bal_tol:
                reason = "converged"; break
            if ch < stall_tol:   # the balance has stalled at this value
                reason = "stalled"; break
        self.scalar_info = dict(iters=n, change=float(ch), balance=float(bal), stop=reason)
        if reason != "converged":
            print(f"WARNING: scalar balance criterion not met: {self.scalar_info}", flush=True)
        return self.c

    def scalar_balance(self, S):
        """Scalar mass balance: source − outflow flux (convective), relative."""
        out = 0.0
        for f in FACES:
            fl = self._get_bflux(f)
            if self.bc[f] == OUTLET:
                out += float((fl * self._bslice(f, self.c)).sum())
        Ss = float(S.sum())
        return (Ss - out) / max(Ss, 1e-30)
