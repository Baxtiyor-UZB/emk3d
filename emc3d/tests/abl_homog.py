"""V-4: horizontal homogeneity of the atmospheric boundary layer in an empty domain (Richards & Hoxey 1993; Blocken et al. 2007).
Inflow: equilibrium ABL (u = u*/kappa ln((z+z0)/z0), k = u*^2/sqrt(Cmu), eps = u*^3/(kappa (z+z0))).
Four configurations are compared:
  A  smooth-ground wall function, symmetry top, sigma_eps = 1.3        (v0.8 demo setting)
  B  rough ground (z0),           symmetry top, sigma_eps = 1.3
  C  rough ground (z0),           top shear stress rho u*^2, sigma_eps = 1.3
  D  rough ground (z0),           top shear stress, sigma_eps = kappa^2/((C2-C1) sqrt(Cmu)) = 1.167   (fully consistent)
Output: deviation of the u, k, eps profiles from the inflow at x = L/2 and 0.9 L (z < 60 m and the full height).
  python abl_homog.py --theta 0            # 4 configurations, quasi-2D
  python abl_homog.py --theta 45 --cfg D   # diagonal wind, 3D (corner inflow/outflow)
"""
import sys, os, argparse, time, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from emc3d.core import Grid, Solver, stretch, uniform, wind_bcs, INLET, CMU, KAPPA, C1, C2
ap = argparse.ArgumentParser()
ap.add_argument("--theta", type=float, default=0.0); ap.add_argument("--cfg", default="ABCD")
ap.add_argument("--L", type=float, default=900.0); ap.add_argument("--dxh", type=float, default=10.0, help="horizontal spacing, m")
ap.add_argument("--dz", type=float, default=4.0); ap.add_argument("--zfine", type=float, default=60.0); ap.add_argument("--ztop", type=float, default=300.0)
ap.add_argument("--uH", type=float, default=4.0); ap.add_argument("--zref", type=float, default=30.0); ap.add_argument("--z0", type=float, default=0.5)
ap.add_argument("--iters", type=int, default=4000); ap.add_argument("--tol", type=float, default=1e-7)
ap.add_argument("--mut_cap", type=float, default=1e9); ap.add_argument("--out", default="run_abl")
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
us = KAPPA * a.uH / np.log((a.zref + a.z0) / a.z0)
sig_consistent = KAPPA ** 2 / ((C2 - C1) * np.sqrt(CMU))
nxh = int(round(a.L / a.dxh))
diag = abs(np.sin(np.radians(a.theta)) * np.cos(np.radians(a.theta))) > 1e-6
xf = uniform(0, a.L, nxh); yf = uniform(0, a.L, nxh) if diag else uniform(0, 3 * a.dxh, 3)
if not diag and abs(np.sin(np.radians(a.theta))) > 0.5: xf, yf = yf, xf
zf = np.concatenate([np.arange(0, a.zfine + 1e-9, a.dz), stretch(a.zfine, a.ztop, a.dz, 1.12, exact=True)[1:]])
g = Grid(xf, yf, zf); g.set_solid(np.zeros((g.nx, g.ny, g.nz), bool))
z = g.zc
U0 = us / KAPPA * np.log((z + a.z0) / a.z0); K0 = us ** 2 / np.sqrt(CMU) * np.ones_like(z); E0 = us ** 3 / (KAPPA * (z + a.z0))
cx, cy = np.cos(np.radians(a.theta)), np.sin(np.radians(a.theta))
print(f"u* = {us:.4f} m/s, z0 = {a.z0} m, sigma_eps(consistent) = {sig_consistent:.4f}; grid {g.nx}x{g.ny}x{g.nz}", flush=True)
CFG = {"A": dict(rough=False, top=False, sig=None), "B": dict(rough=True, top=False, sig=None),
       "C": dict(rough=True, top=True, sig=None), "D": dict(rough=True, top=True, sig=sig_consistent)}
res = {}
for name in a.cfg:
    c = CFG[name]; bc = wind_bcs(a.theta)
    s = Solver(g, scheme="tvd", turbulence=True, bcs=bc, verbose=False); s.mut_cap = a.mut_cap
    if c["rough"]: s.ground_z0 = a.z0
    if c["top"]: s.top_tau = (s.rho * us ** 2 * cx, s.rho * us ** 2 * cy)
    if c["sig"]: s.sig_eps = c["sig"]
    for f in ("xm", "xp", "ym", "yp"):
        if bc[f] == INLET:
            n1 = g.ny if f in ("xm", "xp") else g.nx
            one = np.ones((n1, 1)); s.set_inlet(f, u=U0[None, :] * one * cx, v=U0[None, :] * one * cy, w=0.0, k=K0[None, :] * one, eps=E0[None, :] * one)
    s.init_fields(); t0 = time.time()
    r = s.run(iters=a.iters, tol=a.tol, alpha_u=0.7, alpha_p=0.3, ramp=50, log_every=10 ** 9)
    # downwind distance: from the inflow corner (diagonal) or from the inflow face
    def station(frac):
        if diag:
            i = min(int(frac * g.nx), g.nx - 1); j = min(int(frac * g.ny), g.ny - 1)
        elif abs(cx) > 0.5:
            i = min(int(frac * g.nx), g.nx - 1) if cx > 0 else max(g.nx - 1 - int(frac * g.nx), 0); j = g.ny // 2
        else:
            j = min(int(frac * g.ny), g.ny - 1) if cy > 0 else max(g.ny - 1 - int(frac * g.ny), 0); i = g.nx // 2
        return i, j
    out = dict(iters=len(s.hist), res=float(r), time_s=time.time() - t0)
    low = z < 60.0
    for frac in (0.5, 0.9):
        i, j = station(frac)
        Us = s.u[i, j] * cx + s.v[i, j] * cy
        dev = lambda q, q0, m: float(np.max(np.abs(q[m] / q0[m] - 1.0)) * 100)
        out[f"x{frac}"] = dict(u_low=dev(Us, U0, low), k_low=dev(s.k[i, j], K0, low), eps_low=dev(s.eps[i, j], E0, low),
                               u_all=dev(Us, U0, z > 0), k_all=dev(s.k[i, j], K0, z > 0), eps_all=dev(s.eps[i, j], E0, z > 0),
                               u_2m=float((Us[0] / U0[0] - 1) * 100), k_2m=float((s.k[i, j, 0] / K0[0] - 1) * 100),
                               wmax=float(np.abs(s.w[i, j]).max()))
    i, j = station(0.9)
    np.savetxt(os.path.join(a.out, f"profile_{name}_th{int(a.theta)}.csv"), np.c_[z, U0, s.u[i, j] * cx + s.v[i, j] * cy, K0, s.k[i, j], E0, s.eps[i, j]],
               delimiter=",", header="z,U_in,U_0.9L,k_in,k_0.9L,eps_in,eps_0.9L", comments="")
    res[name] = out
    o = out["x0.9"]
    print(f"cfg {name} (rough={c['rough']}, top={c['top']}, sig_eps={c['sig'] or 1.3:.3f}): it={out['iters']} res={out['res']:.1e} | 0.9L, z<60 m: "
          f"max|dU| {o['u_low']:.2f} %, |dk| {o['k_low']:.2f} %, |deps| {o['eps_low']:.2f} %; z=2 m: dU {o['u_2m']:+.2f} %, dk {o['k_2m']:+.2f} %", flush=True)
json.dump(dict(args=vars(a), ustar=us, sig_consistent=sig_consistent, results=res), open(os.path.join(a.out, f"summary_th{int(a.theta)}.json"), "w"), indent=1)
print("Done:", a.out)
