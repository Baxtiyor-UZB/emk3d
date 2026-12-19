"""V-5: passive scalar — ground source behind the cube; scalar mass balance (source = outflow flux), no negative values.
Run: takes the cube (theta=0) flow field (fields.npz) or computes it itself.
  python scalar3d.py --res 6 [--theta 0]
"""
import sys, os, argparse, time, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from emc3d.core import Grid, Solver, stretch, wind_bcs, INLET, OUTLET, CMU, KAPPA
ap = argparse.ArgumentParser()
ap.add_argument("--res", type=int, default=6); ap.add_argument("--theta", type=float, default=0.0)
ap.add_argument("--H", type=float, default=0.1); ap.add_argument("--uH", type=float, default=4.0)
ap.add_argument("--iters", type=int, default=2000); ap.add_argument("--tol", type=float, default=1e-4)
ap.add_argument("--xup", type=float, default=6.0); ap.add_argument("--xdown", type=float, default=15.0); ap.add_argument("--yfar", type=float, default=6.0)
ap.add_argument("--out", default=None)
a = ap.parse_args()
b = a.H; Hb = b; d = b / a.res
out = a.out or f"run_scalar_res{a.res}_th{int(a.theta)}"; os.makedirs(out, exist_ok=True)
def axis(f0, f1, far0, far1, d, ratio=1.12):
    fine = np.arange(f0, f1 + 1e-9, d)
    left = stretch(f0, far0, d, ratio)[::-1][:-1] if far0 < f0 else np.array([])
    right = stretch(f1, far1, d, ratio)[1:] if far1 > f1 else np.array([])
    return np.concatenate([left, fine, right])
xf = axis(-1.0 * b, 3.0 * b, -a.xup * b, a.xdown * b, d); yf = axis(-1.5 * b, 1.5 * b, -a.yfar * b, a.yfar * b, d)
zf = np.concatenate([np.arange(0, 1.5 * Hb + 1e-9, d), stretch(1.5 * Hb, 6.0 * Hb, d, 1.12)[1:]])
g = Grid(xf, yf, zf); XC, YC, ZC = np.meshgrid(g.xc, g.yc, g.zc, indexing="ij")
g.set_solid((np.abs(XC) < 0.5 * b) & (np.abs(YC) < 0.5 * b) & (ZC < Hb))
bc = wind_bcs(a.theta); s = Solver(g, scheme="tvd", turbulence=True, bcs=bc, verbose=True)
th = np.radians(a.theta); cx, cy = np.cos(th), np.sin(th); z0 = 0.5 * g.dz[0]
def prof(zc):
    U = a.uH * np.clip(zc / Hb, 1e-3, None) ** 0.25; k = 1.5 * (0.1 * U) ** 2
    return U, k, CMU ** 0.75 * k ** 1.5 / (KAPPA * np.maximum(zc, z0))
for f in ("xm", "xp", "ym", "yp"):
    if bc[f] == INLET:
        n1 = g.ny if f in ("xm", "xp") else g.nx
        U, k, e = prof(g.zc[None, :] * np.ones((n1, 1))); s.set_inlet(f, u=U * cx, v=U * cy, w=0.0, k=k, eps=e)
s.init_fields(); t0 = time.time()
s.run(iters=a.iters, tol=a.tol, ramp=100, log_every=100)
# source: on the ground behind the cube, (x = 1b, y = 0), 1 cell; Q = 1 kg/s
S = np.zeros_like(s.u); i = np.argmin(np.abs(g.xc - 1.0 * b)); j = np.argmin(np.abs(g.yc)); S[i, j, 0] = 1.0
t1 = time.time(); c = s.solve_scalar(S, iters=2000, tol=1e-8); dt = time.time() - t1
bal = s.scalar_balance(S)
# convective flux through the outflow face + no diffusion; negative cells
res = dict(res=a.res, theta=a.theta, cells=int(g.N), flow_iters=len(s.hist), scalar_time_s=dt,
           balance_rel=float(bal), scalar_info=s.scalar_info, c_min=float(c.min()), c_max=float(c.max()),
           neg_cells=int((c < 0).sum()), c_sum_V=float((c * g.V).sum()))
print(json.dumps(res, indent=1)); json.dump(res, open(os.path.join(out, "summary.json"), "w"), indent=1)
np.savez_compressed(os.path.join(out, "fields.npz"), xc=g.xc, yc=g.yc, zc=g.zc, u=s.u, v=s.v, w=s.w, c=c, solid=g.solid)
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4), dpi=130)
    X, Z = np.meshgrid(g.xc / b, g.zc / b, indexing="ij"); cc = c[:, j].copy(); cc[g.solid[:, j]] = np.nan
    im = ax[0].pcolormesh(X, Z, np.log10(np.maximum(cc * a.uH * b ** 2, 1e-4)), shading="auto", cmap="magma"); fig.colorbar(im, ax=ax[0], label="log10 c*")
    ax[0].set_xlim(-2, 10); ax[0].set_ylim(0, 3); ax[0].set_aspect("equal"); ax[0].set_title("y = 0")
    Xh, Yh = np.meshgrid(g.xc / b, g.yc / b, indexing="ij"); c2 = c[:, :, 0].copy(); c2[g.solid[:, :, 0]] = np.nan
    im = ax[1].pcolormesh(Xh, Yh, np.log10(np.maximum(c2 * a.uH * b ** 2, 1e-4)), shading="auto", cmap="magma"); fig.colorbar(im, ax=ax[1], label="log10 c*")
    ax[1].set_xlim(-2, 10); ax[1].set_ylim(-3, 3); ax[1].set_aspect("equal"); ax[1].set_title("ground layer")
    fig.tight_layout(); fig.savefig(os.path.join(out, "fig_scalar.png")); plt.close(fig)
except Exception as e:
    print("figure:", e)
print(f"Done: {out}/  ({time.time()-t0:.0f} s)")
