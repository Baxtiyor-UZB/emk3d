"""Val-1 / V-6: flow around a single building (cube or b:b:2b prism). Martinuzzi–Tropea (1993) / AIJ Case A.
Output: reattachment length X_R (behind the building, where u changes sign in the near-ground layer),
separation on the roof, profiles in the centre plane.
  python cube3d.py --res 8 --theta 0 --aspect 1
"""
import sys, os, argparse, time, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from emc3d.core import Grid, Solver, stretch, uniform, wind_bcs, INLET, CMU, KAPPA

ap = argparse.ArgumentParser()
ap.add_argument("--res", type=int, default=8, help="cells per building width")
ap.add_argument("--theta", type=float, default=0.0, help="wind direction, degrees (from the x axis)")
ap.add_argument("--aspect", type=float, default=1.0, help="building height / width (1 — cube, 2 — AIJ A)")
ap.add_argument("--H", type=float, default=0.1, help="building width b, m")
ap.add_argument("--uH", type=float, default=4.0, help="velocity at building height, m/s")
ap.add_argument("--alpha", type=float, default=0.25, help="inflow profile exponent u ~ z^alpha")
ap.add_argument("--iters", type=int, default=3000)
ap.add_argument("--tol", type=float, default=1e-4)
ap.add_argument("--scheme", default="tvd")
ap.add_argument("--out", default=None)
ap.add_argument("--turb", choices=["ske", "kl"], default="ske", help="v0.9: kl — Kato–Launder")
ap.add_argument("--xup", type=float, default=6.0)
ap.add_argument("--xdown", type=float, default=15.0)
ap.add_argument("--yfar", type=float, default=6.0)
ap.add_argument("--flipx", action="store_true", help="mirror the x grid (compute θ=180 on the mirror image of the θ=0 grid — boundary-condition test)")
ap.add_argument("--swapxy", action="store_true", help="swap the x and y grids (compute θ=90 on the θ=0 grid rotated by 90° — boundary-condition test)")
a = ap.parse_args()
b = a.H; Hb = a.aspect * b; d = b / a.res
out = a.out or f"run_cube_res{a.res}_th{int(a.theta)}_ar{a.aspect:g}" + ("_kl" if a.turb == "kl" else ""); os.makedirs(out, exist_ok=True)

# grid: fine zone [-1b, 3b] x [-1.5b, 1.5b] x [0, 1.5Hb]; geometric stretching 1.12 outside
def axis(fine0, fine1, far0, far1, d, ratio=1.12):
    fine = np.arange(fine0, fine1 + 1e-9, d)
    left = stretch(fine0, far0, d, ratio)[::-1][:-1] if far0 < fine0 else np.array([])
    right = stretch(fine1, far1, d, ratio)[1:] if far1 > fine1 else np.array([])
    return np.concatenate([left, fine, right])
xf = axis(-1.0 * b, 3.0 * b, -a.xup * b, a.xdown * b, d)
yf = axis(-1.5 * b, 1.5 * b, -a.yfar * b, a.yfar * b, d)
if a.swapxy:   # (x, y) -> (-y, x): new x = old y (symmetric), new y = old x
    xf, yf = yf.copy(), xf.copy()
if a.flipx:    # x -> -x
    xf = -xf[::-1].copy()
zf = np.concatenate([np.arange(0, 1.5 * Hb + 1e-9, d), stretch(1.5 * Hb, 6.0 * Hb, d, 1.12)[1:]])
g = Grid(xf, yf, zf)
XC, YC, ZC = np.meshgrid(g.xc, g.yc, g.zc, indexing="ij")
solid = (np.abs(XC) < 0.5 * b) & (np.abs(YC) < 0.5 * b) & (ZC < Hb)
g.set_solid(solid)
print(f"Grid {g.nx}x{g.ny}x{g.nz} = {g.N} cells, building {solid.sum()} cells, d = b/{a.res}", flush=True)

bc = wind_bcs(a.theta)
s = Solver(g, scheme=a.scheme, turbulence=True, bcs=bc, verbose=True)
s.turb_model = a.turb
th = np.radians(a.theta); cx, cy = np.cos(th), np.sin(th)
z0 = 0.5 * g.dz[0]
def profiles(zc):
    U = a.uH * np.clip(zc / Hb, 1e-3, None) ** a.alpha
    I = 0.10
    k = 1.5 * (I * U) ** 2
    eps = CMU ** 0.75 * k ** 1.5 / (KAPPA * np.maximum(zc, z0))
    return U, k, eps
for f in ("xm", "xp", "ym", "yp"):
    if bc[f] == INLET:
        if f in ("xm", "xp"):
            U, k, e = profiles(g.zc[None, :] * np.ones((g.ny, 1)))
        else:
            U, k, e = profiles(g.zc[None, :] * np.ones((g.nx, 1)))
        s.set_inlet(f, u=U * cx, v=U * cy, w=0.0, k=k, eps=e)
s.init_fields()
t0 = time.time()
s.run(iters=a.iters, tol=a.tol, alpha_u=0.7, alpha_p=0.3, alpha_k=0.5, ramp=100, log_every=50)
dt = time.time() - t0

# --- diagnostics (centre plane y = 0 for theta = 0)
j0 = np.argmin(np.abs(g.yc)); k0 = 0
u_ground = s.u[:, j0, k0]
behind = g.xc > 0.5 * b
xr = None
for i in np.where(behind)[0][:-1]:
    if u_ground[i] < 0 and u_ground[i + 1] >= 0:
        xr = g.xc[i] + (g.xc[i + 1] - g.xc[i]) * (-u_ground[i]) / (u_ground[i + 1] - u_ground[i]); break
XR = (xr - 0.5 * b) / b if xr is not None else float("nan")
# reattachment on the roof (first cell above z = Hb)
kr = np.searchsorted(g.zf, Hb) ; kr = min(kr, g.nz - 1)
u_roof = s.u[:, j0, kr]; roof = (np.abs(g.xc) < 0.5 * b)
roof_reattach = bool((u_roof[roof] > 0).any() and (u_roof[roof] < 0).any())
front = g.xc < -0.5 * b
xf_ = None
for i in np.where(front)[0][::-1][:-1]:
    if u_ground[i] >= 0 and u_ground[i - 1] < 0:
        pass
# front vortex length: the farthest point upstream of the building with u<0 at the ground
neg_front = np.where(front & (u_ground < 0))[0]
XF = (-0.5 * b - g.xc[neg_front[0]]) / b if len(neg_front) else 0.0
res = dict(res=a.res, theta=a.theta, aspect=a.aspect, cells=int(g.N), iters=len(s.hist), time_s=dt,
           final_res=float(s.res), XR_over_b=float(XR), XF_over_b=float(XF), roof_reattach=roof_reattach,
           umax=float(np.abs(s.u).max()), kmax=float(s.k.max()))
print(json.dumps(res, indent=1))
json.dump(res, open(os.path.join(out, "summary.json"), "w"), indent=1)
np.savez_compressed(os.path.join(out, "fields.npz"), xc=g.xc, yc=g.yc, zc=g.zc, u=s.u, v=s.v, w=s.w, p=s.p, k=s.k, eps=s.eps, solid=g.solid)
np.savetxt(os.path.join(out, "residuals.csv"), np.array(s.hist))
# figure: centre plane
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(9, 7), dpi=130)
    X, Z = np.meshgrid(g.xc / b, g.zc / b, indexing="ij")
    sp_ = np.sqrt(s.u[:, j0] ** 2 + s.w[:, j0] ** 2); sp_[g.solid[:, j0]] = np.nan
    im = ax[0].pcolormesh(X, Z, sp_ / a.uH, shading="auto", cmap="viridis"); fig.colorbar(im, ax=ax[0], label="|u|/u_H")
    from scipy.interpolate import RegularGridInterpolator as RGI
    def stream(axx, x1, x2, f1, f2, lim1, lim2):
        xu = np.linspace(*lim1, 120); zu = np.linspace(*lim2, 60); XU, ZU = np.meshgrid(xu, zu, indexing="ij")
        pts = np.stack([XU.ravel(), ZU.ravel()], 1)
        F1 = RGI((x1, x2), f1, bounds_error=False, fill_value=0)(pts).reshape(XU.shape)
        F2 = RGI((x1, x2), f2, bounds_error=False, fill_value=0)(pts).reshape(XU.shape)
        axx.streamplot(xu, zu, F1.T, F2.T, color="w", density=1.5, linewidth=0.5)
    stream(ax[0], g.xc / b, g.zc / b, s.u[:, j0], s.w[:, j0], (-3, 8), (0, 3))
    ax[0].set_xlim(-3, 8); ax[0].set_ylim(0, 3); ax[0].set_aspect("equal"); ax[0].set_title(f"y=0, X_R/b = {XR:.2f}")
    kz = np.argmin(np.abs(g.zc - 0.5 * Hb)); Xh, Yh = np.meshgrid(g.xc / b, g.yc / b, indexing="ij")
    sp2 = np.sqrt(s.u[:, :, kz] ** 2 + s.v[:, :, kz] ** 2); sp2[g.solid[:, :, kz]] = np.nan
    im = ax[1].pcolormesh(Xh, Yh, sp2 / a.uH, shading="auto", cmap="viridis"); fig.colorbar(im, ax=ax[1], label="|u|/u_H")
    stream(ax[1], g.xc / b, g.yc / b, s.u[:, :, kz], s.v[:, :, kz], (-3, 8), (-3, 3))
    ax[1].set_xlim(-3, 8); ax[1].set_ylim(-3, 3); ax[1].set_aspect("equal"); ax[1].set_title("z = H/2")
    fig.tight_layout(); fig.savefig(os.path.join(out, "fig_cube.png")); plt.close(fig)
except Exception as e:
    print("figure error:", e)
print(f"Done: {out}/ ({dt:.0f} s)")
