"""Val-3 (v0.9cc variant, codasc3d_full.py after the merge): CODASC street canyon (KIT wind tunnel; Gromke & Ruck 2012), tree-free case.
Geometry: two blocks H x H x L (L = 10H), street width W = (W/H)*H, canyon axis along y; A — the block at x<0
(leeward wall at alpha_c = 90°), B — the block at x>0. Source: 4 line sources at ground level, at
±0.155H, ±0.27H from the canyon centre (CODASC drawings), length L (+ --src_ext). c+ = c u_H H / Q_l, Q_l = 1 (all four lines together).
Angle: CODASC alpha_c (90 — perpendicular, 45, 0 — parallel) -> our theta = 90 - alpha_c.
Comparison: first fluid cells at walls A and B, interpolated to the CODASC points (y/H, z/H); FAC2, FB, NMSE, R.
  python codasc3d_full.py --wh 1 --alpha 90 --res 16 --data data/codasc   (fetch the data first: bash data/codasc/download.sh)
"""
import sys, os, argparse, time, json, re, numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from emc3d.core import Grid, Solver, stretch, wind_bcs, INLET, CMU

ap = argparse.ArgumentParser()
ap.add_argument("--wh", type=float, default=1.0, help="W/H")
ap.add_argument("--alpha", type=float, default=90.0, help="CODASC wind angle (90 perpendicular, 45, 0 parallel)")
ap.add_argument("--res", type=int, default=16, help="cells per H")
ap.add_argument("--H", type=float, default=0.12)
ap.add_argument("--uH", type=float, default=4.65)
ap.add_argument("--ap", type=float, default=0.30, help="power-law profile exponent")
ap.add_argument("--sct", type=float, default=0.7, help="turbulent Schmidt number")
ap.add_argument("--up", type=float, default=5.0); ap.add_argument("--down", type=float, default=15.0)
ap.add_argument("--lat", type=float, default=5.0); ap.add_argument("--top", type=float, default=7.0)
ap.add_argument("--src_ext", type=float, default=0.0, help="source length L + 2*src_ext*H")
ap.add_argument("--tol", type=float, default=1e-6); ap.add_argument("--iters", type=int, default=8000)
ap.add_argument("--alpha_u", type=float, default=0.5); ap.add_argument("--alpha_p", type=float, default=0.3)
ap.add_argument("--scalar_iters", type=int, default=20000, help="limit on scalar outer iterations (4000 was not enough at H/24)")
ap.add_argument("--data", default=os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "data", "codasc"))
ap.add_argument("--out", default=None)
a = ap.parse_args()
H = a.H; W = a.wh * H; L = 10 * H; d = H / a.res
theta = 90.0 - a.alpha
out = a.out or f"codasc_wh{a.wh:g}_a{int(a.alpha)}_r{a.res}"; os.makedirs(out, exist_ok=True)
cx, cy = np.cos(np.radians(theta)), np.sin(np.radians(theta)); eps0 = 1e-9

def axis(f0, f1, lo, hi):
    fine = np.arange(round(f0 / d), round(f1 / d) + 1) * d
    left = stretch(fine[0], lo, d, 1.12, exact=True)[::-1][:-1] if lo < fine[0] - 1e-12 else np.array([])
    right = stretch(fine[-1], hi, d, 1.12, exact=True)[1:] if hi > fine[-1] + 1e-12 else np.array([])
    return np.concatenate([left, fine, right])
xb = W / 2 + H                     # outer edge of the block
ext = lambda c, lo_up: (a.up, a.down) if c > eps0 else ((a.down, a.up) if c < -eps0 else (a.lat, a.lat))
ux_, dx_ = ext(cx, None); uy_, dy_ = ext(cy, None)
xf = axis(-xb - H, xb + H, -xb - ux_ * H, xb + dx_ * H)
yf = axis(-L / 2 - H, L / 2 + H, -L / 2 - uy_ * H, L / 2 + dy_ * H)
zf = np.concatenate([np.arange(0, round(2 * H / d) + 1) * d, stretch(2 * H, a.top * H, d, 1.12, exact=True)[1:]])
g = Grid(xf, yf, zf)
X, Y, Z = np.meshgrid(g.xc, g.yc, g.zc, indexing="ij")
inblk = (np.abs(Y) < L / 2) & (Z < H)
solid = inblk & (((X > -xb) & (X < -W / 2)) | ((X > W / 2) & (X < xb)))
g.set_solid(solid)
print(f"CODASC W/H={a.wh:g} alpha_c={a.alpha:g} (theta={theta:g}) grid {g.nx}x{g.ny}x{g.nz} = {g.N} cells, d=H/{a.res}", flush=True)

# inflow: u = uH (z/H)^ap; k from the measured table (interpolated in log z); eps = sqrt(Cmu) k du/dz
prof = np.loadtxt(os.path.join(a.data, "codasc_approaching_flow.csv"), delimiter=",", skiprows=1)
zt, kt = prof[:, 0], prof[:, 5]
def profiles(z):
    zz = np.maximum(z, 1e-4)
    U = a.uH * (zz / H) ** a.ap
    k = np.interp(np.log(zz), np.log(zt), kt)
    e = np.sqrt(CMU) * k * a.ap * U / zz
    return U, k, e
bc = wind_bcs(theta)
s = Solver(g, scheme="tvd", turbulence=True, bcs=bc, verbose=True); s.sct = a.sct
for f in ("xm", "xp", "ym", "yp"):
    if bc[f] == INLET:
        n1 = g.ny if f in ("xm", "xp") else g.nx
        U, k, e = profiles(g.zc[None, :] * np.ones((n1, 1)))
        s.set_inlet(f, u=U * cx, v=U * cy, w=0.0, k=k, eps=e)
s.init_fields(); t0 = time.time()
s.run(iters=a.iters, tol=a.tol, alpha_u=a.alpha_u, alpha_p=a.alpha_p, ramp=100, log_every=100)
tflow = time.time() - t0

# source: 4 lines, Q_l = 1 (total, per unit length); 1/4 each; ground cell layer
Ql = 1.0; S = np.zeros_like(s.u); ysrc = np.abs(g.yc) < L / 2 + a.src_ext * H
for off in (-0.27, -0.155, 0.155, 0.27):
    i = int(np.searchsorted(g.xf, off * H) - 1)
    S[i, ysrc, 0] += 0.25 * Ql * g.dy[ysrc]
assert not g.solid[S > 0].any()
t1 = time.time(); c = s.solve_scalar(S, iters=a.scalar_iters, tol=1e-8); tsc = time.time() - t1
cp = c * a.uH * H / Ql

# wall cells: A — first fluid cell to the right of x = -W/2, B — first fluid cell to the left of x = +W/2
iA = int(np.searchsorted(g.xf, -W / 2 + 1e-12) - 1); iB = int(np.searchsorted(g.xf, W / 2 - 1e-12) - 1)
jj = np.where(np.abs(g.yc) < L / 2)[0]; kk = np.where(g.zc < H)[0]
# check that these are fluid cells touching the wall
assert not g.solid[iA][np.ix_(jj, kk)].any() and g.solid[iA - 1][np.ix_(jj, kk)].all(), "wrong wall A cell"
assert not g.solid[iB][np.ix_(jj, kk)].any() and g.solid[iB + 1][np.ix_(jj, kk)].all(), "wrong wall B cell"
from scipy.interpolate import RegularGridInterpolator
def load(f):
    r = [[float(x) for x in re.split(r"[\t,; ]+", l.strip()) if x] for l in open(f, encoding="latin-1").read().splitlines()[1:]]
    return np.array([x for x in r if len(x) == 3])
def metrics(o, p):
    m = o > 0
    o, p = o[m], p[m]
    fac2 = float(np.mean((p / o >= 0.5) & (p / o <= 2.0)))
    fb = float((o.mean() - p.mean()) / (0.5 * (o.mean() + p.mean())))
    nmse = float(np.mean((o - p) ** 2) / (o.mean() * p.mean()))
    r = float(np.corrcoef(o, p)[0, 1])
    return dict(n=int(m.sum()), FAC2=fac2, FB=fb, NMSE=nmse, R=r, obs_mean=float(o.mean()), pred_mean=float(p.mean()))
res = dict(wh=a.wh, alpha_c=a.alpha, theta=theta, res=a.res, cells=int(g.N), sct=a.sct, turb_model=getattr(s, "turb_model", "ske"),
           flow_iters=len(s.hist), flow_time_s=tflow, final_res=float(s.res), scalar_info=s.scalar_info, scalar_time_s=tsc,
           xA_over_H=float((g.xc[iA] + W / 2) / H), xB_over_H=float((W / 2 - g.xc[iB]) / H))
walls = {}
for wname, ii in (("A", iA), ("B", iB)):
    f = os.path.join(a.data, "data", f"{a.wh:g}_{int(a.alpha):02d}_0,0_000_{wname}.txt")
    obs = load(f)
    F = RegularGridInterpolator((g.yc[jj] / H, g.zc[kk] / H), cp[ii][np.ix_(jj, kk)], bounds_error=False, fill_value=None)
    pts = np.c_[obs[:, 0], np.clip(obs[:, 1], g.zc[kk[0]] / H, g.zc[kk[-1]] / H)]
    pred = F(pts)
    walls[wname] = dict(y=obs[:, 0], z=obs[:, 1], obs=obs[:, 2], pred=pred)
    res[f"wall_{wname}"] = metrics(obs[:, 2], pred)
allo = np.concatenate([walls[w]["obs"] for w in walls]); allp = np.concatenate([walls[w]["pred"] for w in walls])
res["both_walls"] = metrics(allo, allp)
print(json.dumps(res, indent=1, default=float), flush=True)
json.dump(res, open(os.path.join(out, "summary.json"), "w"), indent=1, default=float)
np.savez_compressed(os.path.join(out, "walls.npz"), **{f"{w}_{k}": v for w in walls for k, v in walls[w].items()})
np.savez_compressed(os.path.join(out, "fields.npz"), xc=g.xc, yc=g.yc, zc=g.zc, u=s.u, v=s.v, w=s.w, k=s.k, c=c, solid=g.solid)
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 2, figsize=(13, 5.5), dpi=130, sharex=True)
    for r_, wname in enumerate(("A", "B")):
        wd = walls[wname]; vmax = max(wd["obs"].max(), wd["pred"].max())
        for c_, (lab, val) in enumerate((("CODASC (measurement)", wd["obs"]), ("emc3d", wd["pred"]))):
            tc = ax[r_, c_].tricontourf(wd["y"], wd["z"], val, levels=np.linspace(0, vmax, 21), cmap="viridis")
            ax[r_, c_].set_title(f"wall {wname}: {lab}"); ax[r_, c_].set_ylabel("z/H")
        fig.colorbar(tc, ax=ax[r_, :], label="c+")
    for x_ in ax[-1]: x_.set_xlabel("y/H")
    fig.suptitle(f"CODASC W/H={a.wh:g}, alpha={a.alpha:g}°, d=H/{a.res}: FAC2 A {res['wall_A']['FAC2']:.2f}, B {res['wall_B']['FAC2']:.2f}")
    fig.savefig(os.path.join(out, "fig_codasc.png")); plt.close(fig)
except Exception as e:
    print("figure:", e)
print(f"Done: {out} ({time.time()-t0:.0f} s)")
