"""Val-3: CODASC (Gromke & Ruck, KIT) — isolated street canyon, W/H = 1, L/H = 10, tree-free, wind perpendicular to the canyon.
3D run: two buildings (H x H x 10H), spacing W = H; 4 line sources on the ground (extending `--src_ext` H beyond the canyon at each end).
Symmetry: plane y = 0 (half domain). Measurements: on walls A (sheltered from the wind, leeward) and B (facing the wind, windward)
c+ = c u_H H / q_l, 100 x 7 points (data/codasc/codasc_A.txt, codasc_B.txt) — full along-canyon distribution (only y = 0 in the 2D run).
  python codasc3d.py --res 8                      # H/8 (fast), standard k-eps
  python codasc3d.py --res 16 --turb kl           # H/16, Kato–Launder
Output: summary.json (FAC2, FB, NMSE, R: wall A, B, total; centre |y/H|<2 and ends), walls.csv, fig_codasc.png
"""
import sys, os, argparse, time, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
from emc3d.core import Grid, Solver, stretch, INLET, OUTLET, WALL, SYMM, CMU, KAPPA
ap = argparse.ArgumentParser()
ap.add_argument("--res", type=int, default=8, help="cells per H")
ap.add_argument("--turb", choices=["ske", "kl"], default="ske"); ap.add_argument("--sct", type=float, default=0.7)
ap.add_argument("--I", type=float, default=0.10, help="inflow turbulence intensity"); ap.add_argument("--scheme", default="tvd")
ap.add_argument("--src_ext", type=float, default=0.92, help="how far the source extends beyond the canyon end, in H (1.42 m / 1.20 m)")
ap.add_argument("--xup", type=float, default=5.0); ap.add_argument("--xdown", type=float, default=15.0)
ap.add_argument("--ylat", type=float, default=5.0, help="from the building end to the lateral boundary, H"); ap.add_argument("--ztop", type=float, default=6.0)
ap.add_argument("--iters", type=int, default=4000); ap.add_argument("--tol", type=float, default=1e-6)
ap.add_argument("--alpha_u", type=float, default=0.7); ap.add_argument("--out", default=None)
ap.add_argument("--quasi2d", action="store_true", help="quasi-2D check: 3 cells in y, infinite canyon — comparison with the 2D solver of the authors' earlier 2D paper")
ap.add_argument("--data", default=os.path.join(os.path.dirname(HERE), "data", "codasc"))
a = ap.parse_args()
H = 0.12; UH = 4.7; d = H / a.res; Lh = 5.0 * H        # half-length
out = a.out or f"run_codasc_res{a.res}_{a.turb}_sct{a.sct:g}"; os.makedirs(out, exist_ok=True)
# --- grid: x: building1 [0,H], canyon [H,2H], building2 [2H,3H]; fine zone x in [-H, 4H], y in [0, 6.5H], z in [0, 2H]
xf = np.concatenate([stretch(-H, -a.xup * H, d, 1.15, exact=True)[::-1][:-1], np.arange(-H, 4 * H + 1e-9, d), stretch(4 * H, (3 + a.xdown) * H, d, 1.15, exact=True)[1:]])
yf = np.concatenate([np.arange(0, 6.5 * H + 1e-9, d), stretch(6.5 * H, (5 + a.ylat) * H, d, 1.15, exact=True)[1:]])
zf = np.concatenate([np.arange(0, 2 * H + 1e-9, d), stretch(2 * H, a.ztop * H, d, 1.15, exact=True)[1:]])
if a.quasi2d:
    yf = np.arange(0, 3 * d + 1e-12, d); Lh = 1e9; out = out + "_q2d"; os.makedirs(out, exist_ok=True)
g = Grid(xf, yf, zf); XC, YC, ZC = np.meshgrid(g.xc, g.yc, g.zc, indexing="ij")
solid = (((XC > 0) & (XC < H)) | ((XC > 2 * H) & (XC < 3 * H))) & (YC < Lh) & (ZC < H)
g.set_solid(solid)
print(f"Grid {g.nx}x{g.ny}x{g.nz} = {g.N} cells (half domain), d = H/{a.res}; model={a.turb}, Sc_t={a.sct}", flush=True)
bc = {"xm": INLET, "xp": OUTLET, "ym": SYMM, "yp": SYMM, "zm": WALL, "zp": SYMM}
s = Solver(g, scheme=a.scheme, turbulence=True, bcs=bc, verbose=True); s.turb_model = a.turb; s.sct = a.sct
zc = g.zc[None, :] * np.ones((g.ny, 1))
U = UH * np.maximum(zc / H, 1e-10) ** 0.30; K = 1.5 * (a.I * U) ** 2; E = CMU ** 0.75 * K ** 1.5 / (KAPPA * np.maximum(zc, 1e-6))
s.set_inlet("xm", u=U, v=0.0, w=0.0, k=K, eps=E)
s.init_fields(); t0 = time.time()
s.run(iters=a.iters, tol=a.tol, alpha_u=a.alpha_u, alpha_p=0.3, ramp=100, log_every=100); tflow = time.time() - t0
# --- source: 4 lines, x_m = H (1 + (2m-1)/8), ground cell, y in [0, Lh + src_ext H]; q_l = 1 (total, per unit length)
ql = 1.0; S = np.zeros_like(s.u); ys = Lh + a.src_ext * H
if a.quasi2d: ys = 1e9
for m in range(1, 5):
    i = int(np.argmin(np.abs(g.xc - H * (1.0 + (2 * m - 1) / 8.0))))
    cover = np.clip(np.minimum(g.yf[1:], ys) - g.yf[:-1], 0.0, None)      # source length in each cell
    S[i, :, 0] += s.rho * (ql / 4.0) * cover                               # with rho: c in kg/m^3 (the equation is multiplied by rho)
c = s.solve_scalar(S, iters=3000, tol=1e-8); bal = s.scalar_balance(S)
cp = c * UH * H / ql
# --- wall profiles: A — canyon column adjacent to the rear wall of building 1; B — column adjacent to the front wall of building 2
iA = np.where((g.xc > H) & (g.xc < 2 * H))[0][0]; iB = np.where((g.xc > H) & (g.xc < 2 * H))[0][-1]
kin = g.zc < H; zt = np.linspace(0, 1, 7)
def wall(i):
    """(ny_canyon, 7): interpolation to z/H = 0..1 for each y (at the ends, the nearest canyon cell — as in the authors' earlier 2D paper)."""
    jj = np.where(g.yc < Lh)[0]
    return g.yc[jj] / H, np.array([np.interp(zt, g.zc[kin] / H, cp[i, j, kin]) for j in jj])
yA, WA = wall(iA); yB, WB = wall(iB)
def load(name):
    D = np.loadtxt(os.path.join(a.data, name), skiprows=1); return D[:, 0], D[:, 1], D[:, 2]
def model_at(yw, W, yo, zo):
    k = np.rint(zo * 6).astype(int)
    if a.quasi2d: return W[1, k]
    return np.array([np.interp(abs(y), yw, W[:, kk]) for y, kk in zip(yo, k)])
def metrics(o, p):
    o = np.asarray(o); p = np.asarray(p); ok = (o > 0) & (p > 0)
    r = p[ok] / o[ok]
    return dict(n=int(ok.sum()), FAC2=float(np.mean((r >= 0.5) & (r <= 2.0))), FB=float(2 * (o.mean() - p.mean()) / (o.mean() + p.mean())),
                NMSE=float(np.mean((o - p) ** 2) / (o.mean() * p.mean())), R=float(np.corrcoef(o, p)[0, 1]),
                mean_obs=float(o.mean()), mean_mod=float(p.mean()))
res = dict(res=a.res, turb=a.turb, sct=a.sct, I=a.I, cells=int(g.N), iters=len(s.hist), final_res=float(s.res), flow_time_s=tflow,
           scalar_balance=float(bal), scalar_info=s.scalar_info, neg_cells=int((c < 0).sum()))
rows = []; allo = []; allp = []
for nm, (yw, W) in (("A", (yA, WA)), ("B", (yB, WB))):
    yo, zo, co = load(f"codasc_{nm}.txt"); pm = model_at(yw, W, yo, zo)
    res[f"wall_{nm}"] = metrics(co, pm)
    cen = np.abs(yo) < 2.0; res[f"wall_{nm}_centre(|y/H|<2)"] = metrics(co[cen], pm[cen]); res[f"wall_{nm}_ends(|y/H|>=2)"] = metrics(co[~cen], pm[~cen])
    y0 = np.abs(yo) < 0.06; res[f"wall_{nm}_y0"] = dict(obs=[float(v) for v in co[y0][np.argsort(zo[y0])]], mod=[float(v) for v in pm[y0][np.argsort(zo[y0])]])
    allo.append(co); allp.append(pm); rows += [(nm, y, z, o, p) for y, z, o, p in zip(yo, zo, co, pm)]
res["both_walls"] = metrics(np.concatenate(allo), np.concatenate(allp))
print(json.dumps(res, indent=1)); json.dump(res, open(os.path.join(out, "summary.json"), "w"), indent=1)
with open(os.path.join(out, "walls.csv"), "w") as f:
    f.write("wall,y/H,z/H,c+_codasc,c+_model\n"); f.writelines(f"{r[0]},{r[1]:.4f},{r[2]:.4f},{r[3]:.4f},{r[4]:.4f}\n" for r in rows)
np.savez_compressed(os.path.join(out, "fields.npz"), xc=g.xc, yc=g.yc, zc=g.zc, u=s.u, v=s.v, w=s.w, p=s.p, k=s.k, eps=s.eps, c=c, solid=g.solid)
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 3, figsize=(15, 8), dpi=130)
    for r_, (nm, (yw, W)) in enumerate((("A", (yA, WA)), ("B", (yB, WB)))):
        yo, zo, co = load(f"codasc_{nm}.txt")
        for kk, col in ((1, "C0"), (3, "C1"), (5, "C2")):
            mk = np.rint(zo * 6).astype(int) == kk; o = np.argsort(yo[mk])
            ax[r_, 0].plot(yo[mk][o], co[mk][o], "o", ms=3, color=col, label=f"CODASC z/H={kk/6:.2f}")
            ax[r_, 0].plot(np.r_[-yw[::-1], yw], np.r_[W[::-1, kk], W[:, kk]], "-", color=col, label="emc3d" if kk == 1 else None)
        ax[r_, 0].set_xlabel("y/H"); ax[r_, 0].set_ylabel("c+"); ax[r_, 0].set_title(f"Wall {nm}: along-canyon distribution"); ax[r_, 0].legend(fontsize=7)
        for y0_, col in ((0.0, "C0"), (2.5, "C1"), (4.5, "C2")):
            yu = np.unique(yo); yy = yu[np.argmin(np.abs(yu - y0_))]; mk = yo == yy; o = np.argsort(zo[mk])
            ax[r_, 1].plot(co[mk][o], zo[mk][o], "o", color=col, label=f"CODASC y/H={yy:.2f}")
            ax[r_, 1].plot([np.interp(yy, yw, W[:, kk]) for kk in range(7)], zt, "-", color=col)
        ax[r_, 1].set_xlabel("c+"); ax[r_, 1].set_ylabel("z/H"); ax[r_, 1].set_title(f"Wall {nm}: vertical profiles"); ax[r_, 1].legend(fontsize=7)
        pm = model_at(yw, W, yo, zo); lim = max(co.max(), pm.max()) * 1.05
        ax[r_, 2].loglog(co, pm, ".", ms=4); ax[r_, 2].plot([0.5, lim], [0.5, lim], "k-", lw=0.8)
        ax[r_, 2].plot([0.5, lim], [1.0, 2 * lim], "k--", lw=0.6); ax[r_, 2].plot([1.0, lim], [0.5, lim / 2], "k--", lw=0.6)
        m_ = res[f"wall_{nm}"]; ax[r_, 2].set_title(f"Wall {nm}: FAC2={m_['FAC2']:.2f}, FB={m_['FB']:+.2f}, NMSE={m_['NMSE']:.2f}, R={m_['R']:.2f}")
        ax[r_, 2].set_xlabel("c+ CODASC"); ax[r_, 2].set_ylabel("c+ emc3d")
    fig.suptitle(f"CODASC W/H=1, L/H=10 — emc3d H/{a.res}, {a.turb}, Sc_t={a.sct:g}"); fig.tight_layout(); fig.savefig(os.path.join(out, "fig_codasc.png")); plt.close(fig)
except Exception as e:
    print("figure:", e)
print(f"Done: {out}/ ({time.time()-t0:.0f} s)")
