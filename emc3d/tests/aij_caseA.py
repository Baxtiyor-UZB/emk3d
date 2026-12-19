"""Val-1: AIJ UWE benchmark Case A — 1:1:2 building (b = 0.08 m, H = 2b), Meng & Hibi (1998) wind-tunnel data.
Data: Zenodo doi:10.5281/zenodo.15050147 (CC BY 4.0) — AF_caseA.csv (approaching flow), RS-caseA.csv (186 points).
Inflow: measured U(z), k(z); eps = sqrt(Cmu) k dU/dz (local equilibrium; dU/dz from the log-log slope). Building centre at the origin.
Comparison: U, V, W, k at 186 points (trilinear); hit rate q (|P-O| <= W or |P-O|/|O| <= D), FAC2(k), R.
  python aij_caseA.py --res 8 --turb std --data data/aij/caseA   (default: data/aij/caseA of this repository)
"""
import sys, os, argparse, time, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from emc3d.core import Grid, Solver, stretch, wind_bcs, INLET, CMU

ap = argparse.ArgumentParser()
ap.add_argument("--res", type=int, default=8, help="cells per b")
ap.add_argument("--turb", default="std", choices=["std", "kl"])
ap.add_argument("--up", type=float, default=5.0, help="in units of H"); ap.add_argument("--down", type=float, default=15.0)
ap.add_argument("--lat", type=float, default=5.0); ap.add_argument("--top", type=float, default=6.0)
ap.add_argument("--D", type=float, default=0.25, help="hit rate: relative threshold"); ap.add_argument("--Wfac", type=float, default=0.05, help="hit rate: absolute threshold / U_H")
ap.add_argument("--tol", type=float, default=1e-6); ap.add_argument("--iters", type=int, default=10000)
ap.add_argument("--alpha_u", type=float, default=0.7); ap.add_argument("--alpha_p", type=float, default=0.3)
ap.add_argument("--data", default=os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "data", "aij", "caseA"))
ap.add_argument("--out", default=None)
a = ap.parse_args()
b = 0.08; H = 2 * b; d = b / a.res
out = a.out or f"aijA_{a.turb}_r{a.res}"; os.makedirs(out, exist_ok=True)

def axis(f0, f1, lo, hi):
    fine = np.arange(round(f0 / d), round(f1 / d) + 1) * d
    left = stretch(fine[0], lo, d, 1.12, exact=True)[::-1][:-1] if lo < fine[0] - 1e-12 else np.array([])
    right = stretch(fine[-1], hi, d, 1.12, exact=True)[1:] if hi > fine[-1] + 1e-12 else np.array([])
    return np.concatenate([left, fine, right])
xf = axis(-1.5 * b, 4.0 * b, -0.5 * b - a.up * H, 0.5 * b + a.down * H)
yf = axis(-2.5 * b, 2.5 * b, -0.5 * b - a.lat * H, 0.5 * b + a.lat * H)
zf = np.concatenate([np.arange(0, round(4 * b / d) + 1) * d, stretch(4 * b, a.top * H, d, 1.12, exact=True)[1:]])
g = Grid(xf, yf, zf)
X, Y, Z = np.meshgrid(g.xc, g.yc, g.zc, indexing="ij")
g.set_solid((np.abs(X) < b / 2) & (np.abs(Y) < b / 2) & (Z < H))
print(f"AIJ Case A (1:1:2), turb={a.turb}: grid {g.nx}x{g.ny}x{g.nz} = {g.N} cells, d = b/{a.res}", flush=True)

af = np.genfromtxt(os.path.join(a.data, "AF_caseA.csv"), delimiter=",", skip_header=1, encoding="utf-8-sig")
zt, Ut, kt = af[:, 0], af[:, 1], af[:, 5]
lz, lU = np.log(zt), np.log(Ut)
alpha_loc = np.gradient(lU, lz)                       # d lnU / d lnz
a_top = np.polyfit(lz[-6:], lU[-6:], 1)[0]            # exponent for the upper part
UH = float(np.interp(H, zt, Ut))
def profiles(z):
    zz = np.clip(z, 1e-4, None)
    U = np.where(zz <= zt[-1], np.exp(np.interp(np.log(zz), lz, lU)), Ut[-1] * (zz / zt[-1]) ** a_top)
    k = np.interp(np.log(zz), lz, kt)                  # outside the table — end value
    al = np.where(zz <= zt[-1], np.interp(np.log(zz), lz, alpha_loc), a_top)
    eps = np.sqrt(CMU) * k * np.maximum(al, 0.02) * U / zz
    return U, k, eps
bc = wind_bcs(0.0)
s = Solver(g, scheme="tvd", turbulence=True, bcs=bc, verbose=True, turb_model=a.turb)
U, k, e = profiles(g.zc[None, :] * np.ones((g.ny, 1)))
s.set_inlet("xm", u=U, v=0.0, w=0.0, k=k, eps=e)
s.init_fields(); t0 = time.time()
s.run(iters=a.iters, tol=a.tol, alpha_u=a.alpha_u, alpha_p=a.alpha_p, ramp=100, log_every=100)
tflow = time.time() - t0

from scipy.interpolate import RegularGridInterpolator
rs = np.genfromtxt(os.path.join(a.data, "RS-caseA.csv"), delimiter=",", skip_header=1, encoding="utf-8-sig")
P = rs[:, 1:4]
inside = (np.abs(P[:, 0]) < b / 2) & (np.abs(P[:, 1]) < b / 2) & (P[:, 2] < H)
def I(f):
    f = f.copy(); f[g.solid] = np.nan
    return RegularGridInterpolator((g.xc, g.yc, g.zc), f, bounds_error=False, fill_value=np.nan)(P)
pred = {n: I(getattr(s, n)) for n in ("u", "v", "w", "k")}
obs = {"u": rs[:, 4], "v": rs[:, 5], "w": rs[:, 6], "k": rs[:, 10]}
ok = ~inside & np.isfinite(pred["u"])
W = a.Wfac * UH
def hit(o, p): return float(np.mean((np.abs(p - o) <= W) | (np.abs(p - o) <= a.D * np.abs(o))))
def fac2(o, p): r = p / o; return float(np.mean((r >= 0.5) & (r <= 2.0)))
res = dict(res=a.res, turb=a.turb, cells=int(g.N), UH=UH, iters=len(s.hist), flow_time_s=tflow, final_res=float(s.res),
           n_points=int(ok.sum()), n_inside_or_nan=int((~ok).sum()), W_abs=W, D=a.D)
for n in ("u", "v", "w"):
    res[f"hit_{n}"] = hit(obs[n][ok], pred[n][ok]); res[f"R_{n}"] = float(np.corrcoef(obs[n][ok], pred[n][ok])[0, 1])
Uo = np.sqrt(obs["u"] ** 2 + obs["v"] ** 2 + obs["w"] ** 2); Up = np.sqrt(pred["u"] ** 2 + pred["v"] ** 2 + pred["w"] ** 2)
res["hit_Umag"] = hit(Uo[ok], Up[ok]); res["FAC2_k"] = fac2(obs["k"][ok], pred["k"][ok]); res["R_k"] = float(np.corrcoef(obs["k"][ok], pred["k"][ok])[0, 1])
res["k_mean_obs_pred"] = [float(obs["k"][ok].mean()), float(pred["k"][ok].mean())]
# reattachment length: sign of u on the line y=0, z/b=0.125 (model and measurement)
def xr_line(xs, us):
    for i in range(len(xs) - 1):
        if xs[i] > b / 2 and us[i] < 0 <= us[i + 1]:
            return float((xs[i] + (xs[i + 1] - xs[i]) * (-us[i]) / (us[i + 1] - us[i]) - b / 2) / b)
    return float("nan")
m = (np.abs(P[:, 1]) < 1e-9) & (np.abs(P[:, 2] / b - 0.125) < 1e-6); o_ = np.argsort(P[m, 0])
res["XR_over_b_obs_points"] = xr_line(P[m, 0][o_], obs["u"][m][o_])
j0 = int(np.argmin(np.abs(g.yc))); kz = int(np.argmin(np.abs(g.zc - 0.125 * b)))
uy = 0.5 * (s.u[:, j0, kz] + s.u[:, j0 - 1 if g.yc[j0] > 0 else j0 + 1, kz])
res["XR_over_b_model"] = xr_line(g.xc, uy)
print(json.dumps(res, indent=1), flush=True)
json.dump(res, open(os.path.join(out, "summary.json"), "w"), indent=1)
np.savez_compressed(os.path.join(out, "points.npz"), P=P, ok=ok, **{f"obs_{n}": v for n, v in obs.items()}, **{f"pred_{n}": v for n, v in pred.items()})
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6), dpi=130)
    for i, (n, lab) in enumerate((("u", "U, m/s"), ("w", "W, m/s"), ("k", "k, m²/s²"))):
        ax[i].plot(obs[n][ok], pred[n][ok], "o", ms=3); lo, hi = np.nanmin([obs[n][ok], pred[n][ok]]), np.nanmax([obs[n][ok], pred[n][ok]])
        ax[i].plot([lo, hi], [lo, hi], "k-", lw=0.8)
        if n == "k": ax[i].plot([lo, hi], [2 * lo, 2 * hi], "k:", lw=0.6); ax[i].plot([lo, hi], [lo / 2, hi / 2], "k:", lw=0.6)
        ax[i].set_xlabel(f"measured {lab}"); ax[i].set_ylabel(f"computed {lab}"); ax[i].grid(alpha=0.3)
    ax[0].set_title(f"hit(U)={res['hit_u']:.2f}"); ax[1].set_title(f"hit(W)={res['hit_w']:.2f}"); ax[2].set_title(f"FAC2(k)={res['FAC2_k']:.2f}")
    fig.suptitle(f"AIJ Case A, {a.turb}, h=b/{a.res}"); fig.tight_layout(); fig.savefig(os.path.join(out, "fig_scatter.png")); plt.close(fig)
except Exception as ex:
    print("figure:", ex)
print(f"Done: {out} ({time.time()-t0:.0f} s)")
