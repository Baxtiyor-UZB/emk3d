"""v0.10: Tashkent traffic scenario — linear combination of the basis fields (demo_city.py --basis).
  python tash_emissions.py <dir: tb_dx*_th*/fields_th*.npz> --q_free 2800 --q_queue 6000 --L 200 [--q_free1 ...] --out traffic
c = Σ_r (q_free_r / q_b) · c_R_r + ((q_queue − q_free/2) / q_b) · Σ_{interval ⊂ [0, L)} c_Q_interval
  q_free  — free-flow NOx emission of one 8-lane road (both directions), µg/(m s)  [--q_free1: second road, defaults to q_free]
  q_queue — emission of the 4 queued inbound lanes, µg/(m s) (density × per-vehicle emission); applied to the inbound half-width
  L       — queue length, m (must be one of the basis interval boundaries: 150, 200, 250)
Output: <out>.json, <out>.md (pedestrian statistics at z = 2 m, NOx, µg/m³), <out>_map.png, linearity check (c = c_R0 + c_R1).
"""
import sys, os, glob, json, argparse
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("root"); ap.add_argument("--q_free", type=float, required=True); ap.add_argument("--q_free1", type=float, default=None)
ap.add_argument("--q_queue", type=float, required=True); ap.add_argument("--L", type=float, required=True)
ap.add_argument("--z", type=float, default=2.0); ap.add_argument("--Lc", type=float, default=600.0)
ap.add_argument("--out", default="traffic"); ap.add_argument("--glob", default="tb_dx*_th*")
ap.add_argument("--field", default=None, help="direct scenario field (demo_city --combo), e.g. c_markaziy (the central scenario); if given, used instead of the linear combination")
a = ap.parse_args()


def widths(xc):
    f = np.empty(xc.size + 1); f[1:-1] = 0.5 * (xc[1:] + xc[:-1]); f[0] = 2 * xc[0] - f[1]; f[-1] = 2 * xc[-1] - f[-2]
    return np.diff(f)


res = {}; maps = []
for f in sorted(glob.glob(os.path.join(a.root, a.glob, "fields_th*.npz"))):
    n = os.path.basename(os.path.dirname(f)); d = np.load(f)
    sj = json.load(open(os.path.join(os.path.dirname(f), "summary.json"))); v = list(sj.values())[0]; qb = v["basis_q"]
    qf = [a.q_free, a.q_free1 if a.q_free1 is not None else a.q_free]
    c = qf[0] / qb * d["c_R0"] + qf[1] / qb * d["c_R1"]
    bands = sorted((k for k in d.files if k.startswith("c_Q")), key=lambda k: float(k[3:].split("_")[0]))
    used = [k for k in bands if float(k[3:].split("_")[1]) <= a.L + 1e-9]
    assert used and abs(float(used[-1][3:].split("_")[1]) - a.L) < 1e-9, f"L={a.L} is not a basis boundary: {bands}"
    wq = (a.q_queue - 0.5 * np.mean(qf)) / qb
    for k in used: c = c + wq * d[k]
    if a.field: c = d[a.field]   # exact (single solve); the emission total below is evaluated from the basis
    lin = float(np.abs(d["c"] - d["c_R0"] - d["c_R1"]).max() / np.abs(d["c"]).max())   # linearity / solver accuracy
    xc, yc, zc = d["xc"], d["yc"], d["zc"]; fl = ~d["solid"]
    kp = int(np.clip(np.searchsorted(zc, a.z), 1, zc.size - 1)); wz = (a.z - zc[kp - 1]) / (zc[kp] - zc[kp - 1])
    m = (xc[:, None] > 0) & (xc[:, None] < a.Lc) & (yc[None, :] > 0) & (yc[None, :] < a.Lc) & fl[:, :, kp - 1] & fl[:, :, kp]
    zi = lambda F: (1 - wz) * F[:, :, kp - 1] + wz * F[:, :, kp]
    aw = (widths(xc)[:, None] * widths(yc)[None, :])[m]; cp_ = zi(c)[m]
    tot = (v["basis"][a.field[2:]]["total_ug_s"] if a.field else
           sum(v["basis"][f"R{r}"]["total_ug_s"] * qf[r] / qb for r in range(2)) + sum(v["basis"][k[2:]]["total_ug_s"] * wq for k in used))
    res[n] = dict(theta=v["theta"], iters=v["iters"], final_res=v["final_res"], linearity=lin,
                  balance_max=max(b["balance"] for b in v["basis"].values()), emission_g_s=tot * 1e-6,
                  c_mean=float((cp_ * aw).sum() / aw.sum()), c_p95=float(np.percentile(cp_, 95)), c_p99=float(np.percentile(cp_, 99)),
                  c_max=float(cp_.max()), frac_gt_200=float(aw[cp_ > 200].sum() / aw.sum()))
    cz = zi(c).copy(); cz[~(fl[:, :, kp - 1] & fl[:, :, kp])] = np.nan; maps.append((n, v["theta"], xc, yc, cz))
    print(n, json.dumps(res[n]))
json.dump(dict(args=vars(a), runs=res), open(a.out + ".json", "w"), indent=1)
rows = [f"# Traffic scenario: q_free = {a.q_free:g} (+{a.q_free1 if a.q_free1 is not None else a.q_free:g}) µg/(m s), "
        f"queue q = {a.q_queue:g} µg/(m s), L = {a.L:g} m — NOx, z = {a.z:g} m\n",
        "| run | θ | it | residual | emission, g/s | c̄ | c₉₅ | c₉₉ | c_max | area c > 200, % | linearity | balance |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|"]
for n, r in res.items():
    rows.append(f"| {n} | {r['theta']:g}° | {r['iters']} | {r['final_res']:.1e} | {r['emission_g_s']:.2f} | {r['c_mean']:.1f} | {r['c_p95']:.0f} | "
                f"{r['c_p99']:.0f} | {r['c_max']:.0f} | {100 * r['frac_gt_200']:.1f} | {r['linearity']:.0e} | {r['balance_max']:.0e} |")
open(a.out + ".md", "w").write("\n".join(rows) + "\n"); print("\n".join(rows))
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    mp = [t for t in maps if "dx4" in t[0]]; mp.sort(key=lambda t: t[1])
    if mp:
        vmax = np.nanpercentile(np.concatenate([t[4][np.isfinite(t[4])] for t in mp]), 99.5)
        nc = 4; nr = int(np.ceil(len(mp) / nc)); fig, ax = plt.subplots(nr, nc, figsize=(4.2 * nc, 4.0 * nr), dpi=130, squeeze=False)
        for i, (n, th, xc, yc, cz) in enumerate(mp):
            ax_ = ax[i // nc, i % nc]; X, Y = np.meshgrid(xc, yc, indexing="ij")
            im = ax_.pcolormesh(X, Y, cz, shading="auto", cmap="magma", vmin=0, vmax=vmax)
            t = np.radians(th); ax_.arrow(60, 540, 50 * np.cos(t), 50 * np.sin(t), width=6, color="c")
            ax_.set_xlim(0, a.Lc); ax_.set_ylim(0, a.Lc); ax_.set_aspect("equal"); ax_.set_title(f"θ = {th:g}°: c̄ = {res[n]['c_mean']:.0f} µg/m³", fontsize=9)
        for j in range(len(mp), nr * nc): ax[j // nc, j % nc].axis("off")
        fig.colorbar(im, ax=ax, label=f"NOx, µg/m³ (z = {a.z:g} m)", shrink=0.8); fig.savefig(a.out + "_map.png"); plt.close(fig)
except Exception as e:
    print("figure:", e)
