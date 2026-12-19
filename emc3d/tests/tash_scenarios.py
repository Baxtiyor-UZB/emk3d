"""Tashkent traffic-scenario table (results of demo_city.py --combo) + NOx -> NO2 bounding estimate.
  python tash_scenarios.py <dir with ts_dx*_th*/fields_th*.npz> --out results/14_traffic_scenarios/scenarios
Pedestrian level exactly at z = 2 m (linear interpolation), 0 < x, y < 600 m, fluid cells; c is NOx (NO2-equiv.), µg/m³, peak hour.
NO2: NO2 = A·NOx/(NOx + B) + C·NOx (Romberg 1996: 103/130/0.005; Bächlin & Bösinger 2008: 29/35/0.217); traffic contribution
ΔNO2 = NO2(NOx_bg + c) − NO2(NOx_bg), where NOx_bg is an **assumption** (--bg, µg/m³), not a measurement.
Scenario identifiers in the field files (c_<name>) and run_scenarios.sh are Uzbek (markaziy, past, yuqori); they are
reported under English names (central, low, high) via label().
"""
import sys, os, glob, json, argparse
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("root"); ap.add_argument("--out", default="scenarios"); ap.add_argument("--z", type=float, default=2.0)
ap.add_argument("--Lc", type=float, default=600.0); ap.add_argument("--bg", type=float, nargs="+", default=[40.0, 80.0])
a = ap.parse_args()
CURVES = {"Romberg1996": (103.0, 130.0, 0.005), "Baechlin2008": (29.0, 35.0, 0.217)}
no2 = lambda nox, A, B, C: A * nox / (nox + B) + C * nox
NAMES = {"markaziy": "central", "past": "low", "yuqori": "high"}


def label(sc):
    """Scenario identifier -> English name (suffixes such as _L150 are kept)."""
    base, sep, suf = sc.partition("_")
    return NAMES.get(base, base) + sep + suf


def widths(xc):
    f = np.empty(xc.size + 1); f[1:-1] = 0.5 * (xc[1:] + xc[:-1]); f[0] = 2 * xc[0] - f[1]; f[-1] = 2 * xc[-1] - f[-2]
    return np.diff(f)


res = {}; maps = {}
for f in sorted(glob.glob(os.path.join(a.root, "ts_dx*_th*", "fields_th*.npz"))):
    n = os.path.basename(os.path.dirname(f)); d = np.load(f)
    v = list(json.load(open(os.path.join(os.path.dirname(f), "summary.json"))).values())[0]
    xc, yc, zc = d["xc"], d["yc"], d["zc"]; fl = ~d["solid"]
    kp = int(np.clip(np.searchsorted(zc, a.z), 1, zc.size - 1)); wz = (a.z - zc[kp - 1]) / (zc[kp] - zc[kp - 1])
    m = (xc[:, None] > 0) & (xc[:, None] < a.Lc) & (yc[None, :] > 0) & (yc[None, :] < a.Lc) & fl[:, :, kp - 1] & fl[:, :, kp]
    zi = lambda F: (1 - wz) * F[:, :, kp - 1] + wz * F[:, :, kp]
    aw = (widths(xc)[:, None] * widths(yc)[None, :])[m]
    for k in d.files:
        if not k.startswith("c_"): continue
        sc = k[2:]; inf = v["basis"][sc]; cz = zi(d[k]); c = cz[m]
        r = dict(theta=v["theta"], dx=float(np.median(np.diff(xc[(xc > 0) & (xc < a.Lc)]))), iters=v["iters"], final_res=v["final_res"],
                 emission_g_s=inf["total_ug_s"] * 1e-6, balance=inf["balance"], neg=inf["neg_cells"],
                 c_mean=float((c * aw).sum() / aw.sum()), c_p95=float(np.percentile(c, 95)), c_p99=float(np.percentile(c, 99)), c_max=float(c.max()))
        for bg in a.bg:
            for cn, (A, B, C) in CURVES.items():
                r[f"dNO2_mean_{cn}_bg{bg:g}"] = float(((no2(bg + c, A, B, C) - no2(bg, A, B, C)) * aw).sum() / aw.sum())
        res.setdefault(label(sc), {})[n] = r
        if label(sc) == "central" and "dx4" in n:
            cm = cz.copy(); cm[~(fl[:, :, kp - 1] & fl[:, :, kp])] = np.nan; maps[n] = (v["theta"], xc, yc, cm)
json.dump(dict(args=vars(a), scenarios=res), open(a.out + ".json", "w"), indent=1)

L = [f"# Traffic scenarios — NOx, z = {a.z:g} m, peak hour (emissions: `EMISSIONS.md`)\n"]
for sc, rr in res.items():
    L += [f"\n## {sc}\n", "| run | θ | emission, g/s | c̄ | c₉₅ | c₉₉ | c_max | mean ΔNO₂ (background NOx " + "/".join(f"{b:g}" for b in a.bg)
          + "; Romberg–Bächlin) | balance | negative |", "|---|---|---|---|---|---|---|---|---|---|"]
    for n, r in sorted(rr.items(), key=lambda t: (t[1]["dx"], t[1]["theta"])):
        dn = "; ".join(f"{min(r[f'dNO2_mean_{c}_bg{b:g}'] for c in CURVES):.1f}–{max(r[f'dNO2_mean_{c}_bg{b:g}'] for c in CURVES):.1f}" for b in a.bg)
        L.append(f"| {n} | {r['theta']:g}° | {r['emission_g_s']:.2f} | {r['c_mean']:.1f} | {r['c_p95']:.0f} | {r['c_p99']:.0f} | {r['c_max']:.0f} | {dn} | "
                 f"{r['balance']:.0e} | {r['neg']} |")
    d4 = [r for r in rr.values() if abs(r["dx"] - 4) < 0.1]
    if d4: L.append(f"\ndx = 4 m, {len(d4)} directions: c̄ {min(r['c_mean'] for r in d4):.1f}–{max(r['c_mean'] for r in d4):.1f}, "
                    f"c₉₅ {min(r['c_p95'] for r in d4):.0f}–{max(r['c_p95'] for r in d4):.0f} µg/m³")
mk = res.get("central", {})
if "ts_dx2_th45" in mk and "ts_dx4_th45" in mk:
    p0, p1 = mk["ts_dx4_th45"], mk["ts_dx2_th45"]
    L.append("\n**Grid check (central, θ = 45°), dx 4 → 2 m:** " + ", ".join(f"{k} {100 * (p1[k] - p0[k]) / p0[k]:+.1f} %" for k in ("c_mean", "c_p95", "c_p99", "c_max")))
L.append(f"\nNOx background ({', '.join(f'{b:g}' for b in a.bg)} µg/m³) — **assumed** (no background measurement for Tashkent; see NO2_SOURCES.md).")
L.append("\nScenario identifiers in the field files and `run_scenarios.sh`: " + ", ".join(f"{label(k)} = `{k}`" for k in NAMES) + ".")
open(a.out + ".md", "w").write("\n".join(L) + "\n"); print("\n".join(L))
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    mp = sorted(maps.values(), key=lambda t: t[0])
    if mp:
        vmax = np.nanpercentile(np.concatenate([t[3][np.isfinite(t[3])] for t in mp]), 99.5)
        nc = 4; nr = int(np.ceil(len(mp) / nc)); fig, ax = plt.subplots(nr, nc, figsize=(4.2 * nc, 4.0 * nr), dpi=130, squeeze=False)
        for i, (th, xc, yc, cm) in enumerate(mp):
            ax_ = ax[i // nc, i % nc]; X, Y = np.meshgrid(xc, yc, indexing="ij")
            im = ax_.pcolormesh(X, Y, cm, shading="auto", cmap="magma", vmin=0, vmax=vmax)
            t = np.radians(th); ax_.arrow(60, 540, 50 * np.cos(t), 50 * np.sin(t), width=6, color="c")
            ax_.set_xlim(0, a.Lc); ax_.set_ylim(0, a.Lc); ax_.set_aspect("equal")
            r = [x for x in mk.values() if x["theta"] == th and abs(x["dx"] - 4) < 0.1][0]
            ax_.set_title(f"θ = {th:g}°: c̄ = {r['c_mean']:.0f}, c₉₅ = {r['c_p95']:.0f} µg/m³", fontsize=9)
        for j in range(len(mp), nr * nc): ax[j // nc, j % nc].axis("off")
        fig.colorbar(im, ax=ax, label="NOx, µg/m³ (z = 2 m), central scenario", shrink=0.8); fig.savefig(a.out + "_map.png", bbox_inches="tight"); plt.close(fig)
except Exception as e:
    print("figure:", e)
