"""Summarise the Tashkent demo results: pedestrian-level metrics and maps for each wind direction.
  python tash_summary.py <results_dir>
Reads summary.json and fields_th*.npz from each tash_dx*_th* directory.
"""
import sys, os, glob, json, numpy as np

root = sys.argv[1] if len(sys.argv) > 1 else "."
runs = sorted(glob.glob(os.path.join(root, "tash_dx*_th*", "summary.json")))
rows = ["| run | θ | ground | model | it | flow, s | balance | c̄ (z=2 m) | c₉₅ | c₉₉ | c_max | Ū (z=2 m) |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|"]
recs = []
for f in runs:
    n = os.path.basename(os.path.dirname(f)); s = json.load(open(f)); v = list(s.values())[0]
    pd = v.get("pedestrian", {})
    rows.append(f"| {n} | {v['theta']:g}° | {v.get('ground', '?')} | {v.get('turb', '?')} | {v['iters']} | {v['flow_time_s']:.0f} | "
                f"{v['scalar_info']['balance']:.1e} | {pd.get('c_mean', float('nan')):.1f} | {pd.get('c_p95', float('nan')):.0f} | "
                f"{pd.get('c_p99', float('nan')):.0f} | {pd.get('c_max', float('nan')):.0f} | {pd.get('U_mean', float('nan')):.2f} |")
    recs.append((n, v))
md = "\n".join(rows) + "\n\nc — µg/m³ (road sources: provisional q = 417 µg/(m s) per lane; intersection queue ×3).\n"
open(os.path.join(root, "tash_table.md"), "w").write(md); print(md)

try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    main = [(n, v) for n, v in recs if n.startswith("tash_dx4_th") and n[len("tash_dx4_th"):].isdigit()]
    main.sort(key=lambda t: t[1]["theta"])
    if main:
        fields = []
        for n, v in main:
            d = np.load(glob.glob(os.path.join(root, n, "fields_th*.npz"))[0])
            k = int(np.argmin(np.abs(d["zc"] - 2.0))); c = d["c"][:, :, k].copy(); c[d["solid"][:, :, k]] = np.nan
            fields.append((n, v, d["xc"], d["yc"], c))
        vmax = np.nanpercentile(np.concatenate([f[4][np.isfinite(f[4])] for f in fields]), 99.5)
        nc = 4; nr = int(np.ceil(len(fields) / nc))
        fig, ax = plt.subplots(nr, nc, figsize=(4.2 * nc, 4.0 * nr), dpi=130, squeeze=False)
        for i, (n, v, xc, yc, c) in enumerate(fields):
            a = ax[i // nc, i % nc]; X, Y = np.meshgrid(xc, yc, indexing="ij")
            im = a.pcolormesh(X, Y, c, shading="auto", cmap="magma", vmin=0, vmax=vmax)
            th = np.radians(v["theta"]); a.arrow(60, 540, 50 * np.cos(th), 50 * np.sin(th), width=6, color="c")
            a.set_xlim(0, 600); a.set_ylim(0, 600); a.set_aspect("equal")
            a.set_title(f"θ = {v['theta']:g}°: c̄ = {v['pedestrian']['c_mean']:.0f}, c₉₅ = {v['pedestrian']['c_p95']:.0f}", fontsize=9)
        for j in range(len(fields), nr * nc): ax[j // nc, j % nc].axis("off")
        fig.colorbar(im, ax=ax, label="c, µg/m³ (z = 2 m)", shrink=0.8)
        fig.savefig(os.path.join(root, "tash_8_directions.png"), bbox_inches="tight"); plt.close(fig)
        # diagram versus wind direction
        th = [v["theta"] for _, v in main]
        fig, a = plt.subplots(subplot_kw={"projection": "polar"}, figsize=(5, 5), dpi=130)
        for key, lab in (("c_mean", "c̄"), ("c_p95", "c₉₅")):
            val = [v["pedestrian"][key] for _, v in main]
            a.plot(np.radians(th + [th[0]]), val + [val[0]], "o-", label=lab)
        a.set_theta_zero_location("E"); a.set_title("pedestrian-level c (µg/m³) versus wind direction", fontsize=9); a.legend(fontsize=8)
        fig.savefig(os.path.join(root, "tash_direction_diagram.png")); plt.close(fig)
except Exception as e:
    print("figure:", e)
