"""AIJ Case A: redraw fig_scatter.png from the saved points.npz + summary.json (no recomputation).
  python aij_plot.py <run directory> [<run directory> ...]
The plotting code is the same as in aij_caseA.py.
"""
import sys, os, json
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

for out in sys.argv[1:]:
    res = json.load(open(os.path.join(out, "summary.json"))); d = np.load(os.path.join(out, "points.npz"))
    ok = d["ok"]; obs = {n: d[f"obs_{n}"] for n in ("u", "w", "k")}; pred = {n: d[f"pred_{n}"] for n in ("u", "w", "k")}
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6), dpi=130)
    for i, (n, lab) in enumerate((("u", "U, m/s"), ("w", "W, m/s"), ("k", "k, m²/s²"))):
        ax[i].plot(obs[n][ok], pred[n][ok], "o", ms=3); lo, hi = np.nanmin([obs[n][ok], pred[n][ok]]), np.nanmax([obs[n][ok], pred[n][ok]])
        ax[i].plot([lo, hi], [lo, hi], "k-", lw=0.8)
        if n == "k": ax[i].plot([lo, hi], [2 * lo, 2 * hi], "k:", lw=0.6); ax[i].plot([lo, hi], [lo / 2, hi / 2], "k:", lw=0.6)
        ax[i].set_xlabel(f"measured {lab}"); ax[i].set_ylabel(f"computed {lab}"); ax[i].grid(alpha=0.3)
    ax[0].set_title(f"hit(U)={res['hit_u']:.2f}"); ax[1].set_title(f"hit(W)={res['hit_w']:.2f}"); ax[2].set_title(f"FAC2(k)={res['FAC2_k']:.2f}")
    fig.suptitle(f"AIJ Case A, {res['turb']}, h=b/{res['res']}"); fig.tight_layout(); fig.savefig(os.path.join(out, "fig_scatter.png")); plt.close(fig)
    print("ok:", out)
