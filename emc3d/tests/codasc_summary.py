"""Summarise CODASC results: metrics table (markdown) and wall-profile figures.
  python codasc_summary.py <results_dir> [run1 run2 ...]
Each run directory must contain summary.json and walls.npz (output of codasc3d_full.py).
"""
import sys, os, json, glob, numpy as np

root = sys.argv[1] if len(sys.argv) > 1 else "."
names = sys.argv[2:] or sorted(os.path.basename(os.path.dirname(p)) for p in glob.glob(os.path.join(root, "*", "summary.json")))
rows = ["| run | W/H | α | d | Sc_t | cells | it | FAC2 (A/B/total) | FB (A/B/total) | NMSE total | R total | mean c⁺ (obs./model) |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|"]
W = {}
for n in names:
    f = os.path.join(root, n, "summary.json")
    if not os.path.exists(f):
        continue
    r = json.load(open(f)); A, B, T = r["wall_A"], r["wall_B"], r["both_walls"]
    rows.append(f"| {n} | {r['wh']:g} | {r['alpha_c']:g}° | H/{r['res']} | {r['sct']:g} | {r['cells']:,} | {r['flow_iters']} | "
                f"{A['FAC2']:.2f}/{B['FAC2']:.2f}/**{T['FAC2']:.2f}** | {A['FB']:+.2f}/{B['FB']:+.2f}/**{T['FB']:+.2f}** | "
                f"{T['NMSE']:.2f} | {T['R']:.2f} | {T['obs_mean']:.1f}/{T['pred_mean']:.1f} |")
    w = np.load(os.path.join(root, n, "walls.npz")); W[n] = (r, w)
md = "\n".join(rows) + "\n\nCriteria (Hanna & Chang 2012, urban): FAC2 ≥ 0.3 (project specification: ≥ 0.5), |FB| ≤ 0.67, NMSE ≤ 6.\n"
open(os.path.join(root, "codasc_table.md"), "w").write(md); print(md)

try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    for alpha in sorted({r["alpha_c"] for r, _ in W.values()}):
        sel = [(n, r, w) for n, (r, w) in W.items() if r["alpha_c"] == alpha]
        fig, ax = plt.subplots(2, 2, figsize=(12, 8), dpi=130)
        for col, wall in enumerate(("A", "B")):
            y, z, obs = sel[0][2][f"{wall}_y"], sel[0][2][f"{wall}_z"], sel[0][2][f"{wall}_obs"]
            # (1) vertical profile: c+(z) averaged over y/H ∈ [-1, 1]
            zz = np.unique(z); m = np.abs(y) <= 1.0
            ax[0, col].plot([obs[m & (z == q)].mean() for q in zz], zz, "ko", label="CODASC")
            # (2) horizontal profile: c+(y) averaged over z
            yy = np.unique(y)
            ax[1, col].plot(yy, [obs[y == q].mean() for q in yy], "k.", label="CODASC")
            for n, r, w in sel:
                p = w[f"{wall}_pred"]; lab = f"H/{r['res']}, $Sc_t$ = {r['sct']:g} (FAC2 {r['wall_' + wall]['FAC2']:.2f})"   # matches the paper caption
                ax[0, col].plot([p[m & (z == q)].mean() for q in zz], zz, "-", label=lab)
                ax[1, col].plot(yy, [p[y == q].mean() for q in yy], "-", label=lab)
            ax[0, col].set_xlabel("c⁺ (mean over |y/H| ≤ 1)"); ax[0, col].set_ylabel("z/H"); ax[0, col].set_title(f"wall {wall}")
            ax[1, col].set_xlabel("y/H"); ax[1, col].set_ylabel("c⁺ (mean over z)")
            for a_ in ax[:, col]: a_.grid(alpha=0.3); a_.legend(fontsize=7)
        fig.suptitle(f"CODASC W/H=1, α={alpha:g}°"); fig.tight_layout()
        fig.savefig(os.path.join(root, f"codasc_profiles_a{int(alpha)}.png")); plt.close(fig)
except Exception as e:
    print("figure:", e)
