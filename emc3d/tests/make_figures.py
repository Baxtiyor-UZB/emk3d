"""Paper figures drawn from saved result files (no recomputation).
  python make_figures.py <repository root>
  F01_V1_mms_order.png  — MMS L2 error vs h (QUICK, TVD) with a 2nd-order reference line
  F05_V4_profiles.png   — empty domain: U(z), k(z) at the inlet and at 0.9L; configurations A/B/C/D (θ = 0)
Colours: categorical palette slots 1–4 in fixed order (blue, orange, teal, yellow) + marker/line style.
"""
import sys, os, re, glob
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.ticker

root = sys.argv[1] if len(sys.argv) > 1 else "."
N = os.path.join(root, "results"); OUT = os.path.join(root, "paper", "figures"); os.makedirs(OUT, exist_ok=True)
S = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]; INK = "#0b0b0b"; INK2 = "#52514e"; GRID = "#e4e3df"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
                     "lines.linewidth": 2, "lines.markersize": 6, "legend.frameon": False, "savefig.bbox": "tight", "figure.dpi": 150})

# ---------------------------------------------------------------- MMS


def mms_from_md(md):
    rows = {}
    for line in open(md):
        m = re.match(r"\|\s*(quick|tvd)\s*\|\s*(\d+)\s*\|\s*([0-9.e+-]+)\s*\|\s*([0-9.e+-]+)\s*\|\s*([0-9.e+-]+)\s*\|", line)
        if m: rows.setdefault(m.group(1), []).append((int(m.group(2)), *map(float, m.group(3, 4, 5))))
    return rows


tab = mms_from_md(os.path.join(root, "paper", "tables", "T01_V1_MMS.md"))
fig, ax = plt.subplots(figsize=(4.6, 3.6))
for j, (comp, lab) in enumerate((("u", "u"), ("w", "w"), ("p", "p"))):
    for sch, ls, mfc in (("quick", "-", None), ("tvd", "--", "white")):
        r = sorted(tab.get(sch, []))
        if not r: continue
        h = np.array([1.0 / n for n, *_ in r]); e = np.array([x[1 + j] for x in r])
        ax.loglog(h, e, ls, color=S[j], marker="osd"[j], mfc=mfc or S[j], mec=S[j], label=f"{lab}, {sch.upper()}")
h0 = np.array([1 / 64, 1 / 8]); ax.loglog(h0, 0.6 * 1.03e-4 * (h0 / h0[0]) ** 2, ":", color=INK2, lw=1.2)
ax.text(1 / 20, 0.6 * 1.03e-4 * (64 / 20) ** 2 * 0.55, "2nd order", color=INK2, fontsize=8, rotation=33)
ax.set_xlabel("h = 1/n"); ax.set_ylabel("$L_2$ error"); ax.set_title("V-1: manufactured solution (Re = 100)", fontsize=9, color=INK)
ax.set_xticks([1 / 64, 1 / 32, 1 / 16, 1 / 8]); ax.set_xticklabels(["1/64", "1/32", "1/16", "1/8"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.legend(ncol=2, fontsize=7.5, loc="upper left")
fig.savefig(os.path.join(OUT, "F01_V1_mms_order.png")); plt.close(fig)

# ---------------------------------------------------------------- V-4 profiles
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.6), sharey=True)
P = os.path.join(N, "11_V4_inflow_homogeneity")
d0 = np.genfromtxt(os.path.join(P, "profile_D_th0.csv"), delimiter=",", names=True)
zmax = 100.0; m0 = d0["z"] <= zmax
ax[0].plot(d0["U_in"][m0], d0["z"][m0], color=INK2, lw=3, alpha=0.35, label="inlet (Richards–Hoxey)")
ax[1].plot(d0["k_in"][m0], d0["z"][m0], color=INK2, lw=3, alpha=0.35)
for j, (cfg, lab) in enumerate((("A", "A: smooth ground"), ("B", "B: rough ground $z_0$"), ("C", "C: B + top shear stress"),
                                ("D", r"D: C + $\sigma_\varepsilon$ = 1.167"))):
    f = os.path.join(P, f"profile_{cfg}_th0.csv")
    if not os.path.exists(f): continue
    d = np.genfromtxt(f, delimiter=",", names=True); m = d["z"] <= zmax
    ax[0].plot(d["U_09L"][m], d["z"][m], "-" if cfg == "D" else "--", color=S[j], marker="osd^"[j], markevery=3, label=f"{lab}, 0.9L")
    ax[1].plot(d["k_09L"][m], d["z"][m], "-" if cfg == "D" else "--", color=S[j], marker="osd^"[j], markevery=3)
ax[0].set_xlabel("U, m/s"); ax[0].set_ylabel("z, m"); ax[1].set_xlabel("$k$, m$^2$/s$^2$")
ax[0].set_title("V-4: velocity (θ = 0°, 900 m fetch)", fontsize=9, color=INK); ax[1].set_title("turbulent kinetic energy", fontsize=9, color=INK)
ax[0].legend(fontsize=7.5, loc="upper left")
fig.savefig(os.path.join(OUT, "F05_V4_profiles.png")); plt.close(fig)
print("ok:", sorted(os.listdir(OUT)))
