"""Journal-ready versions of the eight paper figures, drawn from saved results (no recomputation).

  python emc3d/tests/make_paper_figures.py <repository root> <fields root> [<output dir>]

Figures 1, 3 and 6 need only the repository. <fields root> holds the large files that are not in the repository
(default ~/emc3d_ishlar); a figure whose files are missing is skipped:
  arxiv/emc3d_pkg_v0.8/results/final/run_cube_res16_th0_ar1/fields.npz   Figure 2
  codasc/<run>/walls.npz                                                 Figures 4, 5 (contain CODASC measurements)
  v09/results/v09/tash_dx4_th*/fields_th*.npz                            Figure 7
  v10_trafik/ts_dx4_th*/fields_th*.npz                                   Figure 8

Output (default paper/figures): Figure1.pdf ... Figure8.png. Line plots are vector PDF, field maps are 600 dpi PNG.
The full-width figures (1, 3, 4, 5, 7, 8) are saved at their printed width (7.27 in in the MDPI layout), so the font size FS in the
script is the size on the page (10.5 pt since revision 1; 9 pt before). No titles inside the figures; panels are labelled (a), (b), ...
"""
import sys, os, re, glob, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.ticker
from scipy.interpolate import RegularGridInterpolator as RGI

ROOT = sys.argv[1] if len(sys.argv) > 1 else "."
ISH = sys.argv[2] if len(sys.argv) > 2 else os.path.expanduser("~/emc3d_ishlar")
OUT = sys.argv[3] if len(sys.argv) > 3 else os.path.join(ROOT, "paper", "figures")
os.makedirs(OUT, exist_ok=True)
R = lambda *p: os.path.join(ROOT, "results", *p)

FS = 10.5                  # base font size (pt) on the printed page; labels and legends were enlarged at revision 1
S = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#8e5bd0"]; INK = "#0b0b0b"; INK2 = "#52514e"; GRID = "#e4e3df"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": FS, "axes.labelsize": FS, "axes.titlesize": FS, "legend.fontsize": FS - 1,
    "xtick.labelsize": FS - 1, "ytick.labelsize": FS - 1, "mathtext.default": "it", "mathtext.fontset": "dejavusans",
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "axes.linewidth": 0.7,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "lines.linewidth": 1.5, "lines.markersize": 4.5,
    "legend.frameon": False, "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "pdf.fonttype": 42})
W1 = 5.3                   # figure size (inches) of the text-width figures 2 and 6
W2 = 7.27                  # printed width (inches) of the full-width figures 1, 3, 4, 5, 7, 8: 525.5 pt in the MDPI class
UGM3 = r"$\mu$g m$^{-3}$"


def panel(ax, s, inside=True, **kw):
    """Panel label (a), (b), ..."""
    if inside:
        ax.text(0.03, 0.96, s, transform=ax.transAxes, va="top", ha="left", fontsize=FS, color=INK, **kw)
    else:
        ax.set_title(s, loc="left", fontsize=FS, color=INK, pad=3)


def save(fig, name, width=None):
    """width: width of the saved (tightly cropped) file in inches. The figure is rescaled until the crop has this width,
    so that the figure is printed 1:1 and the fonts keep their nominal size."""
    if width:
        pad = plt.rcParams["savefig.pad_inches"]
        for _ in range(4):
            fig.canvas.draw(); w = fig.get_tightbbox(fig.canvas.get_renderer()).width + 2 * pad
            fig.set_size_inches(*(fig.get_size_inches() * width / w))
    fig.savefig(os.path.join(OUT, name)); plt.close(fig); print("ok:", name)


# ------------------------------------------------------------------ Figure 1: manufactured solution
tab = {}
for line in open(os.path.join(ROOT, "paper", "tables", "T01_V1_MMS.md")):
    m = re.match(r"\|\s*(quick|tvd|round)\s*\|\s*(\d+)\s*\|\s*([0-9.e+-]+)\s*\|\s*([0-9.e+-]+)\s*\|\s*([0-9.e+-]+)\s*\|", line)
    if m: tab.setdefault(m.group(1), []).append((int(m.group(2)), *map(float, m.group(3, 4, 5))))
SCH = (("quick", "QUICK", "-", "o", None), ("tvd", "TVD (van Leer)", "--", "s", "white"), ("round", "ROUND-A+", "-.", "^", None))
fig, ax = plt.subplots(1, 3, figsize=(8.6, 3.2), sharey=True, gridspec_kw={"wspace": 0.08})
for j, comp in enumerate("uwp"):
    for k, (sch, lab, ls, mk, mfc) in enumerate(SCH):
        if sch not in tab: continue
        r = sorted(tab[sch]); h = np.array([1.0 / n for n, *_ in r]); e = np.array([x[1 + j] for x in r])
        ax[j].loglog(h, e, ls, color=S[k], marker=mk, mfc=mfc or S[k], mec=S[k], label=lab)
    e64 = min(x[1 + j] for x in tab["quick"] if x[0] == 64); h0 = np.array([1 / 64, 1 / 8])
    ax[j].loglog(h0, 0.55 * e64 * (h0 / h0[0]) ** 2, ":", color=INK2, lw=1.0, label="slope 2" if j == 0 else None)
    ax[j].set_xlabel("$h = 1/n$"); ax[j].set_xticks([1 / 64, 1 / 32, 1 / 16, 1 / 8]); ax[j].set_xticklabels(["1/64", "1/32", "1/16", "1/8"])
    ax[j].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    panel(ax[j], "(%s)  $%s$" % ("abc"[j], comp), inside=False)
ax[0].set_ylabel("$L_2$ error")
h, l = ax[0].get_legend_handles_labels()
fig.legend(h, l, ncol=4, loc="lower center", bbox_to_anchor=(0.5, 0.97), columnspacing=1.6, handlelength=2.6)
save(fig, "Figure1.pdf", W2)

# ------------------------------------------------------------------ Figure 2: cube, b/16
f = os.path.join(ISH, "arxiv", "emc3d_pkg_v0.8", "results", "final", "run_cube_res16_th0_ar1", "fields.npz")
if os.path.exists(f):
    d = np.load(f); b, uH = 0.1, 4.0; xc, yc, zc = d["xc"] / b, d["yc"] / b, d["zc"] / b
    u, v, w, solid = d["u"], d["v"], d["w"], d["solid"]; j0 = int(np.argmin(np.abs(yc))); kz = int(np.argmin(np.abs(zc - 0.5)))

    def stream(axx, x1, x2, f1, f2, lim1, lim2):
        xu = np.linspace(*lim1, 120); zu = np.linspace(*lim2, 60); XU, ZU = np.meshgrid(xu, zu, indexing="ij")
        pts = np.stack([XU.ravel(), ZU.ravel()], 1)
        F1 = RGI((x1, x2), f1, bounds_error=False, fill_value=0)(pts).reshape(XU.shape)
        F2 = RGI((x1, x2), f2, bounds_error=False, fill_value=0)(pts).reshape(XU.shape)
        axx.streamplot(xu, zu, F1.T, F2.T, color="w", density=1.4, linewidth=0.4, arrowsize=0.5)

    fig, ax = plt.subplots(2, 1, figsize=(W1, 4.3), sharex=True, gridspec_kw={"height_ratios": [3, 6], "hspace": 0.08})
    sp = np.sqrt(u[:, j0] ** 2 + w[:, j0] ** 2) / uH; sp[solid[:, j0]] = np.nan
    sp2 = np.sqrt(u[:, :, kz] ** 2 + v[:, :, kz] ** 2) / uH; sp2[solid[:, :, kz]] = np.nan
    vmax = float(np.nanmax([np.nanmax(sp[(xc > -3) & (xc < 8)][:, zc < 3]), np.nanmax(sp2[(xc > -3) & (xc < 8)][:, np.abs(yc) < 3])]))
    X, Z = np.meshgrid(xc, zc, indexing="ij"); Xh, Yh = np.meshgrid(xc, yc, indexing="ij")
    im = ax[0].pcolormesh(X, Z, sp, shading="auto", cmap="viridis", vmin=0, vmax=vmax, rasterized=True)
    ax[1].pcolormesh(Xh, Yh, sp2, shading="auto", cmap="viridis", vmin=0, vmax=vmax, rasterized=True)
    stream(ax[0], xc, zc, u[:, j0], w[:, j0], (-3, 8), (0, 3)); stream(ax[1], xc, yc, u[:, :, kz], v[:, :, kz], (-3, 8), (-3, 3))
    for a_, lim, lab, s in ((ax[0], (0, 3), "$z/b$", "(a)"), (ax[1], (-3, 3), "$y/b$", "(b)")):
        a_.set_xlim(-3, 8); a_.set_ylim(*lim); a_.set_aspect("equal"); a_.set_ylabel(lab); a_.grid(False)
        a_.text(0.015, 0.95 if s == "(a)" else 0.975, s, transform=a_.transAxes, va="top", color=INK, fontsize=FS, zorder=10,
                bbox=dict(facecolor="white", edgecolor="none", pad=1.5, alpha=0.9))
    ax[1].set_xlabel("$x/b$")
    fig.colorbar(im, ax=ax, label=r"$|\mathbf{u}|/u_H$", shrink=0.9, pad=0.02, aspect=30)
    save(fig, "Figure2.png")
else:
    print("skipped Figure2 (no field file):", f)

# ------------------------------------------------------------------ Figure 3: AIJ Case A, standard k-eps, b/16
run = R("09_Val1b_AIJ_caseA", "std_r16"); res = json.load(open(os.path.join(run, "summary.json"))); d = np.load(os.path.join(run, "points.npz"))
ok = d["ok"]
fig, ax = plt.subplots(1, 3, figsize=(8.6, 3.0), gridspec_kw={"wspace": 0.42})
for i, (n, sym, unit, note) in enumerate((("u", "U", "m s$^{-1}$", f"$q$ = {res['hit_u']:.2f}"), ("w", "W", "m s$^{-1}$", f"$q$ = {res['hit_w']:.2f}"),
                                          ("k", "k", "m$^2$ s$^{-2}$", f"FAC2 = {res['FAC2_k']:.2f}"))):
    o, p = d[f"obs_{n}"][ok], d[f"pred_{n}"][ok]; lo, hi = np.nanmin([o, p]), np.nanmax([o, p])
    ax[i].plot(o, p, "o", ms=2.6, color=S[0], mew=0, alpha=0.8); ax[i].plot([lo, hi], [lo, hi], "-", color=INK, lw=0.7)
    if n == "k":
        ax[i].plot([lo, hi], [2 * lo, 2 * hi], ":", color=INK, lw=0.7); ax[i].plot([lo, hi], [lo / 2, hi / 2], ":", color=INK, lw=0.7)
    ax[i].set_xlabel(f"measured ${sym}$ ({unit})"); ax[i].set_ylabel(f"computed ${sym}$ ({unit})")
    panel(ax[i], "(%s)  %s" % ("abc"[i], note))
save(fig, "Figure3.pdf", W2)

# ------------------------------------------------------------------ Figures 4, 5: CODASC wall profiles
CODASC = {"Figure4.pdf": ["Y_a90_r8", "Y_a90_r12", "a90_r16_srcext092", "Y_a90_r16_s05", "Y_a90_r16_s03"],
          "Figure5.pdf": ["Y_a45_r16", "Y_a45_r16_s03"]}
for name, runs in CODASC.items():
    sel = []
    for n in runs:
        wf = os.path.join(ISH, "codasc", n, "walls.npz")
        if os.path.exists(wf): sel.append((json.load(open(R("10_Val3_CODASC", n, "summary.json"))), np.load(wf)))
    if len(sel) != len(runs):
        print("skipped", name, "(walls.npz missing)"); continue
    fig, ax = plt.subplots(2, 2, figsize=(8.6, 6.1), gridspec_kw={"wspace": 0.22, "hspace": 0.38})
    for col, wall in enumerate("AB"):
        y, z, obs = sel[0][1][f"{wall}_y"], sel[0][1][f"{wall}_z"], sel[0][1][f"{wall}_obs"]
        zz = np.unique(z); yy = np.unique(y); m = np.abs(y) <= 1.0
        ax[0, col].plot([obs[m & (z == q)].mean() for q in zz], zz, "o", color=INK, ms=4, label="measured (CODASC)", zorder=5)
        ax[1, col].plot(yy, [obs[y == q].mean() for q in yy], "o", color=INK, ms=2.2, zorder=5)
        for j, (r, w_) in enumerate(sel):
            p = w_[f"{wall}_pred"]; ls = "-" if r["sct"] == 0.7 else ("--" if r["sct"] == 0.5 else "-.")
            lab = f"$H$/{r['res']}, $\\mathrm{{Sc}}_t$ = {r['sct']:g}"
            ax[0, col].plot([p[m & (z == q)].mean() for q in zz], zz, ls, color=S[j], label=lab)
            ax[1, col].plot(yy, [p[y == q].mean() for q in yy], ls, color=S[j])
        ax[0, col].set_xlabel("$c^+$ (mean over $|y/H| \\leq 1$)"); ax[0, col].set_ylabel("$z/H$")
        ax[1, col].set_xlabel("$y/H$"); ax[1, col].set_ylabel("$c^+$ (mean over $z$)")
        panel(ax[0, col], "(%s)  wall %s" % ("ab"[col], wall), inside=False); panel(ax[1, col], "(%s)  wall %s" % ("cd"[col], wall), inside=False)
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.915), columnspacing=1.6)
    save(fig, name, W2)

# ------------------------------------------------------------------ Figure 6: horizontal homogeneity
fig, ax = plt.subplots(1, 2, figsize=(W1, 2.9), sharey=True, gridspec_kw={"wspace": 0.08})
P = R("11_V4_inflow_homogeneity"); d0 = np.genfromtxt(os.path.join(P, "profile_D_th0.csv"), delimiter=",", names=True)
zmax = 100.0; m0 = d0["z"] <= zmax
ax[0].plot(d0["U_in"][m0], d0["z"][m0], color=INK2, lw=3.5, alpha=0.35, label="inlet"); ax[1].plot(d0["k_in"][m0], d0["z"][m0], color=INK2, lw=3.5, alpha=0.35)
for j, cfg in enumerate("ABCD"):
    d = np.genfromtxt(os.path.join(P, f"profile_{cfg}_th0.csv"), delimiter=",", names=True); m = d["z"] <= zmax
    ls = "-" if cfg == "D" else "--"
    ax[0].plot(d["U_09L"][m], d["z"][m], ls, color=S[j], marker="osd^"[j], markevery=3, label=f"{cfg}, $0.9L$")
    ax[1].plot(d["k_09L"][m], d["z"][m], ls, color=S[j], marker="osd^"[j], markevery=3)
ax[0].set_xlabel("$U$ (m s$^{-1}$)"); ax[0].set_ylabel("$z$ (m)"); ax[1].set_xlabel("$k$ (m$^2$ s$^{-2}$)")
h, l = ax[0].get_legend_handles_labels(); ax[1].legend(h, l, loc="upper left", bbox_to_anchor=(0.02, 0.88)); panel(ax[0], "(a)"); panel(ax[1], "(b)")
save(fig, "Figure6.pdf")

# ------------------------------------------------------------------ Figures 7, 8: Tashkent maps, z = 2 m


def city_maps(name, fields, cbar_label):
    """fields: list of (theta, xc, yc, c[x, y] with NaN in buildings), sorted by theta."""
    vmax = np.nanpercentile(np.concatenate([c[np.isfinite(c)] for *_, c in fields]), 99.5)
    fig, ax = plt.subplots(2, 4, figsize=(8.9, 4.6), sharex=True, sharey=True, gridspec_kw={"wspace": 0.07, "hspace": 0.16})
    for i, (th, xc, yc, c) in enumerate(fields):
        a_ = ax[i // 4, i % 4]; X, Y = np.meshgrid(xc, yc, indexing="ij")
        im = a_.pcolormesh(X, Y, c, shading="auto", cmap="magma", vmin=0, vmax=vmax, rasterized=True)
        t = np.radians(th); a_.arrow(70 - 25 * np.cos(t), 530 - 25 * np.sin(t), 50 * np.cos(t), 50 * np.sin(t), width=7, color="c", length_includes_head=True)
        a_.set_xlim(0, 600); a_.set_ylim(0, 600); a_.set_aspect("equal"); a_.grid(False)
        a_.set_xticks([0, 200, 400]); a_.set_yticks([0, 200, 400, 600])
        panel(a_, "(%s)  $\\theta$ = %g°" % ("abcdefgh"[i], th), inside=False)
        if i // 4 == 1: a_.set_xlabel("$x$ (m)")
        if i % 4 == 0: a_.set_ylabel("$y$ (m)")
    fig.colorbar(im, ax=ax, label=cbar_label, shrink=0.85, pad=0.015, aspect=30, extend="max")
    save(fig, name, W2)


fl7 = []
for f in glob.glob(os.path.join(ISH, "v09", "results", "v09", "tash_dx4_th*", "fields_th*.npz")):
    n = os.path.basename(os.path.dirname(f))
    if not n[len("tash_dx4_th"):].isdigit(): continue
    d = np.load(f); k = int(np.argmin(np.abs(d["zc"] - 2.0))); c = d["c"][:, :, k].copy(); c[d["solid"][:, :, k]] = np.nan
    fl7.append((float(n[len("tash_dx4_th"):]), d["xc"], d["yc"], c))
if len(fl7) == 8: city_maps("Figure7.png", sorted(fl7, key=lambda t: t[0]), f"$c$ ({UGM3})")
else: print("skipped Figure7:", len(fl7), "field files")

fl8 = []
for f in glob.glob(os.path.join(ISH, "v10_trafik", "ts_dx4_th*", "fields_th*.npz")):
    d = np.load(f); zc = d["zc"]; fl = ~d["solid"]; th = float(os.path.basename(os.path.dirname(f))[len("ts_dx4_th"):])
    kp = int(np.clip(np.searchsorted(zc, 2.0), 1, zc.size - 1)); wz = (2.0 - zc[kp - 1]) / (zc[kp] - zc[kp - 1])
    c = (1 - wz) * d["c_markaziy"][:, :, kp - 1] + wz * d["c_markaziy"][:, :, kp]; c[~(fl[:, :, kp - 1] & fl[:, :, kp])] = np.nan
    fl8.append((th, d["xc"], d["yc"], c))
if len(fl8) == 8: city_maps("Figure8.png", sorted(fl8, key=lambda t: t[0]), f"NO$_x$ ({UGM3})")
else: print("skipped Figure8:", len(fl8), "field files")
