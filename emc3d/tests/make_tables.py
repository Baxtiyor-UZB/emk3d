"""Assemble the paper tables from saved result files (no recomputation).
  python make_tables.py <repository root>
Each table is written to paper/tables/Txx_*.md and ends with a list of its source files.
Numbers taken from the authors' development log (path-independence tests and CPU timings of v0.4–v0.7) are cited by
log line number (e.g. "dev. log L79"); English excerpts of the cited entries are in docs/development_log.md.
"""
import sys, os, re, json, glob, math
import numpy as np

root = sys.argv[1] if len(sys.argv) > 1 else "."
N = os.path.join(root, "results"); OUT = os.path.join(root, "paper", "tables"); os.makedirs(OUT, exist_ok=True)
J = lambda *p: json.load(open(os.path.join(N, *p)))
VV = open(os.path.join(N, "v08_vv_summary.md"), encoding="utf-8").read()


def section(title_prefix):
    m = re.search(r"^## " + re.escape(title_prefix) + r".*?(?=^## |\Z)", VV, re.S | re.M)
    return m.group(0).strip() if m else ""


def write(name, text):
    open(os.path.join(OUT, name), "w", encoding="utf-8").write(text.strip() + "\n"); print("written:", name)


# ------------------------------------------------------------ T01 MMS
mms = {}
for f in sorted(glob.glob(os.path.join(N, "01_V1_mms", "mms_*.log"))):
    for line in open(f):
        m = re.match(r"MMS n=(\d+) scheme=(\w+) Re=[0-9.]+: L2 err u=(\S+) v=\S+ w=(\S+) p=(\S+)\s+it=(\d+)", line)
        if m: mms[(m.group(2), int(m.group(1)))] = (float(m.group(3)), float(m.group(4)), float(m.group(5)), int(m.group(6)))
ORDER = ("quick", "tvd", "round")
rows = ["| scheme | n | L2 u | L2 w | L2 p | it |", "|---|---|---|---|---|---|"]
rows += [f"| {sc} | {n} | {e[0]:.3e} | {e[1]:.3e} | {e[2]:.3e} | {e[3]} |" for (sc, n), e in sorted(mms.items(), key=lambda t: (ORDER.index(t[0][0]), t[0][1]))]
orders = []
for sc in ORDER:
    ns = sorted(n for s_, n in mms if s_ == sc)
    for n1, n2 in zip(ns, ns[1:]):
        e1, e2 = mms[(sc, n1)], mms[(sc, n2)]
        orders.append(f"- {sc} {n1}→{n2}: " + ", ".join(f"p({c})={math.log(e1[i] / e2[i]) / math.log(n2 / n1):.2f}" for i, c in enumerate("uwp")))
write("T01_V1_MMS.md", "# T01 — V-1 MMS (3D laminar, Re = 100, tol 1e-9)\n\n" + "\n".join(rows) + "\n\nObserved order p:\n\n" + "\n".join(orders)
      + "\n\nround = ROUND-A+ (Deng 2023, J. Comput. Phys. 481, 112052), added at revision 1.\n\n"
      "Source: `results/01_V1_mms/mms_*.log`. QUICK n = 8–64 and TVD n = 32, 64: GPU, FP64, v0.8 (also in `results/v08_vv_summary.md`); "
      "TVD n = 8, 16 and ROUND-A+ n = 8–32: CPU, FP64; ROUND-A+ n = 64: GPU, FP64 (current code, revision 1). "
      "Reruns with the current code of TVD n = 32 (CPU) and n = 64 (GPU) reproduced the v0.8 errors to all printed digits (and, on the GPU, the iteration count).")

# ------------------------------------------------------------ T02 cavity + channel
# placeholder replaced by the V-2 grid-study block at the end of this script (when results/02_V2_cavity/runs/ exists)
V2_TODO = "`[TODO V-2: comparison with the Albensoeder & Kuhlmann 2005 / Ku et al. 1987 tables]`"
write("T02_V2_V3_cavity_channel.md", "# T02 — V-2 lid-driven cubic cavity and V-3 channel (tol 1e-9)\n\n" + section("V-2").split("\n", 1)[1]
      + "\n\n" + V2_TODO + "\n\n"
      + section("V-3").split("\n", 1)[1]
      + "\n\nThe deviation does not depend on the grid; first-cell u⁺ is within ≈1 % of the log law → model error (standard k–ε + wall functions).\n"
      "Source: `results/02_V2_cavity/`, `results/03_V3_channel/`.")

# ------------------------------------------------------------ T03 cube: V-5, V-6 GCI, V-7, Val-1a KL
std = {r["res"]: r for r in (J(os.path.relpath(f, N)) for f in glob.glob(os.path.join(N, "05_V6_cube_GCI", "run_cube_res*_th0_ar1", "summary.json")))}
kl = {r["res"]: r for r in (J(os.path.relpath(f, N)) for f in glob.glob(os.path.join(N, "08_Val1a_cube_KL", "kl_cube_r*_th0", "summary.json")))}


def gci(f1, f2, f3, r21, r32, Fs=1.25):
    """Celik et al. (2008); index 1 = finest grid."""
    e21, e32 = f2 - f1, f3 - f2; s = np.sign(e32 / e21); p = 2.0
    for _ in range(200):
        q = math.log((r21 ** p - s) / (r32 ** p - s)); p = abs(math.log(abs(e32 / e21)) + q) / math.log(r21)
    fext = (r21 ** p * f1 - f2) / (r21 ** p - 1); ea = abs((f1 - f2) / f1)
    return p, fext, Fs * ea / (r21 ** p - 1)


# The cube sequence is not in the asymptotic range (the change between grids does not decrease), so the
# three-grid procedure is not applicable; conservative estimate from the two finest grids, p = 2, Fs = 3 (Roache 1994).
d32, d21 = std[12]["XR_over_b"] - std[8]["XR_over_b"], std[16]["XR_over_b"] - std[12]["XR_over_b"]
g = 3.0 * abs(d21) / std[16]["XR_over_b"] / ((16 / 12) ** 2 - 1)
rows = ["| grid | cells | X_R/b standard k–ε | it | GPU time, s | X_R/b Kato–Launder | it | GPU time, s |", "|---|---|---|---|---|---|---|---|"]
for r in sorted(set(std) | set(kl)):
    a, b = std.get(r, {}), kl.get(r, {})
    rows.append(f"| b/{r} | {a.get('cells', b.get('cells', 0)):,} | {a.get('XR_over_b', float('nan')):.4f} | {a.get('iters', '')} | {a.get('time_s', float('nan')):.0f} | "
                f"{b.get('XR_over_b', float('nan')):.3f} | {b.get('iters', '')} | {b.get('time_s', float('nan')):.0f} |")
two_grid = (f"conservative estimate from b/12 and b/16 (p = 2, F_s = 3, r = 4/3; Roache 1994): GCI = {100 * g:.1f} % "
            f"→ X_R/b = {std[16]['XR_over_b']:.2f} ± {g * std[16]['XR_over_b']:.2f}")
if 24 not in std:   # submitted version: four grids
    gci_text = [f"\nGrid convergence: the change between successive grids does not decrease (b/8→b/12: {d32:+.3f}; b/12→b/16: {d21:+.3f}), "
                f"so the sequence is not in the asymptotic range and the three-grid procedure of Celik et al. (2008) is not applicable. "
                + two_grid[0].upper() + two_grid[1:].replace("→ X_R", "→ **X_R") + f"** (standard k–ε, +{100 * (std[16]['XR_over_b'] / 1.61 - 1):.0f} % above the measurement).",
                "Kato–Launder: X_R/b grows with grid refinement (longer wake) — not monotonic, so no GCI is computed.\n"]
else:               # revision: fifth grid b/24; three finest grids b/12, b/16, b/24 (r21 = 1.5, r32 = 4/3)
    f1, f2, f3 = (std[r]["XR_over_b"] for r in (24, 16, 12))
    p3, fx3, g3 = gci(f1, f2, f3, 1.5, 4 / 3)
    gci_text = [f"\nGrid convergence (revision: fifth grid b/24): changes b/8→b/12 {d32:+.4f}, b/12→b/16 {d21:+.4f}, b/16→b/24 {f1 - f2:+.4f}. "
                f"On the three finest grids the convergence is monotone (e32/e21 = {(f3 - f2) / (f2 - f1):.3f}) with observed order p = {p3:.2f} "
                f"(formal order 2). Celik et al. (2008): GCI_fine = {100 * g3:.1f} % → **X_R/b = {f1:.2f} ± {g3 * f1:.2f}** (standard k–ε); "
                f"Richardson-extrapolated value {fx3:.3f} ({100 * (fx3 / 1.61 - 1):+.0f} % relative to the measurement 1.61). "
                f"The submitted version gave a " + two_grid + "; that interval "
                + ("contains the new one." if std[16]["XR_over_b"] * (1 - g) <= f1 * (1 - g3) and f1 * (1 + g3) <= std[16]["XR_over_b"] * (1 + g)
                   else "does not contain the new one.")]
    if 24 in kl:
        k1, k2, k3 = (kl[r]["XR_over_b"] for r in (24, 16, 12))
        kls = ", ".join(f"b/{r} {kl[r]['XR_over_b']:.4f}" for r in sorted(kl))
        if (k3 - k2) * (k2 - k1) > 0:
            pk, fxk, gk = gci(k1, k2, k3, 1.5, 4 / 3)
            if pk > 2.0:   # observed order above the formal order: GCI with p limited to 2 (Celik et al. 2008)
                gk = 1.25 * abs((k1 - k2) / k1) / (1.5 ** 2 - 1); fxk = (1.5 ** 2 * k1 - k2) / (1.5 ** 2 - 1)
                ptxt = f"observed order p = {pk:.1f} exceeds the formal order, so p = 2 is used"
            else:
                ptxt = f"p = {pk:.2f}"
            gci_text.append(f"Kato–Launder: {kls}; the change between grids decreases ({k2 - k3:+.4f}, {k1 - k2:+.4f}) and the convergence "
                            f"is monotone on the three finest grids; {ptxt}: GCI_fine = {100 * gk:.2f} % → **X_R/b = {k1:.3f} ± {gk * k1:.3f}** "
                            f"({100 * (k1 / 1.61 - 1):+.0f} % relative to the measurement).\n")
        else:
            gci_text.append(f"Kato–Launder: {kls}; "
                            f"not monotone on the three finest grids, so no GCI is computed; the spread b/12–b/24 is "
                            f"{max(k1, k2, k3) - min(k1, k2, k3):.3f}.\n")
    else:
        gci_text.append("Kato–Launder: X_R/b grows with grid refinement (longer wake) — not monotonic, so no GCI is computed.\n")
sc = J("04_V5_scalar", "run_scalar_res8_th0", "summary.json")
txt = ["# T03 — Surface-mounted cube: V-6 grid convergence, Val-1a, V-5 scalar, V-7 invariance\n",
       "θ = 0, tol 1e-6, Martinuzzi & Tropea (1993): X_R/b = 1.61.\n", *rows,
       *gci_text,
       "## V-5 scalar conservation (cube b/8, ground source)\n",
       "- " + ", ".join(f"{k} = {v}" for k, v in sc.items() if not isinstance(v, (dict, list)))[:600] + "\n",
       section("V-7"), "\nSource: `results/05_V6_cube_GCI/`, `results/08_Val1a_cube_KL/`, `results/04_V5_scalar/`, `results/06_V7_rotation/`."]
write("T03_cube_V5_V6_V7_Val1a.md", "\n".join(txt))

# ------------------------------------------------------------ T04 path independence (development log + re-check)
t8 = J("07_path_independence", "std_cube_r8_tol8", "summary.json")
write("T04_path_independence.md", f"""# T04 — Independence of the converged solution from the iteration path (Sec. 3.6)

| test | case | result | source |
|---|---|---|---|
| ε in wall cells overwritten **after** the solve (old `eps_mode="post"`) | cube b/8, tol 1e-8, GPU; lin_tol 0.2 / 0.05 / 0.01 / 0.001 | X_R/b = 2.179 / 2.123 / 2.101 / 2.080 (CPU ILU 2.083) — **depends on the linear solver** | dev. log L79 (v0.7) |
| ε imposed **inside** the linear system (Dirichlet row, `eps_mode="fix"`) | same | X_R/b = 2.2478735 for every lin_tol, CPU and GPU | dev. log L79–L80 |
| Rhie–Chow **without the Majumdar correction** | cube b/8; α_u = 0.5 / 0.7 / 0.85 | X_R/b = 2.2419 / 2.2479 / 2.2506 | dev. log L82 |
| with the Majumdar (1988) correction | same | X_R/b = 2.2526266 for every α_u (8 digits) | dev. log L82 |
| v0.8 fully on GPU vs v0.7 | cube b/8, tol 1e-8 | 2.25262654 vs 2.2526265 | dev. log L84 |
| v0.9 (merged core) re-check | cube b/8, tol 1e-8, {t8['iters']} it, {t8['time_s']:.0f} s | X_R/b = {t8['XR_over_b']:.8f} | `results/07_path_independence/std_cube_r8_tol8/` |
| city, α_u 0.5 vs 0.3 | Tashkent dx = 4 m, θ = 45°, tol 1e-8 (v0.8, smooth ground) | u 0.019 %, v 0.011 %, w 0.005 %, p 0.002 %, c 0.006 % (max pointwise); k 0.47 % — two steady solutions in a 41-cell pocket enclosed by buildings | dev. log L90; `results/07_path_independence/tol8_dx4_th45_au0*/` |

Recommendation (paper): check every new solver path with ≥ 2 independent iteration maps and tolerances down to 1e-8.
The v0.7 result folders are not in the repository; those numbers come from the authors' development log, cited by line number
(English excerpts of the cited entries: `docs/development_log.md`).""")

# ------------------------------------------------------------ T05 AIJ
aij = open(os.path.join(N, "09_Val1b_AIJ_caseA", "aij_table.md"), encoding="utf-8").read()
write("T05_Val1b_AIJ_caseA.md", "# T05 — AIJ Case A (1:1:2 building, 186 points)\n\nMeasured inflow U(z), k(z); ε = C_μ^{1/2} k dU/dz; "
      "data: Zenodo doi:10.5281/zenodo.15050147 (CC BY 4.0).\n\n" + aij
      + "\nSource: `results/09_Val1b_AIJ_caseA/` (per run: summary.json, fig_scatter.png, log); script `emc3d/tests/aij_caseA.py`.")

# ------------------------------------------------------------ T06 CODASC
cod = open(os.path.join(N, "10_Val3_CODASC", "codasc_table_final.md"), encoding="utf-8").read()


def crow(lab, f, note):
    r = J(os.path.relpath(f, N)); T = r.get("both_walls") or {}
    pm = T.get("pred_mean", T.get("mean_mod", float("nan"))); om = T.get("obs_mean", T.get("mean_obs", float("nan")))
    return (f"| {lab} | H/{r['res']} | {r.get('cells', 0):,} | {T.get('FAC2', float('nan')):.2f} | {T.get('FB', float('nan')):+.2f} | "
            f"{T.get('NMSE', float('nan')):.2f} | {om:.1f} / {pm:.1f} | {note} |")


C = os.path.join(N, "10_Val3_CODASC")
srows = ["| run | grid | cells | FAC2 | FB | NMSE | mean c⁺ obs. / model | set-up |", "|---|---|---|---|---|---|---|---|"]
for lab, rel, note in (("a90_r8", "a90_r8", "sources along the full canyon length"), ("a90_r12", "a90_r12", "—"), ("a90_r16", "a90_r16", "—"),
                       ("a90_r24_full", "a90_r24_full", "— (4.2 M cells)"),
                       ("a90_r16_srcext092", "a90_r16_srcext092", "**final**: sources 1.42 m long (0.92H from the canyon ends)"),
                       ("early res16", "sensitivity_early/run_codasc_res16_ske_sct0.7", "sources ±0.125H/±0.375H, inflow I = 10 %"),
                       ("early res16 I20", "sensitivity_early/run_codasc_res16_ske_I20", "same, I = 20 %")):
    f = os.path.join(C, rel, "summary.json")
    if os.path.exists(f): srows.append(crow(lab, f, note))
write("T06_Val3_CODASC.md", "# T06 — CODASC street canyon (W/H = 1), final set\n\n"
      "Sources as in the drawing (0.23H from wall A, 0.35H from wall B → ±0.155H, ±0.27H from the centre), length 1.42 m; "
      "inflow: power law α_p = 0.30 + measured k(z); full domain; 700 points per wall; c⁺ = c u_H H / Q_l. "
      "α: 90° — perpendicular, 0° — parallel.\n\n" + cod
      + "\n## Sensitivity: set-up and grid (α = 90°, Sc_t = 0.7)\n\n" + "\n".join(srows)
      + "\n\nThe α = 0° runs were stopped at 3000 iterations (the continuity residual levels off at ≈ 4·10⁻⁵; α_u = 0.3, α_p = 0.2).\n"
      "Licence: the raw CODASC data (KIT) are not in the repository — see `data/codasc/README.md` and `download.sh`.\n"
      "Source: `results/10_Val3_CODASC/` (Y_* — final set), figures `codasc_profiles_a{0,45,90}.png`.")

# ------------------------------------------------------------ T07 V-4
rows = ["| configuration | θ | it | max\\|ΔU\\| (z < 60 m) | max\\|Δk\\| | ΔU (z = 2 m) | Δk (z = 2 m) |", "|---|---|---|---|---|---|---|"]
names = {"A": "A: smooth ground, symmetry top, σ_ε = 1.3", "B": "B: rough ground (z₀)", "C": "C: B + top shear stress ρu*²",
         "D": "D: C + σ_ε = 1.167"}
for th in (0, 45):
    d = J("11_V4_inflow_homogeneity", f"summary_th{th}.json")
    for k, v in d["results"].items():
        x = v["x0.9"]
        rows.append(f"| {names.get(k, k)} | {th}° | {v['iters']} | {x['u_low']:.1f} % | {x['k_low']:.1f} % | {x['u_2m']:+.1f} % | {x['k_2m']:+.1f} % |")
a0 = J("11_V4_inflow_homogeneity", "summary_th0.json")["args"]
write("T07_V4_inflow_homogeneity.md", "# T07 — V-4 horizontal homogeneity of the inflow (empty domain)\n\n"
      f"L = {a0['L']:g} m, z₀ = {a0['z0']} m, U(z_ref = {a0['zref']:g} m) = {a0['uH']} m/s, tol {a0['tol']:g}; differences at 0.9L relative to the inlet.\n\n"
      + "\n".join(rows) + "\n\nConfiguration D is used in the paper. Profile files: `results/11_V4_inflow_homogeneity/profile_*.csv`; "
      "figure: `paper/figures/Figure6.pdf`.")

# ------------------------------------------------------------ T08 Tashkent
pz = open(os.path.join(N, "12_tashkent", "pedestrian_z2.md"), encoding="utf-8").read()
gc = J("12_tashkent", "gci_city_dx2_dx4.json")["metrics"]
grow = ["| metric | z = 4 m: dx4 / dx2 | difference | z = 12 m: dx4 / dx2 | difference |", "|---|---|---|---|---|"]
for m in ("U_mean", "c_mean", "plume_area"):
    a, b = gc[f"{m}_z4"], gc[f"{m}_z12"]
    grow.append(f"| {m} | {a['values'][0]:.4g} / {a['values'][1]:.4g} | {a['rel_diff_pct']:.1f} % | {b['values'][0]:.4g} / {b['values'][1]:.4g} | {b['rel_diff_pct']:.1f} % |")
write("T08_Tashkent.md", "# T08 — Tashkent 600 × 600 m, 8 wind directions (dx = 4 m, configuration D) + controls\n\n"
      "dx = 4 m: 180 × 180 × 34 = 1.1 M cells; dx = 2 m: 340 × 340 × 54 = 6.2 M. Roads: M. Ulugbek, Temur Malik (ground-level line sources), "
      "q = 417 µg/(m s) per lane (**provisional**: 3000 veh/h × 0.5 g/km), 2032 source cells, 120 m queue ×3 at the intersection.\n\n"
      + pz.replace("# ", "## ", 1)
      + "\n## Grid check at z = 4 and 12 m (`gci_city.py`, θ = 45°)\n\n" + "\n".join(grow)
      + "\n\n`[TODO: comparison with actual traffic counts and the Uzhydromet NO₂ station]`\n"
      "Source: `results/12_tashkent/` (pedestrian_z2.json — the same definition for all runs; the `pedestrian` entry of the older summary.json "
      "was taken at z = 1 m for dx = 2 — do not use it).")

# ------------------------------------------------------------ T09 performance
# (a) controlled benchmark: same v0.10 code, same case, GPU otherwise idle; city — iterations 50–100 (set-up time excluded)
B = os.path.join(N, "13_performance"); bt = {}
if os.path.exists(os.path.join(B, "bench.tsv")):
    for line in open(os.path.join(B, "bench.tsv"), encoding="utf-8"):
        n, _, rest = line.partition("\t"); t = [float(x) for x in re.findall(r"\|u\|max\s+[0-9.]+\s+([0-9.]+)s", rest)]
        if len(t) == 2: bt[n] = (t[1] - t[0]) / 50.0
for be in ("gpu", "cpu"):
    f = os.path.join(B, f"{be}_cube_r12", "summary.json")
    if os.path.exists(f): bt[f"{be}_cube"] = json.load(open(f))
fmt = lambda x, u="s/it": f"{x:.2f} {u}" if isinstance(x, float) else "—"
rows = ["| run | cells | GPU | CPU | speed-up |", "|---|---|---|---|---|"]
gc_, cc_ = bt.get("gpu_cube"), bt.get("cpu_cube")
if gc_:
    rows.append(f"| cube b/12, θ = 0, tol 1e-6 (full run) | {gc_['cells']:,} | {gc_['time_s']:.0f} s ({gc_['iters']} it) | "
                + (f"{cc_['time_s']:.0f} s ({cc_['iters']} it) | {cc_['time_s'] / gc_['time_s']:.1f}× |" if cc_ else "— | — |"))
    if cc_: rows_note = (f"Cube: X_R/b GPU {gc_['XR_over_b']:.5f}, CPU {cc_['XR_over_b']:.5f} — equal to within the iteration error at tol 1e-6 "
                         f"(different linear solvers: GPU Jacobi-BiCGSTAB/AMG-CG, CPU ILU-BiCGSTAB/AMG-CG); at tol 1e-8 they agree to 7–8 digits (T04). "
                         f"Per iteration: GPU {gc_['time_s'] / gc_['iters']:.3f} s, CPU {cc_['time_s'] / cc_['iters']:.2f} s ({cc_['time_s'] / cc_['iters'] / (gc_['time_s'] / gc_['iters']):.0f}×).")
for k, lab, nc in (("dx4", "Tashkent dx = 4 m, θ = 45°", "1 101 600"), ("dx2", "Tashkent dx = 2 m, θ = 45°", "6 242 400")):
    g_, c_ = bt.get(f"gpu_{k}"), bt.get(f"cpu_{k}")
    if g_: rows.append(f"| {lab} (it 50–100) | {nc} | {fmt(g_)} | {fmt(c_)} | " + (f"{c_ / g_:.0f}× |" if c_ else "— |"))
dx4 = list(J("12_tashkent", "tash_dx4_th45", "summary.json").values())[0]; dx2 = list(J("12_tashkent", "tash_dx2_th45", "summary.json").values())[0]
cav = re.search(r"time\s+([0-9.]+)", open(os.path.join(N, "02_V2_cavity", "cavity_64_Re1000.log")).read().split("u_min")[-1])
cav_t = float(cav.group(1)) if cav else float("nan")
write("T09_performance.md", "# T09 — Computational performance (RTX 3090 24 GB, FP64, CuPy 14.2; CPU: i9-12900K, 8 threads)\n\n"
      "## (a) Controlled benchmark — same v0.10 code (`EMC3D_BACKEND=cpu|gpu`), GPU running nothing else\n\n" + "\n".join(rows)
      + ("\n\n" + rows_note if cc_ else "") + "\n\nCity: mean time per iteration between iterations 50 and 100 (set-up time excluded). Scripts: `results/13_performance/run_bench*.sh`.\n\n"
      "## (b) Production runs (GPU, often 2–4 runs at the same time — hence the longer times)\n\n"
      "| run | cells | GPU time |\n|---|---|---|\n"
      f"| cubic cavity 64³, Re = 1000 | 262 144 | {cav_t:.0f} s (CPU v0.4: 2521 s, dev. log L68 in `docs/development_log.md`) |\n"
      f"| Tashkent dx = 4 m, θ = 45° | 1 101 600 | {dx4['flow_time_s']:.0f} s, {dx4['iters']} it ({dx4['flow_time_s'] / dx4['iters']:.2f} s/it) |\n"
      f"| Tashkent dx = 2 m, θ = 45° | 6 242 400 | {dx2['flow_time_s'] / 3600:.1f} h, {dx2['iters']} it ({dx2['flow_time_s'] / dx2['iters']:.2f} s/it) |\n\n"
      "GPU and CPU results agree to 7–14 digits (cavity u_min 13–14, cube X_R 7–8 digits; T04). Peak GPU memory at dx = 2 m ≈ 8–14 GB\n"
      "(AMG Galerkin product; when memory runs out: retry / reuse of older coarse levels — preconditioner only, no effect on accuracy).")

# ------------------------------------------------------------ T02 (continued): V-2 grid study and literature (v0.10)
KD = os.path.join(N, "02_V2_cavity", "runs")
REF = {100: (-0.2154, "Peng et al. 2023; Wong & Baker 2002"), 400: (-0.2365, "Peng et al. 2023 (−0.2349 Wong & Baker 2002)"),
       1000: (-0.2804, "Albensoeder & Kuhlmann 2005 (spectral)")}
if os.path.isdir(KD):
    kv = {}
    for f in glob.glob(os.path.join(KD, "cavity_n*_Re*.json")):
        r = json.load(open(f)); kv.setdefault(int(r["Re"]), {})[int(r["n"])] = r
    rows = ["| Re | n³ | it | GPU time, s | u_min | z(u_min) | w_min | w_max | u_min vs literature |", "|---|---|---|---|---|---|---|---|---|"]
    gl = []
    for Re in sorted(kv):
        ref = REF.get(Re, (float("nan"), ""))[0]
        for n_ in sorted(kv[Re]):
            r = kv[Re][n_]
            rows.append(f"| {Re} | {n_} | {r['iters']} | {r['time_s']:.0f} | {r['u_min']:.4f} | {r['z_umin']:.3f} | {r['w_min']:.4f} | {r['w_max']:.4f} | "
                        f"{100 * (r['u_min'] / ref - 1):+.1f} % |")
        ns = sorted(kv[Re])
        if len(ns) >= 3:
            n1, n2, n3 = ns[-1], ns[-2], ns[-3]
            try:
                p_, fe, g_ = gci(kv[Re][n1]["u_min"], kv[Re][n2]["u_min"], kv[Re][n3]["u_min"], n1 / n2, n2 / n3)
                gl.append(f"| {Re} | {n3}–{n2}–{n1} | {p_:.2f} | {fe:.4f} | {100 * g_:.2f} % | {ref:.4f} ({REF[Re][1]}) | {100 * (fe / ref - 1):+.1f} % |")
            except Exception as e:
                gl.append(f"| {Re} | {n3}–{n2}–{n1} | — ({e}) | | | {ref:.4f} | |")
    txt = open(os.path.join(OUT, "T02_V2_V3_cavity_channel.md"), encoding="utf-8").read().split("\n## V-2 grid study")[0].rstrip()
    txt = txt.replace(V2_TODO, "Literature comparison and grid study: see below (v0.10).")
    txt += ("\n\n## V-2 grid study (v0.10; QUICK, uniform grid, tol 1e-9; extrema from a 3-point parabola)\n\n" + "\n".join(rows)
            + "\n\n| Re | grids | p | Richardson u_min | GCI_fine | literature | extrapolation vs literature |\n|---|---|---|---|---|---|---|\n" + "\n".join(gl)
            + "\n\nLiterature values and their sources: `results/02_V2_cavity/REFERENCE_VALUES.md`.")
    write("T02_V2_V3_cavity_channel.md", txt)

# ------------------------------------------------------------ T10 traffic scenarios (v0.10)
SS = os.path.join(N, "14_traffic_scenarios", "scenarios.md")
if os.path.exists(SS):
    write("T10_traffic_scenarios.md", "# T10 — Peak-hour traffic scenarios (NOx, z = 2 m)\n\n"
          "Emissions and sources: `results/14_traffic_scenarios/EMISSIONS.md`; NO₂ data: `NO2_SOURCES.md`.\n\n"
          + open(SS, encoding="utf-8").read().split("\n", 1)[1])

# ------------------------------------------------------------ T11 uncertainty of the district results (revision)
PZ = os.path.join(N, "12_tashkent", "pedestrian_z2.json"); SCT = os.path.join(N, "14_traffic_scenarios", "scenarios_sct.json")
if os.path.exists(PZ) and "tash_dx4_th45_sct03" in json.load(open(PZ)):
    pz = json.load(open(PZ)); K = ("c_mean", "c_p95", "c_p99", "c_max", "U_mean")
    rel = lambda a, b: [100 * (pz[b]["ped"][k] - pz[a]["ped"][k]) / pz[a]["ped"][k] for k in K]
    urows = ["| source | variation (θ = 45°) | c̄ | c₉₅ | c₉₉ | c_max | Ū |", "|---|---|---|---|---|---|---|"]
    for src, var, a, b in (("discretisation", "dx = 2 m vs 4 m", "tash_dx4_th45", "tash_dx2_th45"),
                           ("turbulence model", "Kato–Launder vs standard k–ε", "tash_dx4_th45", "tash_dx4_th45_kl"),
                           ("turbulent Schmidt number", "Sc_t = 0.3 vs 0.7", "tash_dx4_th45_sct07r", "tash_dx4_th45_sct03"),
                           ("(control: restart)", "Sc_t = 0.7 restarted vs published run", "tash_dx4_th45", "tash_dx4_th45_sct07r")):
        urows.append(f"| {src} | {var} | " + " | ".join("0.0 %" if abs(v) < 0.05 else f"{v:+.1f} %" for v in rel(a, b)) + " |")
    base = pz["tash_dx4_th45"]["ped"]
    txt = ["# T11 — Uncertainty of the district results (revision): pedestrian level z = 2 m, 0 < x, y < 600 m\n",
           f"Reference: dx = 4 m, standard k–ε, Sc_t = 0.7, θ = 45°, reference emission (c̄ = {base['c_mean']:.2f}, c₉₅ = {base['c_p95']:.1f}, "
           f"c₉₉ = {base['c_p99']:.1f}, c_max = {base['c_max']:.1f} µg/m³, Ū = {base['U_mean']:.3f} m/s). Relative change of each quantity "
           "when one input is varied. The Sc_t runs restart from the converged flow of the reference run (`--init_from`); the control row "
           "shows that the restart itself does not change the result.\n", *urows]
    sr = json.load(open(SCT))["scenarios"]["central"] if os.path.exists(SCT) else None
    if sr:
        a, b = sr["ts_dx4_th45_sct07r"], sr["ts_dx4_th45_sct03"]
        KK = ("c_mean", "c_p95", "c_p99", "c_max", "dNO2_mean_Romberg1996_bg40", "dNO2_mean_Baechlin2008_bg40",
              "dNO2_mean_Romberg1996_bg80", "dNO2_mean_Baechlin2008_bg80")
        txt += ["\n## Central traffic scenario (T10), θ = 45°: Sc_t = 0.3 vs 0.7\n",
                "| quantity | Sc_t = 0.7 | Sc_t = 0.3 | change |", "|---|---|---|---|"]
        txt += [f"| {k} | {a[k]:.2f} | {b[k]:.2f} | {100 * (b[k] - a[k]) / a[k]:+.1f} % |" for k in KK]
    r03 = pz["tash_dx4_th45_sct03"]
    if abs(r03["balance"]) > 1e-9:
        txt.append(f"\nScalar convergence of the Sc_t = 0.3 reference-emission run: the relative mass balance stopped at {r03['balance']:.1e} "
                   "(criterion 1e-9 not met; see `scalar_info` in its summary.json)."
                   + (f" The central-scenario run with Sc_t = 0.3 reached {sr['ts_dx4_th45_sct03']['balance']:.1e}." if sr else ""))
    txt.append("\nSource: `results/12_tashkent/pedestrian_z2.json` (`pedestrian_z2.py`), `results/14_traffic_scenarios/scenarios_sct.json` "
               "(`tash_scenarios.py`); runs `tash_dx4_th45_sct03`, `tash_dx4_th45_sct07r`, `ts_dx4_th45_sct03`, `ts_dx4_th45_sct07r`.")
    write("T11_uncertainty_district.md", "\n".join(txt))
