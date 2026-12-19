# Paper tables and figures

Tables are generated from `results/` by `emc3d/tests/make_tables.py` (run from the repository root: `python emc3d/tests/make_tables.py .`).
Each table file lists its source files at the end. Some table files contain more rows than the printed table (e.g. sensitivity
runs); the paper shows a subset.

| paper | file |
|---|---|
| Table 1 (boundary conditions) | — (no computation; see `emc3d/core.py`, `wind_bcs`) |
| Table 2 (manufactured solution) | `tables/T01_V1_MMS.md` |
| Table 3 (lid-driven cavity); channel, Section 3.3 | `tables/T02_V2_V3_cavity_channel.md` |
| Sections 3.4–3.5 (scalar conservation, cube GCI, rotation invariance), Section 4.1 (Kato–Launder) | `tables/T03_cube_V5_V6_V7_Val1a.md` |
| Table 4 (path independence) | `tables/T04_path_independence.md` |
| Table 5 (AIJ Case A) | `tables/T05_Val1b_AIJ_caseA.md` |
| Table 6 (CODASC) | `tables/T06_Val3_CODASC.md` |
| Table 7 (horizontal homogeneity) | `tables/T07_V4_inflow_homogeneity.md` |
| Table 8 (Tashkent, 8 wind directions) | `tables/T08_Tashkent.md` |
| Table 9 (traffic scenarios) | `tables/T10_traffic_scenarios.md` |
| Table 10 (CPU vs GPU) | `tables/T09_performance.md` |
| revision: uncertainty of the district results (grid, turbulence model, Sc_t) | `tables/T11_uncertainty_district.md` |

| paper | file | needs, besides the repository |
|---|---|---|
| Fig. 1 | `figures/Figure1.pdf` | — |
| Fig. 2 | `figures/Figure2.png` | velocity field of the cube run at b/16 |
| Fig. 3 | `figures/Figure3.pdf` | — |
| Fig. 4 | `figures/Figure4.pdf` | wall concentrations of the CODASC runs (`walls.npz`, with the measurements) |
| Fig. 5 | `figures/Figure5.pdf` | as Fig. 4 |
| Fig. 6 | `figures/Figure6.pdf` | — |
| Fig. 7 | `figures/Figure7.png` | concentration fields of the eight Tashkent runs |
| Fig. 8 | `figures/Figure8.png` | concentration fields of the eight traffic-scenario runs |

All eight are drawn by `emc3d/tests/make_paper_figures.py` in the form submitted to the journal (line plots as vector
PDF, field maps as 600 dpi PNG). The 3D field files are not included in the repository and CODASC measurements may not
be redistributed, so the script skips a figure whose input is missing; re-running the corresponding computation
recreates the input.

Supplementary figures, not in the paper: `figures/F03b_Val1b_AIJ_KL_b16.png` (AIJ, Kato–Launder; `aij_plot.py`),
`figures/F04c_Val3_CODASC_a0.png` (CODASC, parallel wind; `codasc_summary.py`), `figures/F07_tashkent_direction_diagram.png`
(pedestrian-level c̄ and c₉₅ versus wind direction; `tash_summary.py`).

Figures 4, 5 and `F04c` plot CODASC measurements (© CODASC, KIT).
Section numbers refer to the submitted manuscript.
