# Paper tables and figures

Tables are generated from `results/` by `emc3d/tests/make_tables.py` (run from the repository root: `python emc3d/tests/make_tables.py .`).
Each table file lists its source files at the end. Some table files contain more rows than the printed table (e.g. sensitivity
runs); the paper shows a subset.

| paper | file |
|---|---|
| Table I (boundary conditions) | — (no computation; see `emc3d/core.py`, `wind_bcs`) |
| Table II (manufactured solution) | `tables/T01_V1_MMS.md` |
| Table III (lid-driven cavity); channel, Sec. III C | `tables/T02_V2_V3_cavity_channel.md` |
| Sec. III D–E (scalar conservation, cube GCI, rotation invariance), Sec. IV A (Kato–Launder) | `tables/T03_cube_V5_V6_V7_Val1a.md` |
| Table IV (path independence) | `tables/T04_path_independence.md` |
| Table V (AIJ Case A) | `tables/T05_Val1b_AIJ_caseA.md` |
| Table VI (CODASC) | `tables/T06_Val3_CODASC.md` |
| Table VII (horizontal homogeneity) | `tables/T07_V4_inflow_homogeneity.md` |
| Table VIII (Tashkent, 8 wind directions) | `tables/T08_Tashkent.md` |
| Table IX (traffic scenarios) | `tables/T10_traffic_scenarios.md` |
| Table X (CPU vs GPU) | `tables/T09_performance.md` |

| paper | file | produced by |
|---|---|---|
| Fig. 1 | `figures/F01_V1_mms_order.png` | `make_figures.py` |
| Fig. 2 | `figures/F02_V6_cube_b16_std.png` | `cube3d.py --res 16` (`results/05_V6_cube_GCI/run_cube_res16_th0_ar1/fig_cube.png`) |
| Fig. 3 | `figures/F03a_Val1b_AIJ_std_b16.png` | `aij_plot.py results/09_Val1b_AIJ_caseA/std_r16` |
| Fig. 4 | `figures/F04a_Val3_CODASC_a90.png` | `codasc_summary.py` |
| Fig. 5 | `figures/F04b_Val3_CODASC_a45.png` | `codasc_summary.py` |
| Fig. 6 | `figures/F05_V4_profiles.png` | `make_figures.py` |
| Fig. 7 | `figures/F06_tashkent_8_directions.png` | `tash_summary.py` |
| Fig. 8 | `figures/F09_tashkent_scenario_central.png` | `tash_scenarios.py` |
| supplementary | `figures/F03b_Val1b_AIJ_KL_b16.png` (AIJ, Kato–Launder), `figures/F04c_Val3_CODASC_a0.png` (CODASC, parallel wind), `figures/F07_tashkent_direction_diagram.png` (pedestrian-level c̄ and c₉₅ versus wind direction) | as above |

Figures 2, 7 and 8 are the submitted versions, whose surrounding white space was trimmed after generation; the scripts
reproduce the same content. Figures 4, 5 and `F04c` plot CODASC measurements (© CODASC, KIT).
Section numbers refer to the submitted manuscript.
