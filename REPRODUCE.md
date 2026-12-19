# Reproducing the results

This file lists everything needed to re-run the computations of the paper and check the results: software,
convergence settings, model constants, the command and input parameters of every study, run times, and the numbers to
compare. The shorter table in `README.md` ("Re-running the computations") points here.

## 1. Workflow

```
case script (emc3d/tests/*.py)  ->  <run folder>/summary.json, *.csv, *.png  +  <name>.log
                                ->  copy the light files into results/NN_*/  (not fields*.npz)
emc3d/tests/make_tables.py .         ->  paper/tables/T01–T11.md
emc3d/tests/make_paper_figures.py .  ->  paper/figures/Figure1–8
```

1. Install the environment (Section 2).
2. Run a case script from an empty work folder (Section 5). Each script prints its grid, the residual every 50–100
   outer iterations and a `Converged: it=…` line, then writes a run folder with `summary.json`.
3. Compare `summary.json` and the last lines of the log with the stored files in `results/NN_*/` (Section 6).
4. Rebuild the tables and figures from the repository root:
   `python emc3d/tests/make_tables.py .` and `python emc3d/tests/make_paper_figures.py .`.
   Each table file ends with the list of files it was built from.

The `run_*.sh` scripts in `results/` are the records of the published runs. They use the folders of the authors'
workstation (`$HOME/emc3d_env`, `$HOME/emc3d_ishlar/...`, the CSV path); set `PY`, `CSV` and the work folder before use.

## 2. Software and hardware

| item | tested version |
|---|---|
| OS | Ubuntu 22.04 |
| Python | 3.10 |
| NumPy / SciPy | 2.2.6 / 1.15.3 |
| PyAMG | 5.4.1 |
| SymPy | 1.14.0 (manufactured-solution test only) |
| Matplotlib | 3.10.9 (figures) |
| CuPy (GPU backend) | 14.2, CUDA 12, `cupy-cuda12x[ctk]` |
| GPU / CPU | NVIDIA RTX 3090 (24 GB) / Intel i9-12900K |

```bash
python3 -m venv ~/emc3d_env && source ~/emc3d_env/bin/activate
pip install -r requirements.txt
pip install -r requirements-gpu.txt                  # optional
export EMC3D_BACKEND=gpu                             # cpu (default) or gpu
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8      # threads of the CPU parts
```

Both backends run the same code in double precision; most of the published runs used the GPU backend.

## 3. Convergence settings

| quantity | definition | value |
|---|---|---|
| continuity residual | Σ\|cell mass imbalance\| before the pressure correction / inflow mass flux (largest face flux if there is no inflow) | — |
| momentum residual | L1 norm of the algebraic residual / Σ a_P \|u_P\| | — |
| outer-iteration stop | max(continuity, momentum) < `tol`, checked after the ramp | `tol` = 1e-9: MMS, cavity, channel; 1e-6: cube, AIJ, CODASC, Tashkent; 1e-8: path-independence and rotation tests; 1e-7: horizontal homogeneity |
| linear solves, u, v, w, k, ε | relative residual (BiCGSTAB + ILU on CPU, + Jacobi on GPU) | 0.05 (`Solver(lin_tol=0.05)`); grids below 12 000 cells use a direct sparse solver |
| pressure correction | relative residual (CG + AMG) | 1e-3 |
| under-relaxation | `run(alpha_u, alpha_p, alpha_k)` | default 0.7 / 0.3 / 0.5; Tashkent 0.5 / 0.3 / 0.5; CODASC 0.5 / 0.3; 2 m Tashkent grid and CODASC α = 0°: 0.3 / 0.2 |
| ramp | relaxation rises linearly from 0.3 / 0.2 to the set values over the first `ramp` iterations | 30 (MMS, cavity), 50 (channel, V-4), 100 (all others) |
| scalar stop | max relative change < 1e-8 **and** \|relative mass balance\| < 1e-9 (`solve_scalar(tol=1e-8, bal_tol=1e-9)`) | linear tolerance 1e-6, relaxation 0.8 |

With Majumdar's correction in the Rhie–Chow interpolation the converged solution does not depend on `alpha_u`; the
relaxation factors only change the number of iterations. If the scalar criterion is not met the solver prints
`WARNING: scalar balance criterion not met` and records `scalar_info.stop` in `summary.json`.

## 4. Model constants

Defined at the top of `emc3d/core.py`:

| constant | value |
|---|---|
| C_μ, C_1ε, C_2ε, σ_k, σ_ε | 0.09, 1.44, 1.92, 1.0, 1.3 |
| κ, E (wall function) | 0.41, 9.793 |
| y⁺ at the viscous/log switch | 11.63 |
| turbulent Schmidt number Sc_t | 0.7 (`--sct` in `codasc3d_full.py` and `demo_city.py`) |
| air | ρ = 1.204 kg/m³, ν = 1.5e-5 m²/s; molecular diffusivity ν/0.7 |
| turbulence model | standard k–ε; Kato–Launder with `--turb kl` |
| convection | upwind + deferred correction, TVD van Leer (`scheme="tvd"`) in all turbulent runs |

## 5. Studies: commands and inputs

Times are GPU wall times of the flow solution with the current code (from the logs; the scalar stage adds 5–20 %).

| study (paper) | command | main inputs | tol | GPU time |
|---|---|---|---|---|
| V-1 MMS (Table 2, Fig. 1) | `mms3d.py n scheme` with n = 8, 16, 32, 64 and scheme = `quick`, `tvd`, `round` | unit cube, Re = 100, analytic source terms | 1e-9 | n = 64: 80–155 s |
| V-2 cavity (Table 3) | `cavity3d.py n Re`; `CAVITY_OUT=<folder>` | Re = 100 (n = 32, 48, 64), 400 (48, 64, 96), 1000 (64, 96, 128); QUICK | 1e-9 | n = 128: 22 min |
| V-3 channel (Sec. 3.3) | `channel3d.py nz 7.5e4` | nz = 8, 16, 32; length 400 h | 1e-9 | minutes |
| V-5 scalar (Sec. 3.4) | `scalar3d.py --res 8 --tol 1e-6` | ground source behind the cube | 1e-6 | 3 min |
| V-6 cube GCI (Sec. 3.5, Fig. 2) | `cube3d.py --res r --theta 0 --tol 1e-6 --iters 8000`, r = 6, 8, 12, 16, 24 | b = 0.1 m, u_H = 4 m/s, u ∝ z^0.25, I = 10 %; fine zone [−b, 3b]×[−1.5b, 1.5b]×[0, 1.5b], stretching 1.12, domain [−6b, 15b]×[−6b, 6b]×[0, 6b] | 1e-6 | b/8: 35 s; b/12: 51 s; b/24: 11 min |
| V-7 rotation (Sec. 3.6) | `cube3d.py --res 8 --theta 0 --tol 1e-8`; `--theta 90 --swapxy`; `--theta 180 --flipx` | as V-6 | 1e-8 | ~3 min each |
| path independence (Table 4) | `cube3d.py --res 8 --theta 0 --tol 1e-8`, varying `alpha_u`, linear tolerances and backend; Tashkent θ = 45° with `--alpha_u 0.5` and `0.3`, `--tol 1e-8` | see `results/07_path_independence/` | 1e-8 | — |
| Val-1a cube, KL (Sec. 4.1) | `cube3d.py --res r --theta 0 --tol 1e-6 --turb kl`, r = 6 … 24 | as V-6 | 1e-6 | b/24: 9 min |
| Val-1b AIJ Case A (Table 5, Fig. 3) | `aij_caseA.py --res 8\|12\|16 --turb std\|kl` | 1:1:2 building, inflow and data from `data/aij/caseA` | 1e-6 | b/16: 17–18 min |
| Val-3 CODASC (Table 6, Figs. 4–5) | `codasc3d_full.py --data <CODASC> --wh 1 --alpha 90\|45\|0 --res 16 --src_ext 0.92 --tol 1e-6 --iters 10000 [--sct 0.3\|0.5]`; α = 0: `--iters 3000 --alpha_u 0.3 --alpha_p 0.2` | H = 0.12 m, u_H = 4.65 m/s, u ∝ z^0.30, W/H = 1 | 1e-6 | see logs |
| V-4 homogeneity (Table 7, Fig. 6) | `abl_homog.py --theta 0 --cfg ABCD --dxh 10`; `--theta 45 --cfg AD --dxh 15` | empty 900 m domain, z0 = 0.5 m | 1e-7 | minutes |
| Tashkent (Table 8, Fig. 7) | `demo_city.py --csv data/tashkent_600m.csv --inlet rh --z0 0.5 --dx 4 --theta θ --tol 1e-6 --iters 8000 --roads "197,0,600,480,417,24;600,208,133,600,417,24" --queue 466,320,120,3` | θ = 0, 45, …, 315; Richards–Hoxey inflow, u = 4 m/s at 30 m; z0 = 0.5 m outside, 0.03 m inside the built core; 150 m margin; top 300 m; 180×180×34 = 1.1 million cells | 1e-6 | 7–23 min per direction |
| Tashkent, KL | as above, `--theta 45 --turb kl` | | 1e-6 | 7 min |
| Tashkent, 2 m grid | as above, `--dx 2 --alpha_u 0.3 --alpha_p 0.2 --iters 12000 --theta 45` | 340×340×54 = 6.2 million cells, 8–14 GB | 1e-6 (reached 1.3e-6) | 2.5 h |
| traffic scenarios (Table 9, Fig. 8) | `results/14_traffic_scenarios/run_scenarios.sh` (`--combo …`, `--init_from` the converged flow) | EMEP/EEA emission factors, see the script header | 1e-6 | 0.5–4 min per direction |
| performance (Table 10) | `results/13_performance/run_bench.sh`, `run_bench_cpu.sh` | | | |

θ = 225° and 270° (Tashkent) converge slowly; the published 225° solution is a continuation
(`--init_from tash_dx4_th225/fields_th225.npz`, `results/12_tashkent/tash_dx4_th225_cont`).

Post-processing: `pedestrian_z2.py <run folder>` (pedestrian-level statistics at exactly z = 2 m), `tash_summary.py`,
`tash_scenarios.py`, `gci_city.py`, `aij_plot.py`, `codasc_summary.py`. These read the 3D field files (`fields_th*.npz`,
written by `demo_city.py`), which are not in the repository because of their size.

## 6. Checking a reproduction

| quantity | stored value | file |
|---|---|---|
| MMS L2 errors, n = 64, QUICK | u 1.028e-04, w 2.104e-04, p 1.431e-04, 1896 iterations | `results/01_V1_mms/mms_64.log` |
| cube b/8, X_R/b | 2.2526165 (417 iterations) | `results/05_V6_cube_GCI/run_cube_res8_th0_ar1/summary.json` |
| cube b/12, X_R/b | 2.2113 | `results/05_V6_cube_GCI/run_cube_res12_th0_ar1/summary.json` |
| Tashkent θ = 45°, c̄ / c₉₅ at z = 2 m | 27.11 / 149.3 µg/m³ | `results/12_tashkent/pedestrian_z2.md` |

On the same backend a rerun reproduces the stored values to all printed digits; the number of iterations can differ
by a few. The CPU and GPU paths are different iteration maps: at `tol = 1e-6` they agree to about four significant
digits (cube b/12: X_R/b = 2.21134 on the GPU, 2.21157 on the CPU, `results/13_performance/`), at `tol = 1e-8` to
seven or eight (Table 4). Example: a rerun of the cube at b/8 on the GPU with the current code gave
X_R/b = 2.252616466 in 418 iterations (stored: 2.252616486, 417).

## 7. Runs added in the revision

All commands are in `results/run_r3.sh`.

| run | command | result |
|---|---|---|
| cube b/8, current code | `cube3d.py --res 8 --theta 0 --tol 1e-6 --iters 8000` | X_R/b = 2.252616466 (stored 2.252616486); `results/07_path_independence/v10_code_consistency/` |
| cube b/24, standard k–ε | `cube3d.py --res 24 --theta 0 --tol 1e-6 --iters 12000` (153×120×60 = 1.1 million cells) | X_R/b = 2.1147, 2374 iterations, 678 s; three-grid GCI (b/12, b/16, b/24) in table T03 |
| cube b/24, Kato–Launder | as above with `--turb kl` | X_R/b = 2.3067, 2442 iterations, 541 s |
| Tashkent θ = 45°, Sc_t = 0.3 and 0.7 | Tashkent command with `--theta 45 --sct 0.3` (or `0.7`) `--init_from tash_dx4_th45/fields_th45.npz` | pedestrian-level statistics in `results/12_tashkent/pedestrian_z2.md`; uncertainty split in table T11 |
| central traffic scenario, Sc_t = 0.3 and 0.7 | `run_scenarios.sh` command for θ = 45° with `--sct` and the same `--init_from` | `results/14_traffic_scenarios/scenarios_sct.md`, table T11 |

The Sc_t = 0.7 runs restart from the same converged flow as the Sc_t = 0.3 runs; they reproduce the published results
to 0.01 % and isolate the effect of Sc_t from that of the restart.

## 8. Data not in this repository

- **CODASC** wind-tunnel data (KIT) may not be redistributed. `data/codasc/download.sh` downloads them from the
  CODASC database; cite "CODASC data base, Laboratory of Building- and Environmental Aerodynamics, IfH, KIT".
  Figures 4 and 5 and table T06 need them.
- **3D field files** (`fields_*.npz`, 0.05–0.4 GB each) are recreated by the case scripts.
