# emc3d — GPU-accelerated finite-volume RANS solver for urban pollutant dispersion

`emc3d` solves the steady, incompressible Reynolds-averaged Navier–Stokes equations with a k–ε closure and a passive scalar
on structured Cartesian grids with blocked-out buildings. Every lateral boundary is set to inflow, pressure outflow or symmetry
from the wind vector, so all wind directions are computed on one grid. The code runs on the CPU (NumPy/SciPy) or, in
double precision, on an NVIDIA GPU (CuPy).

This repository contains the code, input data, run scripts and results behind the paper

> B. I. Boborakhimov, N. N. Tashtemirova, N. U. Narzullayeva, N. F. Eshboyeva, O. A. Islamova, Z. S. Chay, N. X. Noraliev,
> *Path-independent convergence and direction-adaptive open boundaries in a finite-volume RANS solver for urban pollutant dispersion*, submitted to Mathematics (2026).

Every number in the paper's tables can be rebuilt from the files in `results/` with one script (see
[Rebuilding the tables and figures](#rebuilding-the-tables-and-figures)); every result folder holds the log and summary of the run
that produced it.

## Contents

- [Method](#method)
- [Repository layout](#repository-layout)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Paper → results → scripts](#paper--results--scripts)
- [Rebuilding the tables and figures](#rebuilding-the-tables-and-figures)
- [Re-running the computations](#re-running-the-computations)
  (full workflow: [REPRODUCE.md](REPRODUCE.md))
- [Data sources and licences](#data-sources-and-licences)
- [What is not in this repository](#what-is-not-in-this-repository)
- [Citation](#citation), [Licence](#licence), [Acknowledgements](#acknowledgements)

## Method

- Collocated finite volumes, SIMPLE pressure–velocity coupling, Rhie–Chow face velocities with Majumdar's relaxation correction.
- Convection: implicit upwind with deferred-correction TVD (van Leer), QUICK or ROUND-A+ (Deng 2023; used in the V-1 test only).
- Turbulence: standard k–ε or Kato–Launder; wall functions on all six face orientations, rough-wall (z₀) ground,
  constant-stress top boundary; ε imposed inside the linear system in wall-adjacent cells.
- Direction-adaptive open boundaries: for wind direction θ each lateral face becomes inflow, outflow or symmetry.
- Passive scalar with a conservative, monotone (M-matrix) discretisation; point sources and road line sources.
- Linear solvers: BiCGSTAB + ILU and AMG (pyamg) on the CPU; on the GPU BiCGSTAB + Jacobi and CG + AMG V-cycle, all FP64.
  With `EMC3D_BACKEND=gpu` the assembly also runs on the GPU.

## Repository layout

```
emc3d/                 solver package
  core.py              grid, solver (SIMPLE, k–ε, wall functions, boundary conditions, scalar transport)
  gpu.py               GPU linear solvers (CuPy, FP64)
  tests/               case scripts: verification, validation, Tashkent demonstration, table/figure builders
  tools/               osm_to_csv.py (building raster from OpenStreetMap), emissions/ (EMEP/EEA emission factors)
data/                  inputs: Tashkent building raster, AIJ Case A; CODASC download script (data not included)
results/NN_*/          one folder per study: logs, summary.json, csv, png; run scripts (run_*.sh)
paper/tables/          tables T01–T11 built from results/ by emc3d/tests/make_tables.py (map: paper/README.md)
paper/figures/         the eight figures of the paper and three supplementary figures (map: paper/README.md)
docs/                  development_log.md: English excerpts of the development log cited by tables T04 and T09
```

## Installation

Tested with Python 3.10 on Ubuntu 22.04, NumPy 2.2, SciPy 1.15, pyamg 5.4, CuPy 14.2 (CUDA 12), NVIDIA RTX 3090.

```bash
python3 -m venv ~/emc3d_env && source ~/emc3d_env/bin/activate
pip install -r requirements.txt
pip install -r requirements-gpu.txt      # optional: GPU backend (CUDA 12)
```

The case scripts import the package from the repository root; run them from the root or set `PYTHONPATH` to it.

## Quick start

```bash
export PYTHONPATH=$PWD
python emc3d/tests/mms3d.py 16 quick                        # V-1: manufactured solution, a few seconds
python emc3d/tests/cube3d.py --res 8 --theta 0 --tol 1e-6   # surface-mounted cube, X_R/b
EMC3D_BACKEND=gpu python emc3d/tests/cube3d.py --res 8 --theta 0 --tol 1e-6   # same on the GPU
```

Each script prints its arguments and convergence history and writes `summary.json` and figures to its output folder;
`python <script> --help` lists the options.

## Paper → results → scripts

| paper | study | table file | results | script(s) |
|---|---|---|---|---|
| Table 1 | boundary conditions (no computation) | — | — | `emc3d/core.py` (`wind_bcs`) |
| Table 2, Fig. 1 | V-1 manufactured solution | T01 | `results/01_V1_mms` | `mms3d.py`, `make_paper_figures.py` |
| Table 3 | V-2 lid-driven cubic cavity, grid study, Richardson extrapolation | T02 | `results/02_V2_cavity` | `cavity3d.py` |
| Section 3.3 | V-3 turbulent channel with wall functions | T02 | `results/03_V3_channel` | `channel3d.py` |
| Section 3.4 | V-5 scalar conservation | T03 | `results/04_V5_scalar` | `scalar3d.py` |
| Fig. 2, Section 3.5 | V-6 cube, grid convergence index; V-7 rotation/mirror invariance | T03 | `results/05_V6_cube_GCI`, `results/06_V7_rotation` | `cube3d.py` |
| Table 4 | path independence of the converged solution | T04 | `results/07_path_independence`, `docs/development_log.md` | `cube3d.py`, `demo_city.py` |
| Section 4.1 | Val-1a cube with Kato–Launder | T03 | `results/08_Val1a_cube_KL` | `cube3d.py --turb kl` |
| Table 5, Fig. 3 | Val-1b AIJ Case A (1:1:2 building) | T05 | `results/09_Val1b_AIJ_caseA` | `aij_caseA.py`, `aij_plot.py` |
| Table 6, Figs. 4–5 | Val-3 CODASC street canyon | T06 | `results/10_Val3_CODASC` | `codasc3d_full.py`, `codasc_summary.py` |
| Table 7, Fig. 6 | V-4 horizontal homogeneity of the approach flow | T07 | `results/11_V4_inflow_homogeneity` | `abl_homog.py`, `make_paper_figures.py` |
| Table 8, Fig. 7 | Tashkent district, 8 wind directions, 2 m grid check | T08 | `results/12_tashkent` | `demo_city.py`, `tash_summary.py`, `pedestrian_z2.py`, `gci_city.py` |
| Table 9, Fig. 8 | peak-hour traffic NOx scenarios | T10 | `results/14_traffic_scenarios` | `demo_city.py --combo`, `tash_scenarios.py`, `tools/emissions/` |
| Table 10 | CPU vs GPU performance (same code) | T09 | `results/13_performance` | `results/13_performance/run_bench*.sh` |

Scripts are in `emc3d/tests/` unless a path is given. Section and table numbers refer to the submitted manuscript.
The emission inventory of the traffic scenarios is documented in `results/14_traffic_scenarios/EMISSIONS.md`, and the
search for NO₂ observations in Tashkent in `results/14_traffic_scenarios/NO2_SOURCES.md`.

## Rebuilding the tables and figures

From the stored results, without any computation (seconds):

```bash
python emc3d/tests/make_tables.py .     # paper/tables/T01–T11
python emc3d/tests/make_paper_figures.py .    # paper/figures/Figure1, Figure3, Figure6 (the others need field files)
```

`pedestrian_z2.py` (Table 8, pedestrian-level statistics at exactly z = 2 m) and `tash_scenarios.py` (Table 9, Fig. 8) read
the 3D field files of the Tashkent runs, which are not included (see below); their outputs are stored in `results/12_tashkent/`
and `results/14_traffic_scenarios/`.

## Re-running the computations

Commands for every run are recorded in the first lines of its log and in the `run_*.sh` scripts of each results folder
(these use the paths of the authors' workstation; adapt `PY`, the data and the work folders). The full workflow —
software versions, convergence settings, model constants, input parameters, run times and the values to compare — is
in [`REPRODUCE.md`](REPRODUCE.md). Main settings:

| study | command (main arguments) |
|---|---|
| V-1 | `mms3d.py n quick` / `mms3d.py n tvd` / `mms3d.py n round`, n = 8 … 64 |
| V-2 | `cavity3d.py n Re` (n = 32 … 128, Re = 100, 400, 1000; output folder via `CAVITY_OUT`) |
| V-3 | `channel3d.py nz 7.5e4` (nz = 8, 16, 32) |
| V-5 | `scalar3d.py --res 8 --tol 1e-6` |
| V-6 | `cube3d.py --res r --theta 0 --tol 1e-6`, r = 6, 8, 12, 16, 24 (b/24 added in the revision, `results/run_r3.sh`) |
| V-7 | `cube3d.py --res 8 --tol 1e-8 --theta 90 --swapxy` and `--theta 180 --flipx` |
| Val-1a | `cube3d.py --res r --theta 0 --tol 1e-6 --turb kl` |
| Val-1b | `aij_caseA.py --data data/aij/caseA --res 8|12|16 --turb std|kl` |
| Val-3 | `codasc3d_full.py --data <CODASC folder> --wh 1 --alpha 90|45|0 --res 16 --src_ext 0.92 --tol 1e-6 [--sct 0.3] --iters 10000` (α = 0: `--iters 3000 --alpha_u 0.3 --alpha_p 0.2`) |
| V-4 | `abl_homog.py --theta 0 --cfg ABCD --dxh 10` |
| Tashkent | `demo_city.py --csv data/tashkent_600m.csv --inlet rh --z0 0.5 --dx 4 --theta θ --tol 1e-6 --roads … --queue …`; 2 m grid: `--dx 2 --alpha_u 0.3 --alpha_p 0.2 --iters 12000` (see `results/run_v09.sh`); Sc_t sensitivity: `--sct 0.3` (see `results/run_r3.sh`) |
| traffic | `demo_city.py … --basis --combo …` (see `results/14_traffic_scenarios/run_scenarios.sh`) |

Set `EMC3D_BACKEND=gpu` to use the GPU. Typical GPU times: cube b/12 51 s; Tashkent 4 m grid (1.1 million cells)
0.12 s per outer iteration, a few minutes per wind direction; 2 m grid (6.2 million cells) 1.4 s per iteration, 8–14 GB.

## Data sources and licences

| data | location | source and licence |
|---|---|---|
| Tashkent building raster, 600 m × 600 m, 1 m | `data/tashkent_600m.csv` | derived from OpenStreetMap with `emc3d/tools/osm_to_csv.py`; © OpenStreetMap contributors, available under the [Open Database License (ODbL) 1.0](https://opendatacommons.org/licenses/odbl/1-0/) — see `data/README.md` |
| AIJ benchmark, Case A | `data/aij/caseA/` | Architectural Institute of Japan, Zenodo [doi:10.5281/zenodo.15050147](https://doi.org/10.5281/zenodo.15050147), CC BY 4.0 |
| CODASC street-canyon data | **not included** | CODASC data base, Laboratory of Building- and Environmental Aerodynamics, IfH, Karlsruhe Institute of Technology (KIT), [www.codasc.de](http://www.codasc.de); free for scientific, non-commercial use with citation, redistribution not permitted. `data/codasc/download.sh` fetches it from KIT. |
| vehicle emission factors | downloaded by `emc3d/tools/emissions/` | EMEP/EEA air pollutant emission inventory guidebook 2023 (2026 update), road transport, Appendix 4 (COPERT 5 factors) |

Figures in `results/10_Val3_CODASC/` and `paper/figures/Figure4.pdf`, `Figure5.pdf`, `F04c*` plot CODASC measurements: © CODASC, KIT.

## What is not in this repository

- **3D field files** (`fields_th*.npz`, about 2 GB) of the Tashkent runs: they are reproducible with the commands above and are
  available from the corresponding author on request.
- **CODASC measurements** and anything derived from them point by point (licence, see above).
- The manuscript itself.

Run logs in `results/` are the unedited records of the original runs: some of their messages are in Uzbek and their paths
refer to the authors' workstation (home directory shortened to `~`).

## Citation

If you use this code, please cite the paper above; `CITATION.cff` gives the software citation.

## Licence

Code: MIT licence (`LICENSE`). Results, tables and figures produced by the authors: CC BY 4.0. Third-party data keep their
own licences (table above).

## Acknowledgements

Funded by the Ministry of Digital Technologies of the Republic of Uzbekistan, applied research project No. EMK.4/2026:4.
We thank the Karlsruhe Institute of Technology for the CODASC database and the Architectural Institute of Japan for the open
benchmark data. Contact: corresponding author, Digital Technologies and Artificial Intelligence Development Research Institute, Tashkent.
