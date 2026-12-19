#!/bin/bash
# Record of the runs added in the revision (December 2026, GPU, FP64). Paths refer to the authors' workstation
# ($HOME/emc3d_env, $HOME/emc3d_ishlar work folders, input CSV) and must be adapted.
# Light outputs copied to: results/05_V6_cube_GCI (b/24), results/08_Val1a_cube_KL (b/24),
# results/07_path_independence/v10_code_consistency (b/8 check), results/12_tashkent and results/14_traffic_scenarios (Sc_t).
ROOT=$(cd "$(dirname "$0")/.." && pwd)
PY=${PY:-$HOME/emc3d_env/bin/python}; T=$ROOT/emc3d/tests; CSV=${CSV:-$HOME/2-Q1/tashkent_600m.csv}
export EMC3D_BACKEND=gpu OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8

# 1) Cube: consistency check of the current code at b/8, then the fifth grid b/24 (153 x 120 x 60 = 1.1 M cells)
mkdir -p $HOME/emc3d_ishlar/r3_cube && cd $HOME/emc3d_ishlar/r3_cube
$PY $T/cube3d.py --res 8  --theta 0 --tol 1e-6 --iters 8000  --out run_cube_res8_th0_ar1_check > cube_r8_check.log 2>&1
$PY $T/cube3d.py --res 24 --theta 0 --tol 1e-6 --iters 12000 --out run_cube_res24_th0_ar1 > cube_r24_th0.log 2>&1
$PY $T/cube3d.py --res 24 --theta 0 --tol 1e-6 --iters 12000 --turb kl --out kl_cube_r24_th0 > kl_cube_r24_th0.log 2>&1

# 2) Tashkent, theta = 45 deg: turbulent Schmidt number 0.3, and a control with 0.7, both restarted from the converged
#    flow of the published run (tash_dx4_th45, results/run_v09.sh), for the reference emission and the central traffic scenario
mkdir -p $HOME/emc3d_ishlar/r3_city && cd $HOME/emc3d_ishlar/r3_city
INIT=$HOME/emc3d_ishlar/v09/results/v09/tash_dx4_th45/fields_th45.npz
REF="--csv $CSV --inlet rh --z0 0.5 --tol 1e-6 --iters 8000 --dx 4 --theta 45 --roads 197,0,600,480,417,24;600,208,133,600,417,24 --queue 466,320,120,3"
SCN="--csv $CSV --inlet rh --z0 0.5 --roads 197,0,600,480,1000,28;600,208,133,600,1000,28 --queue 466,320,0,1 --basis 0,150,200,250 --basis_q 1000
     --no_basis_solve --combo markaziy:R0=0.78,R1=0.78,Q0_150=0.24,Q150_200=0.24 --dx 4 --theta 45 --tol 1e-6 --iters 2000"
for pair in "0.3 sct03" "0.7 sct07r"; do
  set -- $pair
  $PY $T/demo_city.py $REF --sct $1 --init_from $INIT --out tash_dx4_th45_$2 > tash_dx4_th45_$2.log 2>&1
  $PY $T/demo_city.py $SCN --sct $1 --init_from $INIT --out ts_dx4_th45_$2 > ts_dx4_th45_$2.log 2>&1
done

# 3) Post-processing (folders of links to the run folders, so that one call covers old and new runs)
#    pedestrian_z2.py <folder with tash_dx*_th*/>  -> results/12_tashkent/pedestrian_z2.{md,json}
#    tash_scenarios.py <folder with ts_dx4_th45, ts_dx4_th45_sct03, ts_dx4_th45_sct07r> --out scenarios_sct
#                                                  -> results/14_traffic_scenarios/scenarios_sct.{md,json}
#    python emc3d/tests/make_tables.py .           -> paper/tables/T03 (b/24, GCI), T08, T11 (uncertainty)
