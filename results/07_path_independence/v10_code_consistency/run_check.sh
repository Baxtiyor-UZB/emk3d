#!/bin/bash
# Record of the published runs: paths refer to the authors' workstation ($HOME/emc3d_ishlar work folders, $HOME/emc3d_env) and must be adapted.
# Does the v0.10 code (merged v0.9 core; this repository) reproduce the AIJ/CODASC results obtained with the v0.9cc core?
ROOT=$(cd "$(dirname "$0")/../../.." && pwd)
PY=$HOME/emc3d_env/bin/python; T=$ROOT/emc3d/tests; cd $HOME/emc3d_ishlar/v10_tekshiruv
export EMC3D_BACKEND=gpu OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
( $PY -u $T/aij_caseA.py --data $ROOT/data/aij/caseA --res 8 --turb std --out std_r8 > std_r8.log 2>&1; echo "aij $?" >> progress.txt ) &
( $PY -u $T/codasc3d_full.py --data $HOME/emc3d_ishlar/codasc/data_codasc --src_ext 0.92 --tol 1e-6 --wh 1 --alpha 90 --res 8 --iters 10000 --out Y_a90_r8 > Y_a90_r8.log 2>&1; echo "codasc $?" >> progress.txt ) &
wait; echo DONE >> progress.txt
