#!/bin/bash
# Record of the published runs: paths refer to the authors' workstation ($HOME/emc3d_ishlar work folders, $HOME/emc3d_env, input CSV) and must be adapted.
# v0.10 traffic scenario: 8-lane roads (width 28 m), queue on the inbound lanes at 0–150/150–200/200–250 m — basis fields.
# The flow is continued from the previously converged fields (passive scalar — the flow does not change); tash_emissions.py then forms the linear combination.
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
PY=$HOME/emc3d_env/bin/python; T=$ROOT/emc3d/tests; CSV=$HOME/2-Q1/tashkent_600m.csv
V9=$HOME/emc3d_ishlar/v09/results/v09; cd $HOME/emc3d_ishlar/v10_trafik
export EMC3D_BACKEND=gpu OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
run(){ n=$1; shift; grep -q "^$n	0	" status.tsv 2>/dev/null && return; s=$(date +%s); stdbuf -oL $PY "$@" --out $n > $n.log 2>&1; printf '%s\t%s\t%s\n' $n $? $(( $(date +%s)-s )) >> status.tsv; }
ROADS="197,0,600,480,1000,28;600,208,133,600,1000,28"
B="--csv $CSV --inlet rh --z0 0.5 --roads $ROADS --queue 466,320,0,1 --basis 0,150,200,250 --basis_q 1000"
[ "$1" = "test" ] && { run test_dx8 $T/demo_city.py $B --dx 8 --theta 45 --tol 1e-5 --iters 1500; exit; }
for th in 45 0 90 135 180 270 315; do
  run tb_dx4_th$th $T/demo_city.py $B --dx 4 --theta $th --tol 1e-6 --iters 2000 --init_from $V9/tash_dx4_th$th/fields_th$th.npz
done
run tb_dx4_th225 $T/demo_city.py $B --dx 4 --theta 225 --tol 1e-6 --iters 1500 --alpha_u 0.3 --alpha_p 0.2 --init_from $V9/tash_dx4_th225_cont/fields_th225.npz
run tb_dx2_th45 $T/demo_city.py $B --dx 2 --theta 45 --tol 1.5e-6 --iters 2500 --alpha_u 0.3 --alpha_p 0.2 --init_from $V9/tash_dx2_th45/fields_th45.npz
echo DONE >> status.tsv
