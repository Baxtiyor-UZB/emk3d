#!/bin/bash
# Record of the published runs: paths refer to the authors' workstation ($HOME/emc3d_ishlar work folders, $HOME/emc3d_env) and must be adapted.
# pkg/ is the v0.9cc package: its codasc3d.py is emc3d/tests/codasc3d_full.py in this repository; data_codasc/ has the layout written by data/codasc/download.sh.
cd $HOME/emc3d_ishlar/codasc
until grep -q '^tash_dx2_th45	' $HOME/emc3d_ishlar/v09/results/v09/status.tsv; do sleep 60; done
export EMC3D_BACKEND=gpu OMP_NUM_THREADS=5 OPENBLAS_NUM_THREADS=5
T=pkg/emc3d/tests/codasc3d.py; D="--data $HOME/emc3d_ishlar/codasc/data_codasc --src_ext 0.92 --tol 1e-6"
run(){ n=$1; shift; s=$(date +%s); ~/emc3d_env/bin/python -u $T $D "$@" --out $n > $n.log 2>&1; printf '%s\t%s\t%s\n' $n $? $(( $(date +%s)-s )) >> status.tsv; }
( run Y_a45_r16 --wh 1 --alpha 45 --res 16 --iters 10000; run Y_a45_r16_s03 --wh 1 --alpha 45 --res 16 --sct 0.3 --iters 10000 ) &
( run Y_a00_r16 --wh 1 --alpha 0 --res 16 --iters 3000 --alpha_u 0.3 --alpha_p 0.2; run Y_a00_r16_s03 --wh 1 --alpha 0 --res 16 --sct 0.3 --iters 3000 --alpha_u 0.3 --alpha_p 0.2 ) &
wait
