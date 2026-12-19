#!/bin/bash
# Record of the published runs: paths refer to the authors' workstation (v0.9 package, $HOME/emc3d_env) and must be adapted.
cd $HOME/2-Q1/emc3d_pkg_v0.9/results; T=../emc3d/tests
export EMC3D_BACKEND=gpu OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
run(){ n=$1; shift; s=$(date +%s); ~/emc3d_env/bin/python -u "$@" > $n.log 2>&1; printf '%s\t%s\t%s\n' $n $? $(( $(date +%s)-s )) >> status.tsv; }
EMC3D_TURB=std run std_cube_r8_tol8 $T/cube3d.py --res 8 --theta 0 --tol 1e-8 --iters 8000 --out std_cube_r8_tol8
for r in 6 8 12 16; do EMC3D_TURB=kl run kl_cube_r${r}_th0 $T/cube3d.py --res $r --theta 0 --tol 1e-6 --iters 8000 --out kl_cube_r${r}_th0; done
