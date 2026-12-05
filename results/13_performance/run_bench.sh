#!/bin/bash
# Record of the published runs: paths refer to the authors' workstation ($HOME/emc3d_ishlar work folders, $HOME/emc3d_env, input CSV) and must be adapted.
# v0.10: CPU vs GPU performance with identical code (run sequentially, with the GPU otherwise idle). Output: bench.tsv
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
PY=$HOME/emc3d_env/bin/python; T=$ROOT/emc3d/tests; CSV=$HOME/2-Q1/tashkent_600m.csv
cd $HOME/emc3d_ishlar/bench
ROADS="197,0,600,480,417,24;600,208,133,600,417,24"; Q="466,320,120,3"
C="--csv $CSV --inlet rh --z0 0.5 --tol 1e-12 --theta 45 --roads $ROADS --queue $Q"
# city: stopped once the "it 100" line appears (the scalar stage is not needed)
city(){ n=$1; be=$2; th=$3; shift 3; ( export EMC3D_BACKEND=$be OMP_NUM_THREADS=$th OPENBLAS_NUM_THREADS=$th MKL_NUM_THREADS=$th
  stdbuf -oL $PY $T/demo_city.py "$@" --iters 100 --out $n > $n.log 2>&1 ) & p=$!
  while kill -0 $p 2>/dev/null; do grep -qE '^it +100 ' $n.log && { pkill -P $p; kill $p; break; }; sleep 15; done; wait $p 2>/dev/null
  printf '%s\t%s\n' $n "$(grep -E '^it +(50|100) ' $n.log | tr '\n' ' ')" >> bench.tsv; }
cube(){ n=$1; be=$2; th=$3; ( export EMC3D_BACKEND=$be OMP_NUM_THREADS=$th OPENBLAS_NUM_THREADS=$th MKL_NUM_THREADS=$th
  stdbuf -oL $PY $T/cube3d.py --res 12 --theta 0 --tol 1e-6 --out $n > $n.log 2>&1 )
  printf '%s\t%s\n' $n "$(tail -n 2 $n.log | tr '\n' ' ')" >> bench.tsv; }
cube gpu_cube_r12 gpu 4
city gpu_dx4 gpu 4 $C --dx 4
city gpu_dx2 gpu 4 $C --dx 2 --alpha_u 0.3 --alpha_p 0.2
cube cpu_cube_r12 cpu 8
city cpu_dx4 cpu 8 $C --dx 4
city cpu_dx2 cpu 8 $C --dx 2 --alpha_u 0.3 --alpha_p 0.2
echo DONE >> bench.tsv
