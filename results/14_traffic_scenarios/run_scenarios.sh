#!/bin/bash
# Record of the published runs: paths refer to the authors' workstation ($HOME/emc3d_ishlar work folders, $HOME/emc3d_env, input CSV) and must be adapted.
# v0.10: traffic scenarios (direct solution — no superposition because of TVD) + V-2 grid study + CPU dx2 measurement
# Emissions (EMEP/EEA 2023 COPERT 5, peak hour, 8 lanes): free flow q_f [µg/(m s), both directions]; queue q_n (4 inbound lanes)
#   central: q_f 780, q_n 630, L 200;  low: 270 / 275 / 150;  high: 1600 / 1120 / 250;  weights R = q_f/1000, Q = (q_n − q_f/2)/1000
#   Scenario labels in --combo are kept as stored in the published run outputs: markaziy = central, past = low, yuqori = high.
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
PY=$HOME/emc3d_env/bin/python; T=$ROOT/emc3d/tests; CSV=$HOME/2-Q1/tashkent_600m.csv
V9=$HOME/emc3d_ishlar/v09/results/v09; W=$HOME/emc3d_ishlar/v10_trafik; cd $W
while ps -C python -o args | grep -q 'tb_dx4_th180'; do sleep 10; done
export EMC3D_BACKEND=gpu OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
run(){ n=$1; shift; grep -q "^$n	0	" status.tsv 2>/dev/null && return; s=$(date +%s); stdbuf -oL $PY "$@" > $n.log 2>&1; printf '%s\t%s\t%s\n' $n $? $(( $(date +%s)-s )) >> status.tsv; }
ROADS="197,0,600,480,1000,28;600,208,133,600,1000,28"
B="--csv $CSV --inlet rh --z0 0.5 --roads $ROADS --queue 466,320,0,1 --basis 0,150,200,250 --basis_q 1000 --no_basis_solve"
CM="markaziy:R0=0.78,R1=0.78,Q0_150=0.24,Q150_200=0.24;markaziy_L150:R0=0.78,R1=0.78,Q0_150=0.24;markaziy_L250:R0=0.78,R1=0.78,Q0_150=0.24,Q150_200=0.24,Q200_250=0.24;past:R0=0.27,R1=0.27,Q0_150=0.14;yuqori:R0=1.6,R1=1.6,Q0_150=0.32,Q150_200=0.32,Q200_250=0.32"
init(){ th=$1; [ -f $W/tb_dx4_th$th/fields_th$th.npz ] && { echo $W/tb_dx4_th$th/fields_th$th.npz; return; }
        [ $th = 225 ] && echo $V9/tash_dx4_th225_cont/fields_th225.npz || echo $V9/tash_dx4_th$th/fields_th$th.npz; }
for th in 45 0 90 135 180 270 315; do run ts_dx4_th$th $T/demo_city.py $B --combo "$CM" --dx 4 --theta $th --tol 1e-6 --iters 2000 --init_from $(init $th) --out ts_dx4_th$th; done
run ts_dx4_th225 $T/demo_city.py $B --combo "$CM" --dx 4 --theta 225 --tol 1e-6 --iters 1500 --alpha_u 0.3 --alpha_p 0.2 --init_from $(init 225) --out ts_dx4_th225
run ts_dx2_th45 $T/demo_city.py $B --combo "markaziy:R0=0.78,R1=0.78,Q0_150=0.24,Q150_200=0.24" --dx 2 --theta 45 --tol 1.5e-6 --iters 2500 --alpha_u 0.3 --alpha_p 0.2 --init_from $V9/tash_dx2_th45/fields_th45.npz --out ts_dx2_th45
# V-2: cavity grid study (Re 100/400/1000)
mkdir -p $W/runs; export CAVITY_OUT=$W/runs
for nr in "32 100" "48 100" "64 100" "48 400" "64 400" "96 400" "64 1000" "96 1000" "128 1000"; do set -- $nr; run kav_n$1_Re$2 $T/cavity3d.py $1 $2; done
echo GPU_DONE >> status.tsv
# CPU dx2 measurement (while the GPU is idle; 100 iterations, timed over iterations 50–100)
cd $HOME/emc3d_ishlar/bench; ( export EMC3D_BACKEND=cpu OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
  stdbuf -oL $PY $T/demo_city.py --csv $CSV --inlet rh --z0 0.5 --tol 1e-12 --theta 45 --roads "197,0,600,480,417,24;600,208,133,600,417,24" --queue 466,320,120,3 --dx 2 --alpha_u 0.3 --alpha_p 0.2 --iters 100 --out cpu_dx2 > cpu_dx2.log 2>&1 ) & p=$!
while kill -0 $p 2>/dev/null; do grep -qE '^it +100 ' cpu_dx2.log && { pkill -P $p; kill $p; break; }; sleep 15; done
printf '%s\t%s\n' cpu_dx2 "$(grep -E '^it +(50|100) ' cpu_dx2.log | tr '\n' ' ')" >> bench.tsv
echo ALL_DONE >> $W/status.tsv
