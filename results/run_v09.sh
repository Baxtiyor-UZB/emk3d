#!/bin/bash
# Record of the published runs: paths refer to the authors' workstation ($HOME/emc3d_env, input CSV) and must be adapted.
# emc3d v0.9 — run queue (GPU, FP64). Usage:  bash results/run_v09.sh   (from the repository root; check the CSV path)
PY=${PY:-$HOME/emc3d_env/bin/python}; ROOT=$(cd "$(dirname "$0")/.." && pwd); T=$ROOT/emc3d/tests
CSV=${CSV:-$HOME/2-Q1/tashkent_600m.csv}
R=$ROOT/results/v09; mkdir -p $R; cd $R
export EMC3D_BACKEND=gpu OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
run(){ n=$1; shift; s=$(date +%s); timeout 86400 stdbuf -oL $PY "$@" > $n.log 2>&1; rc=$?; printf '%s\t%s\t%s\n' $n $rc $(( $(date +%s)-s )) >> status.tsv; }

# 1) V-4: ABL horizontal homogeneity in an empty domain (4 configurations) — fast
run abl_th0  $T/abl_homog.py --theta 0  --cfg ABCD --dxh 10 --out abl
run abl_th45 $T/abl_homog.py --theta 45 --cfg AD   --dxh 15 --out abl

# 2) Val-3: CODASC (3D, full along-canyon distribution) + quasi-2D check
for r in 8 16 32; do run codasc_q2d_r$r $T/codasc3d.py --res $r --quasi2d --tol 1e-7 --iters 8000; done
for r in 8 12 16; do run codasc_r${r}_ske $T/codasc3d.py --res $r --tol 1e-6 --iters 6000; done
run codasc_r16_kl      $T/codasc3d.py --res 16 --turb kl --tol 1e-6 --iters 6000
run codasc_r16_ske_s05 $T/codasc3d.py --res 16 --sct 0.5 --tol 1e-6 --iters 6000
run codasc_r16_ske_s03 $T/codasc3d.py --res 16 --sct 0.3 --tol 1e-6 --iters 6000
run codasc_r16_ske_I20 $T/codasc3d.py --res 16 --I 0.20 --tol 1e-6 --iters 6000 --out run_codasc_res16_ske_I20
run codasc_r24_ske     $T/codasc3d.py --res 24 --tol 1e-6 --iters 8000

# 3) Cube: Kato–Launder (X_R/b, compared with M–T 1.61)
for r in 8 12 16; do run cube_r${r}_kl $T/cube3d.py --res $r --theta 0 --tol 1e-6 --turb kl; done

# 4) Tashkent intersection: rough ground (z0) + traffic line sources (NOx), 8 wind directions, dx=4
#    Roads (axes determined from the geometry): M. Ulugbek (197,0)->(600,480); Temur Malik (600,208)->(133,600); intersection (466,320)
#    q = 417 µg/(m s)  (3000 veh/h x 0.5 g/km — PROVISIONAL, to be replaced by the result of a traffic count); queue 120 m, x3
ROADS="197,0,600,480,417,24;600,208,133,600,417,24"; Q="466,320,120,3"
C="--csv $CSV --inlet rh --z0 0.5 --tol 1e-6 --iters 8000 --dx 4"
for th in 0 45 90 135 180 225 270 315; do run tash_dx4_th$th $T/demo_city.py $C --theta $th --roads "$ROADS" --queue "$Q" --out tash_dx4_th$th; done
run tash_dx4_th45_kl     $T/demo_city.py $C --theta 45 --turb kl --roads "$ROADS" --queue "$Q" --out tash_dx4_th45_kl
run tash_dx4_th45_smooth $T/demo_city.py $C --theta 45 --ground smooth --no_top_shear --roads "$ROADS" --queue "$Q" --out tash_dx4_th45_smooth
run tash_dx2_th45        $T/demo_city.py --csv $CSV --inlet rh --z0 0.5 --tol 1e-6 --iters 12000 --dx 2 --alpha_u 0.3 --alpha_p 0.2 --theta 45 --roads "$ROADS" --queue "$Q" --out tash_dx2_th45
cat status.tsv
# Files to copy back from results/v09: *.log, */summary*.json, */*.png, */walls.csv, abl/*.csv, status.tsv (fields*.npz NOT needed)
