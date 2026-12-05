# T09 — Computational performance (RTX 3090 24 GB, FP64, CuPy 14.2; CPU: i9-12900K, 8 threads)

## (a) Controlled benchmark — same v0.10 code (`EMC3D_BACKEND=cpu|gpu`), GPU running nothing else

| run | cells | GPU | CPU | speed-up |
|---|---|---|---|---|
| cube b/12, θ = 0, tol 1e-6 (full run) | 241,056 | 51 s (744 it) | 1008 s (578 it) | 19.9× |
| Tashkent dx = 4 m, θ = 45° (it 50–100) | 1 101 600 | 0.12 s/it | 9.66 s/it | 80× |
| Tashkent dx = 2 m, θ = 45° (it 50–100) | 6 242 400 | 1.36 s/it | 83.38 s/it | 61× |

Cube: X_R/b GPU 2.21134, CPU 2.21157 — equal to within the iteration error at tol 1e-6 (different linear solvers: GPU Jacobi-BiCGSTAB/AMG-CG, CPU ILU-BiCGSTAB/AMG-CG); at tol 1e-8 they agree to 7–8 digits (T04). Per iteration: GPU 0.068 s, CPU 1.74 s (26×).

City: mean time per iteration between iterations 50 and 100 (set-up time excluded). Scripts: `results/13_performance/run_bench*.sh`.

## (b) Production runs (GPU, often 2–4 runs at the same time — hence the longer times)

| run | cells | GPU time |
|---|---|---|
| cubic cavity 64³, Re = 1000 | 262 144 | 270 s (CPU v0.4: 2521 s, dev. log L68 in `docs/development_log.md`) |
| Tashkent dx = 4 m, θ = 45° | 1 101 600 | 714 s, 1995 it (0.36 s/it) |
| Tashkent dx = 2 m, θ = 45° | 6 242 400 | 2.5 h, 12000 it (0.74 s/it) |

GPU and CPU results agree to 7–14 digits (cavity u_min 13–14, cube X_R 7–8 digits; T04). Peak GPU memory at dx = 2 m ≈ 8–14 GB
(AMG Galerkin product; when memory runs out: retry / reuse of older coarse levels — preconditioner only, no effect on accuracy).
