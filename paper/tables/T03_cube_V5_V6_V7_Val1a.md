# T03 — Surface-mounted cube: V-6 grid convergence, Val-1a, V-5 scalar, V-7 invariance

θ = 0, tol 1e-6, Martinuzzi & Tropea (1993): X_R/b = 1.61.

| grid | cells | X_R/b standard k–ε | it | GPU time, s | X_R/b Kato–Launder | it | GPU time, s |
|---|---|---|---|---|---|---|---|
| b/6 | 56,144 | 2.2319 | 287 | 59 | 2.217 | 290 | 59 |
| b/8 | 103,518 | 2.2526 | 417 | 116 | 2.249 | 420 | 99 |
| b/12 | 241,056 | 2.2113 | 751 | 198 | 2.288 | 766 | 194 |
| b/16 | 441,408 | 2.1621 | 1263 | 397 | 2.303 | 1284 | 457 |

Grid convergence: the change between successive grids does not decrease (b/8→b/12: -0.041; b/12→b/16: -0.049), so the sequence is not in the asymptotic range and the three-grid procedure of Celik et al. (2008) is not applicable. Conservative estimate from the two finest grids (p = 2, F_s = 3, r = 4/3; Roache 1994): GCI = 8.8 % → **X_R/b = 2.16 ± 0.19** (standard k–ε, +34 % above the measurement).
Kato–Launder: X_R/b grows with grid refinement (longer wake) — not monotonic, so no GCI is computed.

## V-5 scalar conservation (cube b/8, ground source)

- res = 8, theta = 0.0, cells = 103518, flow_iters = 423, scalar_time_s = 35.23187470436096, balance_rel = 9.921908850074601e-10, c_min = 0.0, c_max = 2875.029774231965, neg_cells = 0, c_sum_V = 0.6420581542769384

## V-7 Invariance to wind direction (cube b/8, tol 1e-8; `results/06_V7_rotation/`)

- θ=90 (--swapxy) vs rotated θ=0: u,v,w,p ≤ 5e-7, k 8e-6, ε 1.5e-6
- θ=180 (--flipx) vs mirrored θ=0: u,v,w,p ≤ 2e-7, k 3.7e-6, ε 1.2e-6

Source: `results/05_V6_cube_GCI/`, `results/08_Val1a_cube_KL/`, `results/04_V5_scalar/`, `results/06_V7_rotation/`.
