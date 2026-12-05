# emc3d v0.8 — final V&V results (GPU, FP64; eps_mode=fix, Majumdar Rhie–Chow)

## V-1 MMS (Re=100, tol 1e-9)

| scheme | n | L2 u | L2 w | L2 p | it |
|---|---|---|---|---|---|
| quick | 8 | 7.636e-03 | 1.758e-02 | 1.320e-02 | 160 |
| quick | 16 | 1.382e-03 | 3.564e-03 | 2.535e-03 | 273 |
| quick | 32 | 3.784e-04 | 8.367e-04 | 5.854e-04 | 687 |
| quick | 64 | 1.028e-04 | 2.104e-04 | 1.431e-04 | 1896 |
| tvd | 32 | 3.758e-04 | 1.058e-03 | 1.183e-03 | 688 |
| tvd | 64 | 8.206e-05 | 1.870e-04 | 2.572e-04 | 1898 |

Observed order p:

- quick 8→16: p(u)=2.47, p(w)=2.30, p(p)=2.38
- quick 16→32: p(u)=1.87, p(w)=2.09, p(p)=2.11
- quick 32→64: p(u)=1.88, p(w)=1.99, p(p)=2.03
- tvd 32→64: p(u)=2.20, p(w)=2.50, p(p)=2.20

## V-2 Lid-driven cubic cavity (tol 1e-9)

| grid | Re | u_min | z(u_min) |
|---|---|---|---|
| 32³ | 100 | -0.2109 | 0.484 |
| 48³ | 400 | -0.2274 | 0.240 |
| 64³ | 1000 | -0.2651 | 0.133 |

## V-3 Channel (Re_b=7.5e4, tol 1e-9)

| nz | y+ | Cf | Dean | difference |
|---|---|---|---|---|
| 8 | 105.4 | 0.00415 | 0.00441 | -6.0 % |
| 16 | 53.1 | 0.00415 | 0.00441 | -6.0 % |
| 32 | 26.6 | 0.00414 | 0.00441 | -6.2 % |

## V-5 Scalar (cube b/8)

- balance 9.92e-10, negative cells 0, c_max 2875.0, ∫c dV 0.6421

## V-6 / Val-1 Cube θ=0 (tol 1e-6): reattachment length

| grid | cells | X_R/b |
|---|---|---|
| b/6 | 56144 | 2.2319 |
| b/8 | 103518 | 2.2526 |
| b/12 | 241056 | 2.2113 |
| b/16 | 441408 | 2.1621 |

b/8–b/12–b/16: monotonic=True, p=2.36, extrapolated 2.111, GCI_fine 2.9 % → **X_R/b = 2.16 ± 0.06** (Martinuzzi–Tropea 1.61)

*Note (December 2026): this three-grid estimate is superseded. The change between grids does not decrease (−0.041, −0.049), so the sequence is not in the asymptotic range; the paper and `paper/tables/T03_cube_V5_V6_V7_Val1a.md` report the conservative two-grid estimate (p = 2, F_s = 3): GCI = 8.8 %, X_R/b = 2.16 ± 0.19.*

## V-7 Invariance to wind direction (cube b/8, tol 1e-8; `results/06_V7_rotation/`)

- θ=90 (--swapxy) vs rotated θ=0: u,v,w,p ≤ 5e-7, k 8e-6, ε 1.5e-6
- θ=180 (--flipx) vs mirrored θ=0: u,v,w,p ≤ 2e-7, k 3.7e-6, ε 1.2e-6

## Demo: Tashkent 600×600 m, dx=4 (180×180×34 = 1 101 600 cells), RH inflow, tol 1e-6

| θ | it | flow time, s | scalar balance | c_max at ground | negative cells |
|---|---|---|---|---|---|
| 0° | 1558 | 548 | 1.0e-09 | 0.0645 | 0 |
| 45° | 2247 | 724 | 9.6e-10 | 0.0349 | 0 |
| 90° | 1586 | 555 | 9.9e-10 | 0.0307 | 0 |
| 135° | 1308 | 459 | 1.0e-09 | 0.1025 | 0 |
