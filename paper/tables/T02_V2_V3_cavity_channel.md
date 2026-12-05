# T02 — V-2 lid-driven cubic cavity and V-3 channel (tol 1e-9)


| grid | Re | u_min | z(u_min) |
|---|---|---|---|
| 32³ | 100 | -0.2109 | 0.484 |
| 48³ | 400 | -0.2274 | 0.240 |
| 64³ | 1000 | -0.2651 | 0.133 |

Literature comparison and grid study: see below (v0.10).


| nz | y+ | Cf | Dean | difference |
|---|---|---|---|---|
| 8 | 105.4 | 0.00415 | 0.00441 | -6.0 % |
| 16 | 53.1 | 0.00415 | 0.00441 | -6.0 % |
| 32 | 26.6 | 0.00414 | 0.00441 | -6.2 % |

The deviation does not depend on the grid; first-cell u⁺ is within ≈1 % of the log law → model error (standard k–ε + wall functions).
Source: `results/02_V2_cavity/`, `results/03_V3_channel/`.

## V-2 grid study (v0.10; QUICK, uniform grid, tol 1e-9; extrema from a 3-point parabola)

| Re | n³ | it | GPU time, s | u_min | z(u_min) | w_min | w_max | u_min vs literature |
|---|---|---|---|---|---|---|---|---|
| 100 | 32 | 873 | 38 | -0.2113 | 0.471 | -0.2454 | 0.1496 | -1.9 % |
| 100 | 48 | 1793 | 60 | -0.2136 | 0.469 | -0.2477 | 0.1515 | -0.8 % |
| 100 | 64 | 3030 | 115 | -0.2144 | 0.469 | -0.2484 | 0.1522 | -0.4 % |
| 400 | 48 | 1500 | 50 | -0.2275 | 0.244 | -0.3677 | 0.1985 | -3.8 % |
| 400 | 64 | 2396 | 91 | -0.2315 | 0.241 | -0.3741 | 0.2027 | -2.1 % |
| 400 | 96 | 4775 | 366 | -0.2344 | 0.240 | -0.3783 | 0.2057 | -0.9 % |
| 1000 | 64 | 2769 | 105 | -0.2654 | 0.128 | -0.4142 | 0.2348 | -5.3 % |
| 1000 | 96 | 5225 | 393 | -0.2738 | 0.126 | -0.4259 | 0.2411 | -2.4 % |
| 1000 | 128 | 8229 | 1320 | -0.2767 | 0.125 | -0.4299 | 0.2435 | -1.3 % |

| Re | grids | p | Richardson u_min | GCI_fine | literature | extrapolation vs literature |
|---|---|---|---|---|---|---|
| 100 | 32–48–64 | 1.80 | -0.2157 | 0.75 % | -0.2154 (Peng et al. 2023; Wong & Baker 2002) | +0.1 % |
| 400 | 48–64–96 | 1.98 | -0.2367 | 1.25 % | -0.2365 (Peng et al. 2023 (−0.2349 Wong & Baker 2002)) | +0.1 % |
| 1000 | 64–96–128 | 2.03 | -0.2804 | 1.65 % | -0.2804 (Albensoeder & Kuhlmann 2005 (spectral)) | -0.0 % |

Literature values and their sources: `results/02_V2_cavity/REFERENCE_VALUES.md`.
