# T08 — Tashkent 600 × 600 m, 8 wind directions (dx = 4 m, configuration D) + controls

dx = 4 m: 180 × 180 × 34 = 1.1 M cells; dx = 2 m: 340 × 340 × 54 = 6.2 M. Roads: M. Ulugbek, Temur Malik (ground-level line sources), q = 417 µg/(m s) per lane (**provisional**: 3000 veh/h × 0.5 g/km), 2032 source cells, 120 m queue ×3 at the intersection.

## Pedestrian level (z = 2 m, linear interpolation), 0 < x, y < 600 m

| run | θ | ground | model | it | flow, s | balance | c̄ | c₉₅ | c₉₉ | c_max | Ū |
|---|---|---|---|---|---|---|---|---|---|---|---|
| tash_dx2_th45 | 45° | rough | ske | 12000 | 8905 | 9.9e-10 | 27.58 | 145.7 | 402.3 | 563.1 | 1.442 |
| tash_dx4_th0 | 0° | rough | ske | 1375 | 549 | 1.9e-10 | 24.99 | 142.7 | 254.8 | 442.8 | 1.413 |
| tash_dx4_th135 | 135° | rough | ske | 1551 | 441 | 9.8e-10 | 31.58 | 169.8 | 309.7 | 425.3 | 1.280 |
| tash_dx4_th180 | 180° | rough | ske | 1403 | 401 | 9.6e-10 | 31.52 | 135.1 | 233.5 | 398.4 | 1.294 |
| tash_dx4_th225 | 225° | rough | ske | 8000 | 2328 | 9.7e-10 | 30.52 | 148.5 | 312.2 | 425.6 | 1.371 |
| tash_dx4_th225_cont | 225° | rough | ske | 6000 | 2192 | 9.7e-10 | 30.46 | 148.4 | 312.2 | 425.7 | 1.371 |
| tash_dx4_th270 | 270° | rough | ske | 4699 | 1361 | 9.9e-10 | 28.27 | 132.6 | 233.1 | 371.5 | 1.438 |
| tash_dx4_th315 | 315° | rough | ske | 1568 | 419 | 9.7e-10 | 25.37 | 122.6 | 303.9 | 387.8 | 1.283 |
| tash_dx4_th45 | 45° | rough | ske | 1995 | 714 | 9.8e-10 | 27.11 | 149.3 | 353.6 | 483.1 | 1.443 |
| tash_dx4_th45_kl | 45° | rough | kl | 1528 | 444 | 1.0e-09 | 27.41 | 152.0 | 357.0 | 485.6 | 1.448 |
| tash_dx4_th45_sct03 | 45° | rough | ske | 435 | 118 | 4.9e-08 | 16.29 | 93.3 | 199.6 | 300.0 | 1.443 |
| tash_dx4_th45_sct07r | 45° | rough | ske | 435 | 89 | 9.8e-10 | 27.12 | 149.3 | 353.6 | 483.1 | 1.443 |
| tash_dx4_th45_smooth | 45° | smooth | ske | 2247 | 805 | 9.9e-10 | 24.03 | 134.3 | 312.3 | 391.3 | 1.838 |
| tash_dx4_th90 | 90° | rough | ske | 1458 | 414 | 9.7e-10 | 31.36 | 150.6 | 332.0 | 510.7 | 1.453 |

c — µg/m³, Ū — m/s. Emission: q = 417 µg/(m s) per lane (provisional), intersection queue ×3.


**tash_dx2_th45 vs tash_dx4_th45:** c_mean +1.7 %, c_p95 -2.4 %, c_p99 +13.8 %, c_max +16.6 %, U_mean -0.1 %

**tash_dx4_th45_smooth vs tash_dx4_th45:** c_mean -11.4 %, c_p95 -10.0 %, c_p99 -11.7 %, c_max -19.0 %, U_mean +27.4 %

**tash_dx4_th45_kl vs tash_dx4_th45:** c_mean +1.1 %, c_p95 +1.8 %, c_p99 +0.9 %, c_max +0.5 %, U_mean +0.3 %

**tash_dx4_th225_cont vs tash_dx4_th225:** c_mean -0.2 %, c_p95 -0.1 %, c_p99 -0.0 %, c_max +0.0 %, U_mean +0.0 %

**tash_dx4_th45_sct07r vs tash_dx4_th45:** c_mean +0.0 %, c_p95 -0.0 %, c_p99 -0.0 %, c_max -0.0 %, U_mean +0.0 %

**tash_dx4_th45_sct03 vs tash_dx4_th45_sct07r:** c_mean -39.9 %, c_p95 -37.5 %, c_p99 -43.5 %, c_max -37.9 %, U_mean +0.0 %

## Grid check at z = 4 and 12 m (`gci_city.py`, θ = 45°)

| metric | z = 4 m: dx4 / dx2 | difference | z = 12 m: dx4 / dx2 | difference |
|---|---|---|---|---|
| U_mean | 1.657 / 1.695 | 2.3 % | 2.542 / 2.517 | 1.0 % |
| c_mean | 20.99 / 18.18 | 15.5 % | 6.255 / 6.069 | 3.1 % |
| plume_area | 1.447e+05 / 1.584e+05 | 8.6 % | 1.808e+05 / 1.765e+05 | 2.4 % |

`[TODO: comparison with actual traffic counts and the Uzhydromet NO₂ station]`
Source: `results/12_tashkent/` (pedestrian_z2.json — the same definition for all runs; the `pedestrian` entry of the older summary.json was taken at z = 1 m for dx = 2 — do not use it).
