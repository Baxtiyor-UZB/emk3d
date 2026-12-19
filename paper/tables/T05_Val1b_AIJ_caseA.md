# T05 — AIJ Case A (1:1:2 building, 186 points)

Measured inflow U(z), k(z); ε = C_μ^{1/2} k dU/dz; data: Zenodo doi:10.5281/zenodo.15050147 (CC BY 4.0).

| model | d | cells | it | hit(U) | hit(V) | hit(W) | hit(|U|) | R(U) | R(W) | FAC2(k) | R(k) | k̄ model (measured 1.13) | X_R/b model |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| std | b/8 | 369,954 | 594 | 0.69 | 0.83 | 0.78 | 0.73 | 0.93 | 0.82 | 0.61 | 0.17 | 0.87 | 3.12 |
| std | b/12 | 880,880 | 1160 | 0.70 | 0.87 | 0.81 | 0.74 | 0.94 | 0.82 | 0.74 | 0.28 | 0.99 | 3.03 |
| std | b/16 | 1,723,930 | 1726 | 0.72 | 0.88 | 0.85 | 0.76 | 0.95 | 0.83 | 0.77 | 0.30 | 1.04 | 2.96 |
| kl | b/8 | 369,954 | 573 | 0.68 | 0.82 | 0.77 | 0.71 | 0.93 | 0.81 | 0.60 | 0.50 | 0.64 | 3.29 |
| kl | b/12 | 880,880 | 1147 | 0.67 | 0.82 | 0.76 | 0.73 | 0.94 | 0.80 | 0.71 | 0.68 | 0.71 | 3.43 |
| kl | b/16 | 1,723,930 | 1744 | 0.68 | 0.82 | 0.75 | 0.72 | 0.94 | 0.80 | 0.73 | 0.69 | 0.73 | 3.48 |

From the measurement points X_R/b ≈ 1.32 (y=0, z/b=0.125; points at x/b = 0.75, 1.25, 2.0 — sparse). Hit rate: |P−O| ≤ 0.225 m/s (0.05 U_H) or ≤ 0.25|O|.

Source: `results/09_Val1b_AIJ_caseA/` (per run: summary.json, fig_scatter.png, log); script `emc3d/tests/aij_caseA.py`.
