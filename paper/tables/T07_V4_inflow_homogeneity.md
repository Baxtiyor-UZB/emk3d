# T07 — V-4 horizontal homogeneity of the inflow (empty domain)

L = 900 m, z₀ = 0.5 m, U(z_ref = 30 m) = 4.0 m/s, tol 1e-07; differences at 0.9L relative to the inlet.

| configuration | θ | it | max\|ΔU\| (z < 60 m) | max\|Δk\| | ΔU (z = 2 m) | Δk (z = 2 m) |
|---|---|---|---|---|---|---|
| A: smooth ground, symmetry top, σ_ε = 1.3 | 0° | 380 | 131.9 % | 74.9 % | +131.9 % | -74.9 % |
| B: rough ground (z₀) | 0° | 324 | 2.1 % | 9.6 % | +1.9 % | +6.3 % |
| C: B + top shear stress ρu*² | 0° | 290 | 1.7 % | 7.1 % | -0.3 % | +2.7 % |
| D: C + σ_ε = 1.167 | 0° | 310 | 2.7 % | 3.5 % | -1.9 % | -0.7 % |
| A: smooth ground, symmetry top, σ_ε = 1.3 | 45° | 348 | 146.9 % | 75.4 % | +146.9 % | -75.4 % |
| D: C + σ_ε = 1.167 | 45° | 318 | 2.8 % | 3.4 % | -2.0 % | -0.8 % |

Configuration D is used in the paper. Profile files: `results/11_V4_inflow_homogeneity/profile_*.csv`; figure: `paper/figures/F05_V4_profiles.png`.
