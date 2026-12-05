# T06 — CODASC street canyon (W/H = 1), final set

Sources as in the drawing (0.23H from wall A, 0.35H from wall B → ±0.155H, ±0.27H from the centre), length 1.42 m; inflow: power law α_p = 0.30 + measured k(z); full domain; 700 points per wall; c⁺ = c u_H H / Q_l. α: 90° — perpendicular, 0° — parallel.

| run | W/H | α | d | Sc_t | cells | it | FAC2 (A/B/total) | FB (A/B/total) | NMSE total | R total | mean c⁺ (obs./model) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Y_a90_r8 | 1 | 90° | H/8 | 0.7 | 309,504 | 807 | 1.00/0.96/**0.98** | -0.14/-0.45/**-0.22** | 0.22 | 0.93 | 12.5/15.5 |
| Y_a90_r12 | 1 | 90° | H/12 | 0.7 | 796,016 | 1362 | 1.00/0.97/**0.98** | -0.17/-0.39/**-0.22** | 0.23 | 0.93 | 12.5/15.6 |
| a90_r16_srcext092 | 1 | 90° | H/16 | 0.7 | 1,560,320 | 2074 | 0.98/0.97/**0.98** | -0.25/-0.34/**-0.27** | 0.34 | 0.94 | 12.5/16.4 |
| Y_a90_r16_s05 | 1 | 90° | H/16 | 0.5 | 1,560,320 | 2073 | 0.99/0.97/**0.98** | -0.15/-0.17/**-0.15** | 0.22 | 0.95 | 12.5/14.6 |
| Y_a90_r16_s03 | 1 | 90° | H/16 | 0.3 | 1,560,320 | 2067 | 0.95/0.99/**0.97** | +0.01/+0.07/**+0.02** | 0.12 | 0.95 | 12.5/12.2 |
| Y_a45_r16 | 1 | 45° | H/16 | 0.7 | 1,628,160 | 1822 | 0.79/0.23/**0.51** | +0.12/+0.80/**+0.21** | 0.27 | 0.92 | 11.0/8.9 |
| Y_a45_r16_s03 | 1 | 45° | H/16 | 0.3 | 1,628,160 | 1815 | 0.64/0.39/**0.51** | +0.43/+0.66/**+0.47** | 0.46 | 0.90 | 11.0/6.8 |
| Y_a00_r16 | 1 | 0° | H/16 | 0.7 | 1,500,960 | 3000 | 0.46/0.46/**0.46** | +0.35/+0.35/**+0.35** | 0.30 | 0.93 | 7.8/5.5 |
| Y_a00_r16_s03 | 1 | 0° | H/16 | 0.3 | 1,500,960 | 3000 | 0.87/0.87/**0.87** | +0.16/+0.16/**+0.16** | 0.15 | 0.94 | 7.8/6.7 |

Criteria (Hanna & Chang 2012, urban): FAC2 ≥ 0.3 (project specification: ≥ 0.5), |FB| ≤ 0.67, NMSE ≤ 6.

## Sensitivity: set-up and grid (α = 90°, Sc_t = 0.7)

| run | grid | cells | FAC2 | FB | NMSE | mean c⁺ obs. / model | set-up |
|---|---|---|---|---|---|---|---|
| a90_r8 | H/8 | 309,504 | 0.90 | -0.14 | 0.24 | 12.5 / 14.4 | sources along the full canyon length |
| a90_r12 | H/12 | 796,016 | 0.92 | -0.14 | 0.26 | 12.5 / 14.4 | — |
| a90_r16 | H/16 | 1,560,320 | 0.92 | -0.20 | 0.36 | 12.5 / 15.3 | — |
| a90_r24_full | H/24 | 4,183,200 | 0.88 | -0.29 | 0.64 | 12.5 / 16.7 | — (4.2 M cells) |
| a90_r16_srcext092 | H/16 | 1,560,320 | 0.98 | -0.27 | 0.34 | 12.5 / 16.4 | **final**: sources 1.42 m long (0.92H from the canyon ends) |
| early res16 | H/16 | 717,360 | 0.74 | -0.61 | 1.25 | 12.5 / 23.4 | sources ±0.125H/±0.375H, inflow I = 10 % |
| early res16 I20 | H/16 | 717,360 | 0.86 | -0.48 | 0.97 | 12.5 / 20.3 | same, I = 20 % |

The α = 0° runs were stopped at 3000 iterations (the continuity residual levels off at ≈ 4·10⁻⁵; α_u = 0.3, α_p = 0.2).
Licence: the raw CODASC data (KIT) are not in the repository — see `data/codasc/README.md` and `download.sh`.
Source: `results/10_Val3_CODASC/` (Y_* — final set), figures `codasc_profiles_a{0,45,90}.png`.
