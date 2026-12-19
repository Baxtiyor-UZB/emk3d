# T11 — Uncertainty of the district results (revision): pedestrian level z = 2 m, 0 < x, y < 600 m

Reference: dx = 4 m, standard k–ε, Sc_t = 0.7, θ = 45°, reference emission (c̄ = 27.11, c₉₅ = 149.3, c₉₉ = 353.6, c_max = 483.1 µg/m³, Ū = 1.443 m/s). Relative change of each quantity when one input is varied. The Sc_t runs restart from the converged flow of the reference run (`--init_from`); the control row shows that the restart itself does not change the result.

| source | variation (θ = 45°) | c̄ | c₉₅ | c₉₉ | c_max | Ū |
|---|---|---|---|---|---|---|
| discretisation | dx = 2 m vs 4 m | +1.7 % | -2.4 % | +13.8 % | +16.6 % | -0.1 % |
| turbulence model | Kato–Launder vs standard k–ε | +1.1 % | +1.8 % | +0.9 % | +0.5 % | +0.3 % |
| turbulent Schmidt number | Sc_t = 0.3 vs 0.7 | -39.9 % | -37.5 % | -43.5 % | -37.9 % | 0.0 % |
| (control: restart) | Sc_t = 0.7 restarted vs published run | 0.0 % | 0.0 % | 0.0 % | 0.0 % | 0.0 % |

## Central traffic scenario (T10), θ = 45°: Sc_t = 0.3 vs 0.7

| quantity | Sc_t = 0.7 | Sc_t = 0.3 | change |
|---|---|---|---|
| c_mean | 33.43 | 20.27 | -39.4 % |
| c_p95 | 193.37 | 113.15 | -41.5 % |
| c_p99 | 329.59 | 175.93 | -46.6 % |
| c_max | 424.43 | 245.34 | -42.2 % |
| dNO2_mean_Romberg1996_bg40 | 8.55 | 6.38 | -25.4 % |
| dNO2_mean_Baechlin2008_bg40 | 9.47 | 6.21 | -34.5 % |
| dNO2_mean_Romberg1996_bg80 | 6.12 | 4.47 | -27.0 % |
| dNO2_mean_Baechlin2008_bg80 | 8.42 | 5.31 | -36.9 % |

Scalar convergence of the Sc_t = 0.3 reference-emission run: the relative mass balance stopped at 4.9e-08 (criterion 1e-9 not met; see `scalar_info` in its summary.json). The central-scenario run with Sc_t = 0.3 reached -7.7e-10.

Source: `results/12_tashkent/pedestrian_z2.json` (`pedestrian_z2.py`), `results/14_traffic_scenarios/scenarios_sct.json` (`tash_scenarios.py`); runs `tash_dx4_th45_sct03`, `tash_dx4_th45_sct07r`, `ts_dx4_th45_sct03`, `ts_dx4_th45_sct07r`.
