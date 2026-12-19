# Tashkent traffic scenario: NOx line sources (14.11.2026)

**From the author:** both roads have 8 lanes (4 per direction), with permanent congestion of ≥ 150–200 m at the intersection; no traffic counts are available.
Hence a **peak-hour** scenario: the queue is permanent ⇒ throughput = saturation flow × green fraction (s·g/C).
Markers: **[S]** — from a source; **[A]** — our assumption/estimate. Calculation: `emc3d/tools/emissions/lines.py` (output `emission_calc.txt`).

## Input data

| item | value | source |
|---|---|---|
| Traffic composition (Tashkent, 4+4-lane intersection) | passenger cars 95 %, buses 3 %, trucks 2 % [S] | Kutlimuratov & Mukhitdinov, Universum: tech. sci. 2022, 3(96), doi:10.32743/UniTech.2022.96.3.13265 |
| Fuel (private cars, national, 01.01.2022) | methane 65 %, petrol 24.4 %, propane 8.4 %, diesel 2.2 % [S] | Statistics Agency (via UzDaily) |
| Electric cars, Tashkent 01.07.2026 | 88 496 / 637 706 ≈ 13.9 % [S] | zamin.uz, spot.uz |
| Buses (Toshshahartranskhizmat, 12.2023) | diesel 672, methane 1020, electric 324 [S] | azernews (Kun.uz) |
| UzAuto domestic-market models (Spark, Nexia, Cobalt, Lacetti, Damas) | **Euro-2** certified; catalytic converter optional on the domestic market [S] | autostrada.uz (26.02.2024), iXBT (06.03.2025) |
| Saturation flow | 1600 / **1800** / 1900 veh/h/lane [S] (FHWA Signal Timing Manual) | ops.fhwa.dot.gov/publications/fhwahop08024 |
| Green fraction g/C | 0.40 / **0.45** / 0.50 [A] (2 phases, 90 s cycle) | — |
| Queue density | 120 / **131** / 150 veh/km/lane [A] (FHWA 7.6 m spacing) | — |
| Emission factors (NOx, as NO₂ equivalent, hot) | COPERT 5.10 speed functions [S] | EMEP/EEA Guidebook 2023 (2026 update), 1.A.3.b.i–iv, Appendix 4 |
| Idling emissions | light-duty petrol 3.5 g/h, heavy-duty diesel 34 g/h [S] | US EPA EPA420-F-08-025 |

## Result (peak hour), µg m⁻¹ s⁻¹

| | low | **central** | high |
|---|---|---|---|
| lane flow, veh/h | 640 | **810** | 950 |
| fleet-average EF, free flow (50/40/30 km/h), g/km | 0.189 | **0.431** | 0.760 |
| **q_f — free flow, 8 lanes (both directions)** | **270** | **780** | **1600** |
| queue: F·EF(v_queue) / density·idle, 4 inbound lanes | 331 / 220 | **653 / 611** | 1143 / 1101 |
| **q_n — 4 queued inbound lanes** | **275** | **630** | **1120** |
| queue length L, m | 150 | **200** (sensitivity 150, 250) | 250 |

NOx shares in the central scenario: methane buses 35 %, diesel buses 16 %, trucks 18 %, methane cars 19 %, petrol cars 7 % —
**buses ≈ 50 %**: a 15-minute on-site bus count would reduce the uncertainty the most.
Sensitivity: if 10 / 30 % of passenger cars have no catalytic converter, EF 0.431 → 0.519 / 0.694 g/km.
For a daily mean the free-flow emission can be multiplied by ≈ 0.42 (Universum: 55 000 veh/day, peak hour 5 500).

## Implementation in the model

`demo_city.py --basis 0,150,200,250 --combo ...`: R0, R1 — each road over its full width (28 m) with unit strength q_b = 1000;
Q* — queue segments on the inbound half-width only (right-hand traffic). Weights: R = q_f/q_b, Q = (q_n − q_f/2)/q_b.
The TVD limiter makes the scalar operator non-linear (superposition error ≤ 1 % in the pedestrian-level statistics, at the maximum),
so each scenario is computed with **a single direct solution** (`--combo`; check: c_combo = c to within 4·10⁻¹²).

## NOx → NO₂

Primary NO₂ fraction (f-NO₂, Guidebook Table 3-87, weighted by NOx mass): central 7.7–11.6 %, range ≈ 6–14 %.
Two bounding curves for mean values: NO₂ = A·NOx/(NOx + B) + C·NOx [µg/m³] — Romberg et al. (1996) A = 103, B = 130,
C = 0.005 (p ≈ 6 %); Bächlin & Bösinger (2008) A = 29, B = 35, C = 0.217 (p ≈ 16 %) (Düring et al., HARMO13 H13-079).
NOx is the total concentration (background + traffic contribution).
