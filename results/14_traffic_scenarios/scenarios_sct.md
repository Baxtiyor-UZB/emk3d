# Traffic scenarios — NOx, z = 2 m, peak hour (emissions: `EMISSIONS.md`)


## central

| run | θ | emission, g/s | c̄ | c₉₅ | c₉₉ | c_max | mean ΔNO₂ (background NOx 40/80; Romberg–Bächlin) | balance | negative |
|---|---|---|---|---|---|---|---|---|---|
| ts_dx4_th45 | 45° | 1.14 | 33.4 | 193 | 330 | 424 | 8.5–9.5; 6.1–8.4 | -1e-09 | 0 |
| ts_dx4_th45_sct03 | 45° | 1.14 | 20.3 | 113 | 176 | 245 | 6.2–6.4; 4.5–5.3 | -8e-10 | 0 |
| ts_dx4_th45_sct07r | 45° | 1.14 | 33.4 | 193 | 330 | 424 | 8.5–9.5; 6.1–8.4 | -1e-09 | 0 |

dx = 4 m, 3 directions: c̄ 20.3–33.4, c₉₅ 113–193 µg/m³

## central_L150

| run | θ | emission, g/s | c̄ | c₉₅ | c₉₉ | c_max | mean ΔNO₂ (background NOx 40/80; Romberg–Bächlin) | balance | negative |
|---|---|---|---|---|---|---|---|---|---|
| ts_dx4_th45 | 45° | 1.10 | 32.3 | 186 | 326 | 417 | 8.4–9.2; 6.0–8.2 | -1e-09 | 0 |

dx = 4 m, 1 directions: c̄ 32.3–32.3, c₉₅ 186–186 µg/m³

## central_L250

| run | θ | emission, g/s | c̄ | c₉₅ | c₉₉ | c_max | mean ΔNO₂ (background NOx 40/80; Romberg–Bächlin) | balance | negative |
|---|---|---|---|---|---|---|---|---|---|
| ts_dx4_th45 | 45° | 1.16 | 34.4 | 201 | 332 | 430 | 8.7–9.7; 6.3–8.7 | 1e-09 | 0 |

dx = 4 m, 1 directions: c̄ 34.4–34.4, c₉₅ 201–201 µg/m³

## low

| run | θ | emission, g/s | c̄ | c₉₅ | c₉₉ | c_max | mean ΔNO₂ (background NOx 40/80; Romberg–Bächlin) | balance | negative |
|---|---|---|---|---|---|---|---|---|---|
| ts_dx4_th45 | 45° | 0.41 | 12.2 | 68 | 127 | 166 | 3.9–4.2; 2.9–3.3 | -1e-09 | 0 |

dx = 4 m, 1 directions: c̄ 12.2–12.2, c₉₅ 68–68 µg/m³

## high

| run | θ | emission, g/s | c̄ | c₉₅ | c₉₉ | c_max | mean ΔNO₂ (background NOx 40/80; Romberg–Bächlin) | balance | negative |
|---|---|---|---|---|---|---|---|---|---|
| ts_dx4_th45 | 45° | 2.24 | 66.1 | 384 | 642 | 807 | 12.5–17.3; 9.2–16.0 | 1e-09 | 0 |

dx = 4 m, 1 directions: c̄ 66.1–66.1, c₉₅ 384–384 µg/m³

NOx background (40, 80 µg/m³) — **assumed** (no background measurement for Tashkent; see NO2_SOURCES.md).

Scenario identifiers in the field files and `run_scenarios.sh`: central = `markaziy`, low = `past`, high = `yuqori`.
