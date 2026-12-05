# Tashkent NO₂ observation data — online sources (status as of 14.11.2026)

**Summary:** for any station in Tashkent there is **no** openly downloadable NO₂ time series and no published annual mean.
Uzhydromet measures NO₂ at ~13 manual (ПНЗ) and ≥ 7 automatic stations, but the public platform shows only the most recent day.
The most reliable published long-term statement: **in 2018–2022 the annual mean NO₂ in Tashkent exceeded the national annual
limit value (PDK, 40 µg/m³)** (Ministry of Ecology, National Report on the State of the Environment, 2023:
https://unece.org/sites/default/files/2024-02/uzbekistan-state-of-the-environment-en.pdf). In 2026 (first 9 months) NO₂ decreased (Uzhydromet information note).

## Sources

| source | content | download | licence |
|---|---|---|---|
| monitoring.meteo.uz (Uzhydromet) | map of 13 ПНЗ + 9 automatic stations; ПНЗ daily means (mg/m³, 07/13/19 h), automatic — hourly; daily "Ecological bulletin" (NO₂ at 7 automatic stations) | **no** (latest value only; no archive/API) | "All rights reserved"; credit Uzhydromet when used |
| aqicn.org (Yunusobod, Chilonzor, US Embassy) | Uzhydromet data converted to US-AQI; NO₂ often "n/a" | AQI only, with a token | terms: "may not be used in official comparison/reporting/analysis" — **not usable for the paper** |
| US Embassy monitor | PM2.5 only | — | — |
| Air Tashkent (OXUS-WS, 10 units) | PM, CO₂, meteorology; **no NO₂** | opendata.tashkent.uz | — |
| World Bank 2024 report on Tashkent air quality | PM2.5 only; no NO₂ | PDF | non-commercial, with attribution |
| Sentinel-5P TROPOMI | tropospheric column (pixel ~3.5 × 5.5 km) — regional context only | open | "Contains modified Copernicus Sentinel data" |

## NO₂ stations near the domain (41.350 N, 69.348 E) (Uzhydromet; coordinates located from landmarks, not confirmed)

| station | location | distance |
|---|---|---|
| ПНЗ №28 (manual) | Qibray district, "Limonchilik" | ≈ 1.3 km NNE (candidate for background; location to be confirmed) |
| ПНЗ №6 (manual) | Mirzo Ulugbek district, "CRAFERS" factory | ≈ 4 km SW |
| ПНЗ №19, №1 + automatic #64 | Yunusobod (TV tower; Uzhydromet observatory) | 5.3–5.6 km W |
| automatic #83, "Yangi O'zbekiston" (New Uzbekistan) park | Mirzo Ulugbek district | ≈ 8 km E (NO and NO₂) |

Example from the only publicly shown day (12.11.2026): ПНЗ №6 0.04 mg/m³ (40 µg/m³), №28 < 0.005 mg/m³ — a single day, not usable for comparison.
Note: on 14.11.2026 several automatic stations reported **negative** NO₂ — unverified data.

## Recommendation (for the paper)

1. **Official request to Uzhydromet** (uzhymet@meteo.uz): for ПНЗ №6, №28 and automatic #83, monthly/annual mean NO₂ (and NO) for 2023–2026,
   with quality flags. This is the only route to a genuine comparison.
2. For now, in the paper: convert the modelled pedestrian-level traffic NOx contribution (peak hour) to NO₂ (Romberg / Bächlin bounds,
   `EMISSIONS.md`) and present it as **qualitative consistency** with the published "annual mean > 40 µg/m³" — not a point-by-point validation.
3. TROPOMI for regional context only.
