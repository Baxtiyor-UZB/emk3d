# CODASC — Val-3 data (not included; downloaded for the paper on 13.11.2026)

The measured CODASC data are **not** part of this repository. `download.sh` fetches them from KIT into this folder:

```bash
bash data/codasc/download.sh
```

Source: CODASC data base, Laboratory of Building- and Environmental Aerodynamics, IfH, Karlsruhe Institute of Technology (KIT).
Website: http://www.codasc.de → https://www.umweltaerodynamik.de/bilder-originale/CODA/CODASC.html
Terms (`Terms_and_Conditions.htm`): scientific, non-commercial use is permitted; citation in publications is mandatory
("CODASC data base, Laboratory of Building- and Environmental Aerodynamics, IfH, KIT", or "© CODASC, KIT" below a figure);
the data may not be redistributed in modified form.
Main references: Gromke & Ruck (2012) Boundary-Layer Meteorol., doi:10.1007/s10546-012-9703-z; Gromke (2011) Environ. Pollut. 159:2094;
Gromke et al. (2008) Atmos. Environ. (CFD comparison, α=90°, W/H=1); `literature/harmo15_H15-142.pdf` (description of CODASC).

## Files created by `download.sh`
- `data/<W/H>_<α>_0,0_000_<A|B>.txt` — tree-free cases: W/H = 1, 2; α = 0°, 45°, 90°. 700 points each:
  y/H ∈ [−5, 5] (along the canyon axis), z/H ∈ [0, 1], c⁺. The separator is a tab in some files and a comma in others (accept both when reading).
- `codasc_approaching_flow.csv` — approaching-flow profile (20 points, z = 0.005–0.52 m): u, σ_u, σ_v, σ_w, tke, intensities;
  extracted from `approaching_flow_wind_tunnel.htm`.
- `Terms_and_Conditions.htm` — CODASC terms of use.
- `drawings/` — geometry drawings and wind-tunnel schematic (sketch_01, 02, 03, 07, 08).
- `figures/` — created empty (for CODASC contour plots; the script does not download them).
- `literature/harmo15_H15-142.pdf` — CODASC paper.

`emc3d/tests/codasc3d_full.py --data data/codasc ...` reads `codasc_approaching_flow.csv` and `data/*.txt` from this folder.

## Experimental geometry (from the drawings)
- Two parallel blocks (A — leeward, B — windward wall at α=90°) of square cross-section: **W_A = W_B = H**,
  length **L = 10H**; street width **W = H** (or 2H). Model scale 1:150, mounted on a turntable.
- Approaching flow: power-law profile **α_p = 0.30** (sketch_01); table in `codasc_approaching_flow.csv`.
- Source: **4 line sources** emitting SF₆ at street level, parallel to the canyon axis. For W/H=1 at
  x/H = 0.236, 0.343, 0.657, 0.764 from wall A (pixel measurement on the drawing; ±0.16H, ±0.27H from the centre); for W/H=2 pairs starting 0.73H from A and
  0.85H from B.
- Normalisation: **c⁺ = c·u_H·H / Q_l** (Q_l — line-source strength, m²/s; u_H — velocity of the undisturbed flow at height H).
- Measurement: at x⁺ = 0.04167·x/H from the walls (H = 0.12 m gives 5 mm).
- Angle convention (CODASC): α = 90° — wind perpendicular to the street axis; 45° — oblique; 0° — parallel.
  At α=90° and 0° the measurements at symmetric positions are averaged.

## To be confirmed (from the literature; these numbers are not on the website)
- **H = 0.12 m** (consistent with x⁺ = 0.04167 → 5 mm; in the profile table, at z=0.12 m u ≈ 4.63 m/s, consistent with u_H ≈ 4.65 m/s in the literature).
- Length of the line sources (in sketch_01 the source strip appears slightly longer than the blocks; the literature gives ~1.42 m — to be checked).
- From Gromke & Ruck (2012) BLM: Re_H, magnitude of Q_l, positions of the points along the wall.

## Preliminary check (W/H=1, tree-free)
| file | mean c⁺ | max c⁺ |
|---|---|---|
| 1_90 A (leeward) | 19.7 | 42.6 |
| 1_90 B (windward) | 5.35 | 11.8 |
| 1_45 A | 18.4 | 46.5 |
| 1_45 B | 3.70 | 10.8 |
| 1_00 A = B | 7.10 | 32.0 |
