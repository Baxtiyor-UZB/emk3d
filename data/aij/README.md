# AIJ UWE benchmark — Case A (Zenodo, CC BY 4.0)

Downloaded on 13.11.2026 via the Zenodo API. Licence **CC BY 4.0** — redistribution is permitted with attribution.
Only Case A is included in this repository.

| Folder | Zenodo record | Contents |
|---|---|---|
| `caseA/` | doi:10.5281/zenodo.15050147 (record 15050148) | 1:1:2 building (b = 0.08 m, H = 2b), Re ≈ 24 000; `AF_caseA.csv` — approaching flow (z, U, rms, k); `RS-caseA.csv` — 186 points (x, y, z, U, V, W, rms, k); measurement-point layout `MP-*.png`; `LF-caseA.xls` — legacy AIJ format; `readme_caseA.md` — dataset description |

Citation (Case A, requested by the data authors): Meng, Y., Hibi, K. (1998) Turbulent measurements of the flow field around a
high-rise building. J. Wind Eng. (JAWE) 76, 55–64. Additional: Mochida et al. (2002) Wind & Structures 5(2–4), 227–244;
Tominaga et al. (2008) JWEIA 96, 1749–1761 (AIJ guidelines).

Coordinates (Case A): origin at the building centre, x — wind direction; measurements at y ≤ 0 (symmetry), z/b = 0.125–3.5.
Test script: `emc3d/tests/aij_caseA.py`.
