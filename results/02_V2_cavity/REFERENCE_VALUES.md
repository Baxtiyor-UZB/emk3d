# V-2 cubic cavity — reference values from the literature (14.11.2026)

Convention: unit cube, lid at z = 1 moving in +x with u = 1; u_min on the vertical centreline (0.5, 0.5, z);
w on the horizontal centreline (x, 0.5, 0.5). **T** — the source's own table (read from the PDF, minus signs checked against the page image);
**T2** — secondary (from the table of a citing paper; the original source is paywalled). No value was read from a graph.

## Re = 1000 (steady)

| source | method / grid | u_min | z | w_min / w_max | x | type |
|---|---|---|---|---|---|---|
| **Albensoeder & Kuhlmann 2005**, JCP 206:536 | Chebyshev collocation 96×96×64 | **−0.2804** | **0.1242** | −0.4350 / 0.2467 | 0.9096 / 0.1091 | T2 (Peng et al. 2023, Table IV) |
| A&K Table V (17 points) + cubic spline (our check, not for citation) | — | −0.2791 | 0.122 | −0.4346 / 0.2468 | 0.909 / 0.109 | `ak2005_spline.py` |
| Feldman & Gelfgat 2011, Comput. Fluids 46:218 | FV, 152³/200³ + Richardson | identical to A&K at the tabulated points (−0.2729 at z = 0.1016) | | | | T |
| Peng et al. 2023, Phys. Fluids 35:043104 | 4th-order compact, 65³ | −0.2790 | 0.125 | −0.4321 / 0.2451 | 0.906 / 0.109 | T |
| Wong & Baker 2002 | FEM 48³ | −0.2792 | 0.125 | | | T2 |
| Oueslati et al. 2011 | FV QUICK, 48³ non-uniform | −0.27447 | 0.1216 | −0.42946 | 0.9041 | T |
| Rahmati & Ashrafizaadeh 2009 | LBM 81³ | −0.2814 | — | −0.4275 / 0.2466 | — | T |

Caution: the citation "A&K u_min = −0.2729" (Ben Cheikh 2008) is the lowest tabulated *point* of the A&K table, not the extremum.
The Jiang et al. 1994 value at Re = 1000 is not usable (the authors state that they did not obtain a steady solution).

## Re = 400 and Re = 100 (no spectral benchmark found; different methods agree within ±1 %)

| Re | source | u_min | z | w_min / w_max | type |
|---|---|---|---|---|---|
| 400 | Peng et al. 2023 (65³) | −0.2365 | 0.234 | −0.3811 / 0.2078 | T |
| 400 | Wong & Baker 2002 | −0.2349 | 0.2509 | | T2 |
| 400 | PetIGA-MF (arXiv:1602.08727) | −0.23702 | 0.23885 | | T |
| 400 | Oueslati et al. 2011 (48³) | −0.22979 | 0.2243 | −0.37685 | T |
| 400 | Ku et al. 1987 (via Rahmati 2009; location not given) | −0.2416 | — | −0.3791 / 0.2081 | T2 (doubtful) |
| 100 | Peng et al. 2023 (49³) | −0.2154 | 0.479 | −0.2493 / 0.1529 | T |
| 100 | Wong & Baker 2002 | −0.2154 | 0.4592 | | T2 |
| 100 | PetIGA-MF | −0.21560 | 0.46923 | | T |
| 100 | Oueslati et al. 2011 (48³) | −0.21361 | 0.4770 | −0.24971 | T |

## Sources (URL)
- Peng et al. 2023: http://purl.org/net/epubs/manifestation/57924807/STFC-APV-2023-097.pdf
- Feldman & Gelfgat 2011: https://www.eng.tau.ac.il/~gelfgat/documents/Gelfgat_Ref53.pdf
- Oueslati et al. 2011: https://comptes-rendus.academie-sciences.fr/mecanique/item/10.1016/j.crme.2011.06.002.pdf
- PetIGA-MF: https://arxiv.org/pdf/1602.08727
- Rahmati & Ashrafizaadeh 2009: https://doi.org/10.36884/jafm.2.01.11858

Our grid study (same QUICK scheme, uniform grids, tol 1e-9, extremum located by a parabola): `runs/` and T02.
