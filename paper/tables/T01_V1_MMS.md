# T01 — V-1 MMS (3D laminar, Re = 100, tol 1e-9)


| scheme | n | L2 u | L2 w | L2 p | it |
|---|---|---|---|---|---|
| quick | 8 | 7.636e-03 | 1.758e-02 | 1.320e-02 | 160 |
| quick | 16 | 1.382e-03 | 3.564e-03 | 2.535e-03 | 273 |
| quick | 32 | 3.784e-04 | 8.367e-04 | 5.854e-04 | 687 |
| quick | 64 | 1.028e-04 | 2.104e-04 | 1.431e-04 | 1896 |
| tvd | 32 | 3.758e-04 | 1.058e-03 | 1.183e-03 | 688 |
| tvd | 64 | 8.206e-05 | 1.870e-04 | 2.572e-04 | 1898 |

Observed order p:

- quick 8→16: p(u)=2.47, p(w)=2.30, p(p)=2.38
- quick 16→32: p(u)=1.87, p(w)=2.09, p(p)=2.11
- quick 32→64: p(u)=1.88, p(w)=1.99, p(p)=2.03
- tvd 32→64: p(u)=2.20, p(w)=2.50, p(p)=2.20

Source: `results/01_V1_mms/mms_*.log`, `results/v08_vv_summary.md` (GPU, FP64, v0.8).
