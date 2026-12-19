# T01 — V-1 MMS (3D laminar, Re = 100, tol 1e-9)

| scheme | n | L2 u | L2 w | L2 p | it |
|---|---|---|---|---|---|
| quick | 8 | 7.636e-03 | 1.758e-02 | 1.320e-02 | 160 |
| quick | 16 | 1.382e-03 | 3.564e-03 | 2.535e-03 | 273 |
| quick | 32 | 3.784e-04 | 8.367e-04 | 5.854e-04 | 687 |
| quick | 64 | 1.028e-04 | 2.104e-04 | 1.431e-04 | 1896 |
| tvd | 8 | 2.239e-02 | 4.211e-02 | 3.256e-02 | 131 |
| tvd | 16 | 2.759e-03 | 6.942e-03 | 5.574e-03 | 246 |
| tvd | 32 | 3.758e-04 | 1.058e-03 | 1.183e-03 | 688 |
| tvd | 64 | 8.206e-05 | 1.870e-04 | 2.572e-04 | 1898 |
| round | 8 | 1.523e-02 | 3.629e-02 | 2.418e-02 | 137 |
| round | 16 | 2.725e-03 | 7.427e-03 | 5.051e-03 | 248 |
| round | 32 | 4.721e-04 | 1.208e-03 | 1.146e-03 | 691 |
| round | 64 | 9.803e-05 | 2.161e-04 | 2.409e-04 | 1905 |

Observed order p:

- quick 8→16: p(u)=2.47, p(w)=2.30, p(p)=2.38
- quick 16→32: p(u)=1.87, p(w)=2.09, p(p)=2.11
- quick 32→64: p(u)=1.88, p(w)=1.99, p(p)=2.03
- tvd 8→16: p(u)=3.02, p(w)=2.60, p(p)=2.55
- tvd 16→32: p(u)=2.88, p(w)=2.71, p(p)=2.24
- tvd 32→64: p(u)=2.20, p(w)=2.50, p(p)=2.20
- round 8→16: p(u)=2.48, p(w)=2.29, p(p)=2.26
- round 16→32: p(u)=2.53, p(w)=2.62, p(p)=2.14
- round 32→64: p(u)=2.27, p(w)=2.48, p(p)=2.25

round = ROUND-A+ (Deng 2023, J. Comput. Phys. 481, 112052), added at revision 1.

Source: `results/01_V1_mms/mms_*.log`. QUICK n = 8–64 and TVD n = 32, 64: GPU, FP64, v0.8 (also in `results/v08_vv_summary.md`); TVD n = 8, 16 and ROUND-A+ n = 8–32: CPU, FP64; ROUND-A+ n = 64: GPU, FP64 (current code, revision 1). Reruns with the current code of TVD n = 32 (CPU) and n = 64 (GPU) reproduced the v0.8 errors to all printed digits (and, on the GPU, the iteration count).
