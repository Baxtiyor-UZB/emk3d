# T04 — Independence of the converged solution from the iteration path (Sec. 3.6)

| test | case | result | source |
|---|---|---|---|
| ε in wall cells overwritten **after** the solve (old `eps_mode="post"`) | cube b/8, tol 1e-8, GPU; lin_tol 0.2 / 0.05 / 0.01 / 0.001 | X_R/b = 2.179 / 2.123 / 2.101 / 2.080 (CPU ILU 2.083) — **depends on the linear solver** | dev. log L79 (v0.7) |
| ε imposed **inside** the linear system (Dirichlet row, `eps_mode="fix"`) | same | X_R/b = 2.2478735 for every lin_tol, CPU and GPU | dev. log L79–L80 |
| Rhie–Chow **without the Majumdar correction** | cube b/8; α_u = 0.5 / 0.7 / 0.85 | X_R/b = 2.2419 / 2.2479 / 2.2506 | dev. log L82 |
| with the Majumdar (1988) correction | same | X_R/b = 2.2526266 for every α_u (8 digits) | dev. log L82 |
| v0.8 fully on GPU vs v0.7 | cube b/8, tol 1e-8 | 2.25262654 vs 2.2526265 | dev. log L84 |
| v0.9 (merged core) re-check | cube b/8, tol 1e-8, 666 it, 160 s | X_R/b = 2.25262654 | `results/07_path_independence/std_cube_r8_tol8/` |
| city, α_u 0.5 vs 0.3 | Tashkent dx = 4 m, θ = 45°, tol 1e-8 (v0.8, smooth ground) | u 0.019 %, v 0.011 %, w 0.005 %, p 0.002 %, c 0.006 % (max pointwise); k 0.47 % — two steady solutions in a 41-cell pocket enclosed by buildings | dev. log L90; `results/07_path_independence/tol8_dx4_th45_au0*/` |

Recommendation (paper): check every new solver path with ≥ 2 independent iteration maps and tolerances down to 1e-8.
The v0.7 result folders are not in the repository; those numbers come from the authors' development log, cited by line number
(English excerpts of the cited entries: `docs/development_log.md`).
