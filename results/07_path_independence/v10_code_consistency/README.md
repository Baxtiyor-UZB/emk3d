# Does the v0.10 code (merged v0.9 core) reproduce the earlier results? — 14.11.2026, GPU

The final AIJ and CODASC runs were made with the v0.9cc core, the cube V-6 runs with v0.8. Recomputation with the code in this repository:

| run | quantity | v0.10 | original result | relative difference |
|---|---|---|---|---|
| cube b/12, tol 1e-6 (original: v0.8) | X_R/b | 2.2113373 | 2.2113358 | 7·10⁻⁷ |
| cube b/8, tol 1e-6 (revision check, 19.12.2026, `cube_r8_check`; original: v0.8) | X_R/b | 2.252616466 (418 it) | 2.252616486 (417 it) | 9·10⁻⁹ |
| AIJ Case A, std b/8 (original: v0.9cc) | q(U), q(V), q(W), FAC2(k) | 0.688, 0.833, 0.785, 0.608 | identical | 0 |
| | X_R/b model | 3.1180939 | 3.1180937 | 4·10⁻⁸ |
| CODASC α = 90°, H/8, Sc_t 0.7 (original: v0.9cc) | FAC2 (A/B/total) | 1.00 / 0.957 / 0.979 | identical | 0 |
| | FB, NMSE, R, c̄⁺ model | −0.21501, 0.21748, 0.92752, 15.5345 | −0.21501, 0.21750, 0.92751, 15.5345 | ≤ 1·10⁻⁴ |

The differences are at the level of the iteration stopping criterion (tol 1e-6; 824 vs 807 iterations) and do not affect any number in the paper tables.
Script: `run_check.sh`.
