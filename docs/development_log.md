# Development log: excerpts cited by the tables

The path-independence study (paper Sec. "Path independence", Table IV; `paper/tables/T04_path_independence.md`) rests partly on
runs made with solver versions v0.7–v0.8, and `paper/tables/T09_performance.md` quotes one CPU timing of v0.4; the result
folders of those versions are not part of this repository. This file is an English
translation of the corresponding entries of the authors' development log (kept in Uzbek). Entries are labelled by their line
number in the original log (L68, L78, …), which is how the tables cite them. Dates are 2026.

All runs: cube in a boundary layer, grid b/8, wind direction θ = 0°, TVD convection, standard k–ε, unless stated otherwise.
`X_R/b` is the reattachment length behind the cube; Martinuzzi & Tropea (1993) measured 1.61.

---

**L68 — 9 Nov, v0.4 final test set (CPU code, before the GPU implementation).**
Lid-driven cavity, minimum of u on the vertical centreline and CPU wall time: 32³, Re = 100: −0.2108 (71 s); 48³, Re = 400:
−0.2273 (512 s); 64³, Re = 1000: −0.2651 (2521 s). Cited in `T09_performance.md` for the CPU time of the 64³ cavity.
These v0.4 values precede the corrections of L79 and L82; the cavity is laminar, so they affect only the timing comparison.

**L78 — 12 Nov, the discrete solution appeared not to be unique.**
CPU and GPU runs both converged to machine precision (continuity residual ≈ 3·10⁻¹⁵) but to two different solutions:
u 1.3 %, v 1.8 %, k 1.9 %, p 1.0 %, ∫c dV 0.8 % apart. The GPU solution was symmetric in y (4·10⁻⁷), the CPU solution was not
(6.6·10⁻⁴). Cross test: each solution, given to the other solver, has a residual of ≈ 10⁻¹² in the first iteration (so both are
genuine discrete solutions), leaves it after ≈ 10 iterations and arrives at the other one after ≈ 100 iterations. Which solution
is reached depends on the iteration map of the linear solver (ILU vs Jacobi). → resolved in L79.

**L79 — 12 Nov, bug found and fixed: `eps_mode="post"`.**
The apparent multiplicity was a bug. ε in the wall-adjacent cells was overwritten with ε_wall *after* the ε equation had been
solved, so the residual of the ε equation is not zero even in the steady state, and the converged solution depends on the accuracy
of the linear solver. Cube b/8, θ = 0, tolerance 10⁻⁸, GPU: linear-solver tolerance 0.2 / 0.05 / 0.01 / 0.001 →
X_R/b = 2.179 / 2.123 / 2.101 / 2.080 (CPU with ILU: 2.083). Upwind convection and a scalable wall function did not change this.
With `eps_mode="fix"` (wall-cell ε imposed as a Dirichlet row inside the linear system): linear-solver tolerance 0.2 / 0.05 / 0.001
on GPU and CPU all give X_R/b = 2.2478735 (8 identical digits). `"fix"` is the default from v0.7 on; all earlier k–ε results
were recomputed.

**L80 — 12 Nov, v0.7 GPU results with `eps_mode="fix"`.**
Channel (V-3, tolerance 10⁻⁹): C_f for nz = 8 / 16 / 32 is −6.0 / −6.0 / −6.2 % from Dean's correlation, y⁺ = 105 / 53 / 27, i.e.
independent of the grid (a model error of standard k–ε with wall functions). Cube θ = 0 (tolerance 10⁻⁶): X_R/b on b/6, b/8,
b/12 = 2.2303, 2.2479, 2.2051. Scalar test V-5: mass balance 9.8·10⁻¹⁰, no negative cells.

**L82 — 12 Nov, Rhie–Chow interpolation depended on the relaxation factor.**
Cube b/8: X_R/b = 2.2419 / 2.2479 / 2.2506 for α_u = 0.5 / 0.7 / 0.85. Majumdar's (1988) correction was added,
u_f += (1 − α_u)(u_f^old − ū^old) (`rc_relax_fix`, on by default) → X_R/b = 2.2526266 for all α_u (8 digits). The complete
verification and validation set was recomputed afterwards.

**L84 — 13 Nov, v0.8: assembly moved to the GPU as well.**
Cube b/8, tolerance 10⁻⁸: X_R/b = 2.25262654 (v0.7: 2.2526265, 8 digits).

**L85 — 13 Nov, V-7: invariance of the direction-adaptive boundary conditions.**
Cube b/8, tolerance 10⁻⁸: θ = 90° on the θ = 0 grid rotated by 90° (`--swapxy`) and θ = 180° on the mirrored grid (`--flipx`),
compared with the correspondingly rotated / mirrored θ = 0 fields. θ = 90°: u, v, w, p maximum relative difference
0.9–5·10⁻⁷, k 8·10⁻⁶, ε 1.5·10⁻⁶; θ = 180°: u, v, w, p 4·10⁻⁸–2·10⁻⁷, k 3.7·10⁻⁶, ε 1.2·10⁻⁶ (the level of the
convergence criterion). Results: `results/06_V7_rotation/`.

**L90 — 13 Nov, α_u check for the Tashkent district (dx = 4 m, θ = 45°, v0.8, smooth ground).**
Tolerance 10⁻⁶, α_u = 0.5 vs 0.3: maximum pointwise differences u 0.59 %, v 0.86 %, p 0.13 %, k 0.47 %, c 0.011 % (mean 6·10⁻⁵).
Tolerance 10⁻⁸: u 0.019 %, v 0.011 %, w 0.005 %, p 0.002 %, c 0.006 %, confirming an iteration error (reduced 30–80 times).
k still differs by 0.47 %, in 41 cells (difference > 10⁻⁴) at x ≈ 338–346 m, y ≈ 270–278 m, z = 2–6 m, in a corner pocket
enclosed by buildings (k = 0.136 vs 0.121). Both states are stable: they persist for 600 iterations, and the α_u = 0.3 state stays
at 0.1212 when iterated with α_u = 0.5, i.e. a locally non-unique discrete solution (y⁺ ≈ 2.7·10⁴, so not a wall-function
switch; probably the non-smoothness of upwinding max(F, 0) / the TVD limiter). Effect: U ≤ 0.02 %, c ≤ 0.006 %, orders of
magnitude below the grid error. Results: `results/07_path_independence/tol8_dx4_th45_au0*/`.
