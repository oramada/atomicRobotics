# T011 a005 pre-registration: exact rest equilibrium and perturbation stability

Task reference: T011 section 6 (Part 3). Companion mathematical derivation is
frozen in `equilibrium_analysis.md` (written before any simulation).
Original scheme C solver (`physicsN.py`, `engineN.py`) and material law are
unchanged from T010 a011. No particle is fixed, no velocity or internal state
is manually zeroed during motion, no internal state is reset, no spring or rod
is added, no damping or cohesion term is changed, and tetrahedron symmetry is
never restored by hand. All perturbations are initial-state perturbations only
(initial velocities and spins are zero at t=0 for every perturbation run; after
t=0 the free solver evolves everything).

## 1. Equilibrium candidate and static algebraic gates

Equilibrium candidate: TET(edge = 0.05 m) with symmetric coordinates
s*(1,1,1), s*(1,-1,-1), (-1,1,-1), (-1,-1,1) where s = 0.05/(2*sqrt(2))
(stored in `params/stab_params.json` as X0), z_i = 0 (r_i = h = 0.025 m),
q_ij = 1, v_i = w_i = 0, u = 0. Per-particle mass m and inertia I are those of
`physicsN.particle_mass` / `particle_inertia` (identical for all 4 particles).

Static checks (script `verify_static.py`, no time integration):
- For compositions 4S, 4D, 3S1D (p0=D), 1S3D (p0=S), 2S2D (p0,p1=S; p2,p3=D)
  compare `atomlab.material.internal` and solver stage/force helpers:
  max |force|, max |moment|, max |dz/dt|, max |z-grad| all <= 1e-15 (expected
  ~0 or 1e-17..1e-16); loss = 0.0; total pair potential vs -6*coh =
  -2.34375e-4 J relative error <= 1e-14.
- One-sided pair radial force vs uniform edge factor `1 + eps` with
  eps in [-1e-3, -1e-4, -1e-6, -1e-8, -1e-12, 0, 1e-12, 1e-8, 1e-6, 1e-4, 1e-3]:
  signed F_n = force_i dot n; verify F_n < 0 for eps < 0, F_n(0) == 0 (or
  <= 1e-15), F_n > 0 for 0 < eps <= 1e-3; finite-difference one-sided radial
  stiffness at eps = 1e-4 estimates k_left ~ 125 N/m and k_right ~ 1.5625 N/m
  within 1 percent (both computed and checked against analytic values).
- Directional ray stiffness along 6 orthonormal non-rigid modes (orthonormal
  complement to 3 translation and 3 infinitesimal rotation vectors in 12D
  position space) and along the breathing mode: computed separately on left
  (displacement -1e-7 m along mode) and right (+1e-7 m along mode) by projecting
  total force onto the mode direction; reported as one-sided directional
  stiffnesses (no single Hessian claimed across the kink).

## 2. Dynamic run matrix (original engineN, dissipation enabled, u=0 everywhere)

All dynamic runs have u_spec const 0.0 and gamma ones. Labels `a005_stab` or
`a005_stab_g3`. Grid dictionaries from `params/stab_params.json`.

Group 0 (grid independence of unperturbed equilibrium, T = 0.05 s, 3 runs):
- g0_off_g1 (G1), g0_off_g2 (G2), g0_off_g3 (G3).
- wall_est per run: 20 s (G1), 20 s (G2), 40 s (G3).
- Unperturbed dynamic equilibrium criterion (per grid): status COMPLETED and
  max over nominal nodes of shape RMS distance to exact equilibrium positions
  `d_eq_rms` <= 1e-9 m and max |z_i| <= 1e-10, W_drive == 0 (or <= 1e-20).

Group 1 (Stage A short-window perturbation matrix, T = 0.05 s, G2, 21 runs):
Base positions X0, outward radial unit vectors u_i = X0_i/||X0_i||.
Positional displacement magnitude delta = c*h for c in {1e-6, 1e-4, 1e-3}
(delta = 2.5e-8, 2.5e-6, 2.5e-5 m).
Types (IDs in parentheses) and amplitudes c:
- compression (c < 1 all inward): X_i = X0_i - delta*u_i, c in {1e-6,1e-4,1e-3} (3)
- stretch: X_i = X0_i + delta*u_i, 3 amplitudes (3)
- vertex_offset (particle 0 outward along u_0, others at X0): 3 amplitudes (3)
- asymmetric_spatial: X_i = X0_i + delta*E_i with E_i the frozen unit vectors
  in `params/stab_params.json` (key `asym_unit_vectors`), 3 amplitudes (3)
- z_uniform_pos: z_i = +c for all i, c in {1e-6,1e-4,1e-3} (3)
- z_uniform_neg: z_i = -c for all i, 3 values of c (3)
- z_vertex_pos: z_0 = +c, others 0, 3 values of c (3)
Total 21 runs at G2, T = 0.05 s. Prior wall_est 20 s each.

Group 2 (cross-checks, 6 runs):
- 4 G3 runs at T = 0.05 s: unperturbed off, compression c=1e-3, stretch c=1e-3,
  asymmetric_spatial c=1e-4 (labels a005_stab_g3).
- 2 G2 runs at T = 0.05 s on 4D material (all MAT_D): stretch c=1e-4 and
  z_uniform_pos c=1e-4 (to spot-check material independence of mechanical
  stability at q=1; derivative rates kappa/eta differ).

Group 3 (Stage B longer-window perturbation matrix, T = 0.3 s, G2, 22 slots in
strict priority order):
1. off_0.3s (unperturbed G2 control at T = 0.3 s; also serves as matched control
   for Group 3 comparisons).
2-8. For types in [compression, stretch, vertex_offset, asymmetric_spatial,
     z_uniform_pos, z_uniform_neg, z_vertex_pos] at c = 1e-4 (7 runs).
9-15. Same 7 types at c = 1e-3.
16-22. Same 7 types at c = 1e-6.

## 3. Frozen budget cap and stopping rule

Total cumulative harness wall budget cap B_dyn = 3600 s across Groups 0-3.
Index `data/stab_runs_index.csv` rewritten after every run.
- Group 0: launch run iff `W_cum + 2.0 * wall_est_g <= B_dyn` with
  wall_est_g = 20 s for G1/G2 and 40 s for G3.
- Group 1: let `m0` = mean measured harness wall of completed Group 0 runs
  (fallback 20 s if zero completed). Launch Group 1 run iff
  `W_cum + 2.0 * m0 <= B_dyn`.
- Group 2: `m1` = mean measured harness wall of completed Group 1 runs
  (fallback m0 if zero). Launch Group 2 run iff
  `W_cum + 2.5 * m1 <= B_dyn` (multiplier 2.5 applied uniformly for safety).
- Group 3: `mA` = mean measured harness wall of completed Group 1 (0.05 s)
  runs (fallback m0). Estimated 0.3 s run wall `estB = 7.2 * mA` (6x duration
  times 1.2 transient safety factor). Launch slot j iff
  `W_cum + estB <= B_dyn`.
- Unified budget-stop rule: the first time ANY slot fails its budget-gate
  inequality, the harness sets budget_stopped = True, does NOT launch that slot
  or any later slot in any group, and marks all unlaunched slots
  `NOT_RUN_BUDGET` in `data/stab_runs_index.csv`. This guarantees the committed
  budget never exceeds B_dyn and preserves the frozen priority order.
A run already launched is never killed for budget. Exit code 0 if the script
completes its loop (including budget-controlled skips); exit code 1 only if an
executed run returns status != COMPLETED. Uncovered long-window slots are
reported explicitly as UNOBSERVED long-horizon coverage, never interpolated.

## 4. Metrics (all on nominal nodes)

For each completed run compute at nominal times t:
- 6 center-to-center edges d_ij, q_ij = d_ij/(r_i+r_j), min q, max q, min d.
- 6 normalized edges d_ij/mean_d, mean edge, edge relative spread, V (signed
  det/6 with pair order (p0; p1,p2,p3)), A_base (area of triangle p1,p2,p3),
  H = 3V/A_base, scale = mean_d / mean_d(0).
- COM (arithmetic mean = mass COM), P = m sum v, L = sum(x_i x m v_i + I w_i),
  |P|, |L|, COM displacement norm from COM(0).
- z_i, r_i, mean z, per-particle W_drive and cumulative D_resp (from substeps),
  E_tot from nominal states (and D_cn, D_ct totals from substeps).
- Rigid-motion removal: center positions by COM; align centered positions to
  reference equilibrium X0 (and separately to matched unperturbed control of
  the same grid and T, using control row at identical time) by Kabsch optimal
  proper rotation (SVD). Compute:
  - `d_eq_rms(t)` = RMS over 4 particles of distance to aligned X0 (m).
  - `d_ctrl_rms(t)` = RMS distance to aligned matched control positions (m).
  - `z_rms(t)` = sqrt(mean_i z_i(t)^2) (equilibrium z = 0).
  - `y_rec(t)` = `d_eq_rms(t)` for position perturbations and unperturbed runs;
    `z_rms(t)` for z perturbations. Initial reference `y0 = y_rec(0)`.

## 5. Pre-registered five-category stability classification (per run)

Windows: early20 = t <= 0.2*T, late20 = t >= 0.8*T, last10 = t >= 0.9*T.
Peaks of `y_rec` on nominal nodes: strict interior local maxima
(y[i] >= y[i-1] and y[i] > y[i+1]) with t_i >= 0.05*T; `peak_ratio_med` =
median of successive peak height ratios (nan if fewer than 2 peaks).

Classification (applied in priority order, mutually exclusive labels):
- Unperturbed runs: `1_EXACT_STATIC` if max(d_eq_rms) <= 1e-9 m and
  max |z_i| <= 1e-10, else `5_STABILITY_NOT_ESTABLISHED`.
- Perturbed runs:
  - `5_STABILITY_NOT_ESTABLISHED` (growing, separating or irreversible) if
    final min pair q > 1.2, OR max(d_eq_rms) > 0.01 m (20 percent of 0.05 m edge),
    OR max(y_rec) > 5.0*y0.
  - else `3_ASYMPTOTIC_RECOVERY_CANDIDATE` if
    mean(y_rec[late20]) <= 0.2*y0 AND mean(y_rec[last10]) <= 1.05*mean(y_rec[late20])
    AND mean(d_eq_rms[late20]) <= max(2.0*y0, 1e-7). Reported strictly as a
    candidate within the observed finite window, not a proof of infinite-time
    convergence.
  - else `4_NEUTRAL_OR_SUSTAINED_OSCILLATION` if there are >= 2 peaks AND
    peak_ratio_med >= 0.90 AND mean(y_rec[late20]) >= 0.3*y0 AND
    max(y_rec) <= 3.0*y0.
  - else `2_BOUNDED_RESPONSE` (bounded within observed window, asymptotic
    recovery not established).
Also write `noise_caveat` flag = True when y0 < 10*max(d_eq_rms of matched
unperturbed control over window) (i.e. perturbation response amplitude is
close to unperturbed solver drift).

Outputs: `data/static_checks.csv`, `data/onesided_force.csv`,
`data/ray_stiffness.csv`, `data/static_summary.json`, `data/stab_runs_index.csv`,
`data/stab_timeseries.csv` (selected summary columns per nominal node for all
runs), `data/stab_classification.csv` (all scalar summary metrics and label
plus peak lists), `data/stab_summary.json`, and summary SVG plots under
`data/figures/` (equilibrium vs perturbed response envelopes, shape error and
z error vs time, COM/momentum drift, cross-grid comparisons).
