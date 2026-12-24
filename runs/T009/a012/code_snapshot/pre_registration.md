# T009 a012 Part 10 pre-registration: regression of T009-C candidate

Candidate: engine3_fric.py (identical scheme-C engine plus local dissipative
rate screen k * Lambda_f <= lim_friction = 1.0 at pre-screen and post-screen;
rejected candidates never commit). Threshold 1.0 was derived in a009/a010 from
the implicit midpoint amplification factor and was not fitted to any case.
This attempt validates the candidate on scenarios that did not participate in
parameter selection. No threshold, tolerance, material law or contact rule is
changed here.

## Scenarios (all read-only definitions from T008 a005 experiment_params.json)

1. exp2_symmetric_squeeze: symmetric collinear squeeze A -> B <- C, T = 0.08.
2. exp4_triangle_contraction: equilateral triangle radial contraction, T = 0.08.
3. exp6_broadcast_drive: heterogeneous common broadcast drive ramp-hold
   u_max 0.6, slew 6, kink 0.1, T = 0.2.
4. exp1_enter: two-particle degeneration (particle 2 distant and inert),
   T = 0.06. Original scheme-C baselines for scenarios 1-4 at grids g2, g3 are
   existing read-only T008 a005 runs at the same k_cell and limits.
5. R1_asym_friction_spin (new, pre-frozen, never used for tuning):
   T = 0.005, x = [[-0.024, 0.002, 0.001], [0.023, -0.004, 0.002],
   [0.001, 0.040, 0.008]], v = [[0.12, -0.04, 0.05], [-0.09, 0.11, -0.02],
   [0.03, -0.07, 0.13]], w = [[1.5, -0.8, 0.4], [-1.1, 1.9, 0.7],
   [0.6, 0.9, -1.7]], z = [0.015, -0.02, 0.03],
   c = [[0.5, 0.7, 1.1, 0.9], [0.45, 0.6, 0.9, 1.4], [0.55, 0.65, 1.8, 1.0]],
   gamma = [1.0, 0.75, 0.6], u = 0.11 const, dissipation enabled.
   Initial pair distances 0.047392 (q 0.94784), 0.046022 (q 0.92043),
   0.049558 (q 0.99116); all three pairs in contact, all above 1.4 h = 0.035.
   Grids: g3 (k 7.8125e-5, limits .05/.05/6.25e-4) and g4 (exact half:
   k 3.90625e-5, limits .025/.025/3.125e-4). Baseline scheme C and candidate
   are both run at g3 and g4 for R1.

Planned runs (10): candidate exp2 g3, exp4 g3, exp6 g2, exp6 g3, exp1 g2,
exp1 g3; R1 baseline g3, baseline g4, candidate g3, candidate g4.

## Pre-registered checks

A. Symmetry (all common nominal states of candidate runs):
   - exp2 mirror about x = 0 with particle 0 <-> 2: |x0 - M x2| <= 1e-9,
     |x1_x| <= 1e-9, |v0 - M v2| <= 1e-8, |v1_x| <= 1e-8,
     |w0 - (-M) w2| <= 1e-7, |w1_y|, |w1_z| <= 1e-7, |z0 - z2| <= 1e-9,
     where M = diag(-1, 1, 1). Same metrics computed for the read-only
     baseline g3 for comparison.
   - exp4 C3 symmetry about z: Rz(120 deg) x_i = x_{i+1}, Rz v_i = v_{i+1},
     Rz w_i = w_{i+1}, z_i = z_{i+1} (cyclic); max residual <= 1e-9 for x,
     <= 1e-8 for v, <= 1e-7 for w, <= 1e-9 for z; side-length equality
     <= 1e-9, centre-of-mass position <= 1e-10, centre-of-mass velocity
     <= 1e-9.
B. Two-particle degeneracy (exp1_enter candidate g3): distant particle 2
   displacement max <= 1e-10 m, |v2| <= 1e-12, |w2| <= 1e-12, z2 = 0; candidate
   g3 vs read-only baseline g3 dense RMS within finest tolerances x 1e-5,
   v 1e-3, w 1e-2, z 1e-5; candidate g2 vs g3 difference reported with the
   same tolerances.
C. Numerical health (every candidate run): status COMPLETED,
   n_newton_fail_candidates = 0, max_newton_scaled_resid <= 1e-12,
   |ledger_identity_gap| <= 1e-10, max_abs_R_disc_sub <= 1e-10,
   min_d_nodes >= 0.035, z_abs_max < 1.0; momentum and angular momentum drift
   reported with values compared to baseline.
D. No excessive computation in ordinary scenarios (exp2, exp4, exp6, exp1 at
   g3 vs read-only baseline g3): report substep ratio, solve-call ratio, wall
   ratio, max Newton residual; flag EXCESSIVE if substep_ratio > 2.0 or
   wall_ratio > 3.0. Expected caveat: exp2 and exp4 have identically zero
   tangential slip by symmetry, so the local bound uses the low-slip limit
   mu N / eps and may be conservative; any inflation is reported as measured.
E. Accuracy control in new friction scenarios:
   - exp6: candidate g2 vs g3 dense RMS within finest tolerances for x, v, w,
     z; candidate g3 vs baseline g3 dense RMS reported with tolerances.
   - R1: candidate g3 vs g4 dense RMS within finest tolerances for x, v, w, z;
     baseline g3 vs g4 dense RMS reported (expected to be larger, especially
     in early spin/velocity, as in exp5); candidate g3 vs baseline g3 and
     baseline g4 vs candidate g4 differences reported. Confirm friction and
     spin are genuinely active: max_spin > 1e-3, n_steps_all3_contact > 0,
     total D_contact_t > 0, contact exits > 0.

## Outputs

data/runs/* engine outputs for the 10 runs, data/regress_run_index.csv,
logs/run_stdout.txt, logs/run_stderr.txt. Analysis is a separate frozen
attempt (a013) writing comparison tables and a summary.
