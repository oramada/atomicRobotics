# T009 a013 Part 10 regression analysis pre-registration

Analysis only, reading read-only T008 a005 baselines (exp2, exp4, exp6,
exp1_enter nominal states, trajectories and summary_core at g2 and g3) and
a012 runs (candidate reg_exp* and R1 baseline/candidate). No new trajectory.
The pre-registered check thresholds are those of a012 (T008 symmetry gates,
finest tolerances x 1e-5, v 1e-3, w 1e-2, z 1e-5, health gates Newton residual
1e-12, ledger gap 1e-10, R_disc 1e-10, min d 0.035, |z| < 1, cost flags
substep ratio > 2.0 or wall ratio > 3.0). Note that the strict clause
"n_newton_fail_candidates = 0" in a012 is evaluated as written, and separately
compared with the read-only baseline failure counts because T008 exp6 itself
contains failed Newton candidates; both results are reported, neither is
hidden.

Metrics:
- symmetry residuals computed on every accepted substep state (trajectory
  CSV) for exp2 (mirror x, with axial-vector transform for spin) and exp4
  (C3 rotation about z with cyclic particle mapping, side equality, centre of
  mass position and velocity).
- two-particle degeneracy: distant particle displacement and residual v/w/z
  in candidate g2/g3; dense RMS differences cand g3 vs base g3 and cand
  g2 vs g3.
- numerical health from summary_core of the 10 a012 runs.
- cost ratios candidate vs read-only baseline at g3 for exp2, exp4, exp6,
  exp1_enter using stored wall_time_s and substep/solve counts.
- accuracy: dense RMS (all common nominal times) and early S1 (t <= 0.0003125)
  for exp6 (cand g2 vs g3, base g2 vs g3, cand g3 vs base g3), R1 (base g3 vs
  g4, cand g3 vs g4, cand g3 vs base g3, cand g4 vs base g4), and exp1.

Outputs: data/regress_symmetry.csv, regress_two_particle.csv, regress_health.csv,
regress_cost.csv, regress_accuracy.csv, regress_checks.csv, regress_summary.json,
four figures in data/figures/.
