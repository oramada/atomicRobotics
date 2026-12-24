# T008 a005 - Layer 2 formal three-particle scheme-C runs (attempt closed as FAILED for acceptance)

## Status

- Runner `src/run_layer2.py` (frozen hash in `data/code_hashes.json`) exited 0 after 8 min 38 s.
- 38/38 pre-registered runs COMPLETED, 0 FAILED (`data/run_index.csv`, `data/run_harness_summary.json`).
- Analyzer `src/analyze_layer2.py` exited 1. Flags in `data/analysis_summary.json`:
  all_runs_numeric_pass=True, coverage_all_pass=True, same_step_all_pass=True,
  two_particle_reference_all_pass=True, convergence_all_pass=False,
  symmetry_all_pass=False, invariance_all_pass=False, all_layer2_pass=False.
- This attempt is NOT accepted as final Layer 2 evidence because the frozen analyzer
  contains comparison and reporting defects (see "Analyzer defects" below). The raw
  trajectories are preserved and will be re-analyzed read-only by a new attempt with
  identical gates. In addition, exp5 shows a genuine non-convergence result that is
  independent of those analyzer defects.

## All-run numerical gates (all 38 runs pass)

From `data/gates_by_run.csv` (computed by the frozen analyzer from raw substep rows):

- max Newton scaled residual: 9.990e-13 (limit 1e-12)
- max per-step normalized energy residual: 3.642e-15 (limit 1e-10)
- max cumulative normalized energy residual: 1.266e-14 (limit 1e-10)
- max pair-work residual: 2.910e-17 (limit 1e-12)
- max k_omega: 0.18990 (grid1 limit 0.2, grid2 0.1, grid3 0.05)
- max k_lambda: 0.016917 (grid limits 0.2/0.1/0.05)
- max momentum relative drift: 1.017e-15 (limit 1e-6)
- max angular momentum relative drift: 4.901e-17 (limit 1e-6)
- max z_abs: 0.15506 (< 1)
- min inter-particle distance: 0.045991 (> core limit 0.035)
- max net stage force norm: 2.225e-16 (limit 1e-8)
- max net stage torque norm: 4.743e-16 (limit 1e-8)
- all runs status COMPLETED; zero z-clipping, zero core-separation faults, zero non-finite states.

## Layer 2 experiment summary (from raw runs; corrected reporting pending in next attempt)

- exp1 degenerate two-particle reference: `exp1_enter` 1 entry + 1 exit per grid;
  `exp1_drive_near` 9 entries + 9 exits per grid (total crossings 18), matching T007
  `C_enter`/`C_drive_near` counts. Third particle pair distances stay far (min q ~8.95).
  Same-step check against T006 two-particle solver at k=1e-5: accepted both, max state
  difference 0.0 for both cases (`same_step_consistency.csv`).
  Two-particle reference trajectory differences at final time: max dx <= 2.3e-14,
  max dv <= 6.4e-14, max dw <= 1.7e-12, max dz <= 4.7e-14; event counts equal.
- exp2 symmetric squeeze: max |x_B| 3.22e-15, max |v_B| 3.43e-13, mirror errors
  <= 3.22e-15 (x), 3.43e-13 (v), 0.0 (w), 3.49e-13 (z); equal 1 entry/1 exit for
  pairs 01 and 12, entry time match 0.0.
- exp3 sequential collision: 2 entries, 2 exits; pair 01 entry earlier than pair 12.
- exp4 equal-triangle contraction: side spread <= 9.8e-14, z spread <= 2.0e-13,
  COM position <= 9.2e-17, COM velocity <= 2.3e-15; all three pairs enter twice
  simultaneously (entry epoch spreads 0.0); all-3-contact steps 60/106/192.
- exp5 friction and spin: 0 entries, 3 exits (all pairs start in contact), 3
  simultaneous pairs contacted, spin norm present; convergence gate FAILS
  (see below); all per-run numerical gates pass.
- exp6 broadcast drive: 7 entries + 7 exits per grid; max simultaneous pairs 2;
  Newton failure candidates 13/10/6, max attempted depth 8/4/3, accepted depth
  8/4/3, zero unresolved failures; cutoff crossings 0; final z spread > 1e-3.
- exp7 near-simultaneous contact sensitivity: all three perturbations run 2 entries
  + 2 exits per grid; mirror relation passes with errors <= 3.7e-15 (x), 3.3e-13 (v),
  0.0 (w), 3.2e-14 (z); final x-velocity of particle B has opposite sign for the
  a_in and a_out perturbations (+2.786e-8 vs -2.786e-8 m/s), showing resolved
  physical sensitivity to the 1e-8 m perturbation.
- invariance runs (6 permutations, pair reverse, rigid transform): state agreement
  with baseline at matched times is at machine level (max dx ~6e-16, dv ~2e-13,
  dw ~1.4e-12, dz ~6e-15). All fail in the frozen analyzer only because its
  event/ledger baseline comparison uses the full T=0.005 baseline while invariance
  runs end at T_inv=0.0025 (baseline has one extra cutoff_exit event at 0.004955
  and extra ledger work after 0.0025). Recomputing the baseline ledger over
  t<=0.0025 gives difference <= 1.1e-12 relative, <= 5.4e-17 absolute; baseline
  events with t<=0.0025 match exactly (3 events, equal keys and times).
- Cost: `drive_near` wall ratio three-particle / T007 two-particle = 3.72 / 4.23 /
  3.35 on grids 1/2/3; substep counts identical (1581/2981/5784); solve counts
  identical; Newton iterations ratio ~1.00. `enter` wall ratio 4.15/4.00/3.68 with
  identical substep/solve counts. `exp6` needed Newton retries (max attempted depth
  8 on grid 1) due to contact changes under broadcast drive.

## Genuine convergence failure: exp5_friction_spin

Registered gate requires for every case: finest-grid RMS difference D23 <= floor
tolerance (x 1e-5, v 1e-3, w 1e-2, z 1e-5) and D23 < D12 or D12 <= floor. For
exp5_friction_spin (T=0.005, initial all three pairs overlapping, nonzero spin and
Coulomb-type friction with regularization epsilon=0.005):

- x: D12 4.029e-6, D23 2.884e-6, pass
- v: D12 5.104e-3, D23 4.006e-3, pass_x rule but FAIL finest tolerance 1e-3
- w: D12 0.4881, D23 0.3685, FAIL finest tolerance 1e-2 and slow decay ratio 0.755
- z: D12 6.616e-5, D23 6.944e-6, pass

Time-resolved differences show the discrepancy is concentrated in the first
~1.5e-3 s transient (max |dw| between grids 2 and 3 is 1.87 rad/s at t=3.125e-4,
decaying to 0.044 rad/s after t~1.8e-3; final-time w difference is 0.041 rad/s
for particle 0). All runs stayed inside the registered local screens (max k_omega
0.0475 on grid 3 at limit 0.05; max k_lambda 0.00423 at limit 0.05), so the
under-resolution of the spin/friction transient is not prevented by the
conservative omega_loc / lambda_loc screens. Note that `analytic_bounds3` depends
only on x and z (conservative Hessian and internal-response Hessian); the
velocity-dependent damping and regularized friction Jacobians are not part of
those bounds. This is an observed failure of the registered finest-grid tolerance
for exp5; gates were not relaxed.

## Analyzer defects in frozen analyze_layer2.py (fixed only in next attempt)

1. `write_csv_x` takes headers from the first row; `symmetry.csv` and `coverage.csv`
   mix rows with different keys, so exp4 symmetry metrics and coverage detail
   columns are blank in CSV (values were computed in memory). Pass/fail flags are
   unaffected.
2. `symmetry_analysis` exp4 entry check computes max-min over all contact_entry
   times (6 entries across two separate contact epochs ~0.0286 and ~0.0677) instead
   of matching the three pair entries within each simultaneous epoch. Correct
   per-epoch spread is 0.0 on all grids; other exp4 metrics pass by large margins.
3. `invariance_analysis` filters baseline nominal states to t<=T_inv but does not
   filter baseline events or recompute the baseline ledger over t<=T_inv; it
   compares against full-run events and ledger, causing spurious failures.
   Corrected comparisons pass at machine precision (see above).

## Files

Raw per-run outputs for all 38 runs under `data/runs/` (substeps, trajectory,
nominal_states, cells, rejected, events, newton_failures, splits, summary_core);
derived CSV/JSON in `data/`; logs in `logs/`; source snapshot in `code_snapshot/`.
Ledger references: E000254 (freeze), E000255 (run PLAN), E000256 (runs OBS),
E000257 (analysis OBS), E000258 (FAIL).
