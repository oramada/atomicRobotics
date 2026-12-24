# T008 a008 - corrected Layer 2 analysis of frozen a005 runs + post-hoc exp5 grid4 diagnostic

## Status

- Analysis-only attempt reading the frozen raw trajectories of a005 read-only.
- a005 read-only manifest verification: `sha256sum -c SHA256SUMS.txt` rc 0,
  377/377 OK (`logs/a005_integrity_check.txt`); a005 manifest sha256
  `9b5800546a20dadfc03d5d950626fa29c23fb11b17bf1a1f2e7344c27d129f73`.
- Frozen analyzer (`src/analyze_layer2.py` sha256 `efc2a1b733f4c48c...`, derived
  from a005 analyzer `cae6e68b...` with the three preregistered corrections and
  the run_index path pointing to a005 data) exited 1 (`logs/analyze_stdout.txt`,
  `logs/analyze_stderr.txt` empty). Exit 1 reflects `all_layer2_pass=False`, not
  a crash.
- Flags (`data/analysis_summary.json`):
  all_runs_numeric_pass=True, symmetry_all_pass=True, coverage_all_pass=True,
  same_step_all_pass=True, two_particle_reference_all_pass=True,
  invariance_all_pass=True, convergence_all_pass=False, all_layer2_pass=False.
- Only failing gate: convergence for `exp5_friction_spin` (genuine, see below).
- Post-hoc diagnostic exp5 grid4 exited 0 (`logs/diag_stdout.txt`), status
  COMPLETED; explicitly not part of the preregistered gates.

## Corrections to the a005 analyzer (all gates unchanged)

1. Union-schema CSV writer: all columns retained for symmetry, coverage and
   invariance tables (a005 had blank cells for exp4 symmetry and per-check
   coverage columns).
2. exp4 symmetry entry-time check now computed per simultaneous contact epoch.
   Result: pair entries 2;2;2, 2 epochs, per-epoch spread 0.0 on all grids;
   side spread <= 9.82e-14, z spread <= 2.00e-13, COM pos <= 9.16e-17,
   COM vel <= 2.29e-15, all-3-contact steps 60/106/192. PASS.
3. Invariance baseline events and ledger truncated to t <= T_inv = 0.0025 s.
   All 6 permutations, pair-order-reverse and rigid-transform pass: max state
   differences dx <= 6.4e-16, dv <= 1.83e-13, dw <= 1.39e-12, dz <= 6.2e-15;
   max ledger relative difference 1.05e-12 (limit 1e-6), absolute 3.2e-16;
   3 events per run in window with equal keys and zero time difference. PASS.

## Corrected gate results (38 runs, raw data = a005 frozen runs)

- run numeric: 38/38 pass. Max Newton scaled residual 9.990e-13 (limit 1e-12),
  per-step normalized energy residual 3.642e-15, cumulative 1.266e-14
  (limit 1e-10), pair-work residual 2.910e-17, max k_omega 0.18990,
  max k_lambda 0.016917, momentum relative drift 1.017e-15, angular momentum
  relative drift 4.901e-17, max |z| 0.15506, min pair distance 0.045991.
- coverage: all checks pass (exp1 far pairs no events; exp3 pair01 entry
  0.028524 before pair12 0.07019-0.07021 with no pair02 contact events; exp4
  all3 contact 60/106/192; exp5 simultaneous 3 pairs, 3 friction pairs,
  max spin ~9.3-10.3; exp6 z spread 0.1444 and nonzero contact transitions;
  exp2 both pairs enter and exit equally; exp7 both pairs enter).
- symmetry: exp2 all errors at machine level; exp4 pass; exp7 mirror errors
  <= 3.7e-15 (x), 3.3e-13 (v), 0.0 (w), 3.2e-14 (z).
- same-step consistency with T006 two-particle solver at k=1e-5: pass for
  enter and drive_near (state differences 0.0, both accepted).
- two-particle reference vs T007 C runs: pass on all grids for enter and
  drive_near (max dx 2.3e-14, dv 6.3e-14, dw 1.7e-12, dz 4.6e-14, event
  counts equal 1/1 and 9/9).
- exp1 coverage: far pairs 02/12 min q ~8.95-9.02, zero contact/cutoff events.
- exp6 event counts: 7 entries + 7 exits, max simultaneous pairs 2, no cutoff
  crossings; Newton failure candidates 13/10/6, max attempted depth 8/4/3,
  accepted depth 8/4/3 (fixed `max_nf_depth_attempted` counter exercised and
  verified live).
- exp5 detailed events: 0 contact entries, 3 contact exits (initial overlap),
  0 cutoff entries, 1 cutoff exit; 3 simultaneous pairs, all three friction
  active; max spin 10.28/9.51/9.29.

## Single genuine failing gate: exp5_friction_spin convergence

Registered rule: D23_rms <= finest tolerance (x 1e-5, v 1e-3, w 1e-2, z 1e-5)
and D23 < D12 or D12 <= floor. At registered grids:

- x: D12 4.029e-6 -> D23 2.884e-6 pass
- v: D12 5.104e-3 -> D23 4.006e-3, rule (D23<D12) true but finest tolerance
  1e-3 FAIL
- w: D12 0.4881 -> D23 0.3685, FAIL (ratio 0.755, tolerance 1e-2)
- z: D12 6.616e-5 -> D23 6.944e-6 pass

All runs stayed within registered local screens (exp5 g3 max k_omega 0.04752
at limit 0.05, max k_lambda 0.004234 at limit 0.05); no Newton failure, core
fault, z clipping or nonfinite state occurred. The discrepancy is concentrated
in the initial strong-overlap spin/friction transient: max |dw| between g2
and g3 is 1.873 rad/s at t=3.125e-4, 1.435 at 6.25e-4, 0.727 at 1.25e-3,
0.0442 at 1.875e-3 and 0.0442 at the final time 0.005. The inner solver
conservative bounds analytic_bounds3 depend only on x and z; velocity-dependent
damping/regularized friction Jacobians are not represented in those screens.

### Post-hoc diagnostic grid4 (not a gate)

k=3.90625e-5 (half of grid3 step), lim_omega=lim_lambda=0.025,
lim_rel_motion=3.125e-4, T=0.005, same physics/initial state; COMPLETED,
128/128 cells, 213 substeps, 85 splits, wall 4.34 s, max_k_omega 0.02376,
max_k_lambda 0.002117, max Newton residual 9.967e-13, ledger identity gap
1.44e-13, same event counts (0/3 contact, 0/1 cutoff).

- D34: x rms 1.40e-7, v rms 6.331e-4, w rms 0.06629, z rms 1.31e-6.
- Ratios D34/D23: v 0.158, w 0.180 (after D23/D12 ~0.755). At grid4 the v
  difference is below 1e-3; w is still above 1e-2 (max |dw34| 0.4988 at
  t=3.125e-4 decaying below 0.005 after t~1.56e-3). Extrapolating the observed
  factor ~0.18 per halving, w would need roughly 2-3 more halvings to reach
  1e-2. The preregistered grid3 gate remains FAIL; no threshold changed.

## Files

`data/` corrected tables (gates_by_run.csv, convergence.csv, symmetry.csv,
coverage.csv, same_step_consistency.csv, two_particle_reference_compare.csv,
invariance.csv, cost_comparison.csv, events_by_run.csv, analysis_summary.json),
`data/diag_exp5_grid4_summary.json`, `data/diag_root/data/runs/diag_exp5_g4_*`
(diagnostic raw files), `logs/`, `code_snapshot/`, `data/code_hashes.json`
sha256 `7600c18423f57ef031cbc753e1261e53266ce4c6d9de535284bb8eea486e73dc`.
Ledger: E000271 (a008 freeze OBS), E000272 (run PLAN), E000273 (analysis OBS),
E000274 (diag OBS).
