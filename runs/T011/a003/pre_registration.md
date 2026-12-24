# T011 a003 pre-registration: Q2 and Q5 early-spin refinement G4-G7

Task reference: T011 section 5 (Part 2). Objective: test whether T010 Q2 and Q5
early-window spin RMS insufficiency at the legacy tolerance 1e-2 is resolved by
uniform refinement under the original scheme C. Tolerances are NOT relaxed, no
initial condition or physical parameter is changed, and no failed run is deleted.

## 1. Inputs (read-only, sealed)

- Case definitions, physics, solver, common_solver: `params/params4p.json` copied
  unchanged from sealed T010 a011 (`params4p.json` sha256 starts 01e57338...).
  Q2 and Q5 keep T = 0.005 s, u_spec const 0.0, gamma ones, dissipation enabled,
  pair_order fwd, original initial positions/velocities/spins/z.
- Solver code: `physicsN.py` and `engineN.py` copied unchanged from sealed T010
  a011 (sha256 prefixes f25932a6 and 51a020ec). Original scheme C only (no
  friction-rate limiter).
- Grid definitions: `params/params_grids_g4_g7.json` (generated with exact
  rational denominators 2^8..2^11 of 0.01):
  - G4: k_max = 3.90625e-5, lim_omega = 0.025, lim_lambda = 0.025, lim_rel = 3.125e-4
  - G5: k_max = 1.953125e-5, lim_omega = 0.0125, lim_lambda = 0.0125, lim_rel = 1.5625e-4
  - G6: k_max = 9.765625e-6, lim_omega = 0.00625, lim_lambda = 0.00625, lim_rel = 7.8125e-5
  - G7: k_max = 4.8828125e-6, lim_omega = 0.003125, lim_lambda = 0.003125, lim_rel = 3.90625e-5
  All original local limits (640*k for omega/lambda, 8*k for relative motion)
  halve per grid level. G4 matches T010 a014 G4 exactly.

## 2. Run matrix and budget gate (frozen before any run)

Eight full 5 ms runs, executed sequentially in this exact order:
1. l3_Q2_g4 (G4 Q2)
2. l3_Q5_g4 (G4 Q5)
3. l3_Q2_g5 (G5 Q2)
4. l3_Q5_g5 (G5 Q5)
5. l3_Q2_g6 (G6 Q2)
6. l3_Q5_g6 (G6 Q5)
7. l3_Q2_g7 (G7 Q2)
8. l3_Q5_g7 (G7 Q5)

All runs write raw engine CSVs into `data/runs/` and per-run summary JSON. The
index `data/l3_runs_index.csv` is rewritten after every run so partial results
are preserved.

Full runs at G4 double as (a) prefix consistency checks against sealed T010
a014 G4 (`l2x_Q2_g4`, `l2x_Q5_g4` nominal states and first-0.3125 ms substeps;
also cross-check review_gpt_02 G4 early RMS values 0.02293385694 and
0.02486737498 for T010 G4 vs T010 G3? No: those numbers are G3-G4 pair values;
G4 self-check is exact trajectory equality vs T010 a014 G4 nominal states) and
(b) the G4 member of adjacent pair comparisons. Early window values of fresh
G4 runs must also agree with review_gpt_02 G4 substeps.

Expected substeps and wall per run (estimated from T010 G3->G4 measured
substeps 139->256 for Q2 and 163->272 for Q5, and T010 G4 wall 14.95 s / 12.95 s):
- G4: Q2 est 256 sub / 15 s; Q5 est 272 sub / 13 s
- G5: Q2 est 475 sub / 35 s; Q5 est 505 sub / 32 s
- G6: Q2 est 880 sub / 80 s; Q5 est 930 sub / 70 s
- G7: Q2 est 1630 sub / 170 s; Q5 est 1720 sub / 150 s
Prior total expectation: ~460 s wall (uncertainty range 250-1100 s).

Frozen budget gate (cap B = 1500 s cumulative harness wall of the 8 runs):
before launching run i, compute cumulative measured harness wall W_cum so far
and pre-registered `wall_est[i]` from the table above. Launch run i only if
`W_cum + 2.0 * wall_est[i] <= B`. Otherwise do NOT launch run i or any later
run; write index rows for unlaunched runs with status `NOT_RUN_BUDGET` and empty
run metrics, then finish cleanly (exit code 0 for budget-controlled stop; exit
code 1 if an executed run did not reach status COMPLETED). A run already started
is never killed for budget; its full 5 ms trajectory is kept. No Newton failure,
accuracy failure or fault causes rerun with relaxed settings.

## 3. Comparison metrics

For adjacent grid pairs P in {(G4,G5), (G5,G6), (G6,G7)} and cases {Q2, Q5}:
compare nominal states at exact common times (multiples of the coarser grid's
k_max inside the window, no interpolation; time mismatch > 1e-15 s raises an
error). Fields: x (12 comps), v (12), w (12), z (4). Windows:
- full: [0, 0.005] s
- early: [0, 3.125e-4] s (inclusive, t <= 3.125e-4 + 1e-15)

For each field and window compute and write to CSV:
- plain RMS (`tw_rms.plain_rms`, spatial mean over all scalar components)
- corrected time-weighted RMS (`tw_rms.tw_rms_trap` on common times, trapezoid
  over actual common intervals, duration-normalized)
- max absolute scalar component difference, time of first maximum, field index
- max Euclidean vector difference (per particle 3-vector norm; for z scalar abs),
  time of maximum, particle index
Legacy tolerances: x 1e-5, v 1e-3, w 1e-2, z 1e-5.

Also report per grid and pair: contact/cutoff event counts and event times in
full and early windows (and adjacent-pair max event-time difference for matched
event types/directions), cumulative W_drive, D_resp, D_contact_n, D_contact_t
at 5 ms and at 3.125e-4 (interpolated on cumulative ledger from substeps or
nearest accepted node - record exact method: last accepted substep with
t_end <= window end), peak |w| in full and early windows, Newton max residual.

## 4. Pre-registered acceptance and reference rule

Primary pair pass (pair P, case C): all 16 RMS checks pass, i.e. for each field
in {x, v, w, z} full plain RMS, full TW RMS, early plain RMS, early TW RMS are
each <= the legacy tolerance of that field. (Max component and max vector diffs
are reported alongside and must be reported even when primary passes.)

Trend check TREND_OK for two consecutive adjacent pairs P1, P2 leading to a
candidate finer grid:
- r_w = early_plain_RMS_w(P2) / early_plain_RMS_w(P1) < 1.0 (strict decrease;
  if denominator is 0, require numerator == 0)
- for every field f in {x, v, w, z}: ratio of early plain RMS P2/P1 <= 1.25
  (if P1 value is 0, require P2 value == 0).

Provisional numerical reference for case C:
- Candidate G6 is established iff pairs (G4,G5) and (G5,G6) both have primary
  pair pass and TREND_OK holds for those two pairs.
- Candidate G7 is established iff pairs (G5,G6) and (G6,G7) both have primary
  pair pass and TREND_OK holds for those two pairs.
- If both qualify, the finest (G7) is the provisional reference; if only G6
  qualifies, G6 is; otherwise status is `NO_PROVISIONAL_REFERENCE` and the
  case's early-spin accuracy is reported as NOT RESOLVED at the achieved budget.
- Per-case status is reported independently. High-spin pressure case Q5 not
  reaching a reference forbids claiming the four-particle system fully
  validated; Q2 may be reported only as a limited-scope result for its own
  case. No historical verdict (T008 all_layer2_pass=False, T010 INSUFFICIENT
  rows) is retroactively changed.

## 5. Output files and exit behavior

`data/l3_runs_index.csv`, `data/g4_prefix_check.csv`,
`data/refinement_metrics.csv`, `data/refinement_summary.csv` (pair-level
verdicts, ratios, trends), `data/event_dissipation_summary.csv`,
`data/reference_verdict.json`, SVG convergence curves in `data/figures/`,
`summary.md`. `run_refinement.py` and `analyze_refinement.py` write exclusive
(`x`) for CSV/JSON outputs except index which is rewritten for partial saving
(use fixed names, overwrite via standard write in fresh attempt directory).
