# T010 a005 summary: friction-limit refinement runs F-A..F-D (Stage 1B, section 4.2)

Status: COMPLETED. Harness exit code 0. Frozen code hashes verified before run
(FROZEN_HASHES_OK 8). Engine, physics, material parameters, exp5_friction_spin
initial condition, original scheme-C limits and Newton 1e-12 are unchanged from
T009 a010. Only the new pre/post-screen friction limit lim_friction differs
between groups, exactly as pre-registered.

## Phase 1 short window (T = 3.125e-4 s)

| run | label | grid | lim_friction | status | substeps | mean k | median k | max k_fr | wall s |
|---|---|---|---|---|---|---|---|---|---|
| f_a_s | F-A | g3 | 1.0 | COMPLETED | 890 | 3.511e-7 | 3.052e-7 | 0.9949 | 16.37 |
| f_b_s | F-B | g3 | 0.5 | COMPLETED | 1775 | 1.761e-7 | 1.526e-7 | 0.4992 | 33.32 |
| f_c_s | F-C | g3 | 0.25 | COMPLETED | 3548 | 8.808e-8 | 7.629e-8 | 0.2496 | 56.88 |
| f_d_s | F-D | g4 | 0.5 | COMPLETED | 1775 | 1.761e-7 | 1.526e-7 | 0.4992 | 30.20 |

Accepted step truly shrinks when lim_friction is tightened: substep count grows
890 -> 1775 -> 3548 (exactly 2x and 4x for 0.5 and 0.25 on g3), mean and median
accepted k halve and quarter. F-D (g4, lim 0.5) reproduces the same accepted step
statistics as F-B (g3, lim 0.5), consistent with the friction limit dominating
the contact phase rather than the nominal grid cap.

Prefix check: f_a_s vs sealed T009 a010 c_g3: 890/890 rows identical,
max_numeric_diff 0.0, match True. The sealed c_g3 trajectory is exactly the
F-A run.

Phase-2 gate: all conditions True (all completed, mean and median ordering,
friction limit respected with friction splits > 0, exact prefix, budget).
Projected full wall 383.7 s (overestimate; actual 397.3 s for F-B/F-C/F-D).
Phase 2 therefore executed as pre-registered.

## Phase 2 full runs (T = 0.005 s)

| run | label | grid | lim_friction | status | substeps | mean k | median k | min k | max k_fr | wall s | cpu s |
|---|---|---|---|---|---|---|---|---|---|---|---|
| f_b | F-B | g3 | 0.5 | COMPLETED | 5582 | 8.957e-7 | 3.052e-7 | 4.768e-9 | 0.4999 | 105.27 | 101.59 |
| f_c | F-C | g3 | 0.25 | COMPLETED | 11078 | 4.513e-7 | 1.526e-7 | 2.384e-9 | 0.2500 | 197.76 | 191.36 |
| f_d | F-D | g4 | 0.5 | COMPLETED | 5623 | 8.892e-7 | 3.052e-7 | 4.768e-9 | 0.4999 | 94.26 | 91.11 |

All three full runs: status COMPLETED, failure_reason empty, Newton scaled
residual max <= 9.993e-13 (< 1e-12), max_k_friction <= 1.0 (max 0.4999 / 0.2500 /
0.4999), contact_exits 3 and cutoff_exits 1 each. Total harness wall including
short runs 534.1 s.

Note: F-B and F-D (same lim_friction on different base grids) differ only
slightly (5582 vs 5623 substeps; mean k 8.957e-7 vs 8.892e-7), showing that the
g4 nominal cap is essentially never the active constraint once the friction limit
is 0.5.

## Files

data/runs/<rid>_{substeps,trajectory,nominal_states,cells,rejected}.csv,
_events.json, _splits.json, _newton_failures.json, _summary_core.json for the 7
runs; data/f_runs_index.csv (7 rows); data/phase_decision.json;
data/code_hashes.json; logs/run_stdout.txt; logs/run_stderr.txt (empty);
pre_registration.md; src/ snapshots; code_snapshot/.

Interpretation boundary: these runs only show that tightening the candidate
friction rate limit genuinely halves/quarters the accepted step. Accuracy,
convergence, dissipation and cost comparisons against g7 and between groups are
performed in the separate downstream analysis attempt (no conclusions here).
