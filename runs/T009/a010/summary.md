# T009 a010 Part 5 harness summary (runs only; analysis in a011)

Pre-registered in pre_registration.md (copied from a009 plus revision note;
only change from a009 is the corrected params key lookup B/C). Frozen code
hashes in data/code_hashes.json. All seven rows of data/part5_run_index.csv
COMPLETED with stderr empty.

Runs:
- T009-B window segment b_win_g7: grid-7 step/limits on [0, 0.0009375], 384
  substeps, 8.65 s, max k_omega 0.00297, max k_lambda 2.65e-4, no events.
- T009-B remainder b_g3_rest / b_g4_rest: base grid-3 / grid-4 scheme C from
  the exact window final state, 101 / 165 substeps, 3.09 / 3.77 s; combined
  rows 485 / 549 substeps, nominal rows 245 / 297, trajectory rows 485 / 549,
  wall 11.74 / 12.42 s, energy boundary jump 0.0 both.
- T009-C c_g3 / c_g4: 2836 / 2877 substeps, 2881 / 2922 solve calls, 5772 /
  5796 Newton iterations, 73.12 / 70.99 s, max k*Lambda_f 0.99970 on accepted
  steps, friction pre-rejects 2726 / 2703 and post-rejects 6 / 6, friction
  splits 2732 / 2709, pre-screen rejects 2727 / 2704, post 6 / 6, max Newton
  residual 9.65e-13 / 9.97e-13, min accepted k 9.54e-9, contact exits 3 and
  cutoff exit 1, ledger gap 1.7e-14 / 1.37e-13, delta E -3.0707e-4 both.

a009 run 1 failed before any trajectory with KeyError b (uppercase keys B/C
in params); preserved in a009 logs and manifest. No physics, threshold,
window, limit, tolerance or acceptance criterion changed between a009 and a010.
