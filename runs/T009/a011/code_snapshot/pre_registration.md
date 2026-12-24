# T009 a011 Part 5/9 analysis pre-registration

Purpose: compute the pre-registered accuracy and cost comparison of T009-A
(uniform scheme-C refinement, read-only a002 runs g3-g7), T009-B (diagnostic
early-window refinement, read-only a010 combined runs) and T009-C
(friction/spin-aware adaptive candidate, read-only a010 runs c_g3 and c_g4)
against the provisional grid-7 reference (a002 p1_exp5_g7), and write tables
and figures. Analysis only; no new trajectory is run and no frozen input is
modified.

Inputs (read-only): runs/T009/a002 (p1_params.json, p1_exp5_g3..g7 outputs),
runs/T009/a010 (part5_run_index.csv, b_win_g7 and b_g*_rest outputs,
c_g3/c_g4 outputs). Local copies of part5_params.json and p1_params.json are
stored under params/ only for hashing and provenance.

Metrics (unchanged from a004/a010):
- dense RMS: RMS over all common nominal-state times of the run and the
  reference (natural alignment by exact time match within 1e-11 s, no
  interpolation), all particles and components.
- early S1 RMS: same restricted to t <= 0.0003125 s.
- historical 17-point RMS: restricted to common times of the 17-point set.
- time-weighted dense RMS reported as rms_tw for reference.
- adjacent self-convergence: g3-g4, g4-g5, g5-g6, g6-g7 for T009-A,
  b_g3_combined vs b_g4_combined for T009-B, c_g3 vs c_g4 for T009-C.
Tolerances x 1e-5, v 1e-3, w 1e-2, z 1e-5. Primary acceptance of a strategy
run: both dense and early S1 RMS within tolerance for all four fields.
Cost columns come from summary_core.json of each run (or summed segments for
T009-B): substeps, splits, Newton calls and iterations, pre/post/friction
screen counters, depths, minimum accepted k, wall/process time, per-simulated-
second wall time, events, energy endpoint change, boundary jump, ledger gap,
momentum and angular momentum drift. Note the engine field
n_newton_iters_accepted is always zero in this engine family (counter not
populated); sum_newton_iters and n_newton_iters_all are used instead.

Outputs: data/p5_accuracy_long.csv, data/p5_accuracy_summary.csv,
data/p5_cost.csv, data/p5_energy_terms.csv, data/p5_event_times.csv,
data/p5_summary.json, four SVG figures in data/figures/ (spatial RMS of
x, v, w, z differences vs g7 over time).
