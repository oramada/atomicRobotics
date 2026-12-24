# T010 a006 pre-registration: analysis-only comparison of F-A..F-D friction refinement runs

Frozen before execution. Analysis only: no new trajectories, no physics change,
no modification of any sealed attempt. Reads sealed outputs of T009 a002 (scheme
C uniform refinement g6, g7), T009 a010 (T009-C c_g3, c_g4), T010 a005 (F-B, F-C,
F-D full runs and index/decision), T010 a003 (corrected time-weighted RMS
utilities, copied as src/tw_rms.py, sha dfd4af8d...).

## Question

Did tightening the candidate friction rate limit (F-A 1.0 -> F-B 0.5 -> F-C 0.25
at g3, plus F-D g4 0.5) actually produce step-size independent results, how do
they compare with the two uniform-refinement references g6/g7, and what did it
cost? Distinguish (i) self-convergence inside the T009-C candidate method and
(ii) cross-method agreement with original scheme-C uniform refinement (g6, g7).
g7 is a provisional reference, NOT an exact solution.

## Time grids and state series

- Trajectory series: *_trajectory.csv accepted substep nodes (t, x, v, w, z),
  with t=0 prepended from *_nominal_states.csv row 0.
- Nominal grid (NOM): 65 times t_j = j*7.8125e-5, j=0..64, taken exactly from
  *_nominal_states.csv (exists for every run; f_d/C_g4 nominal grid is a superset
  so its 65 coinciding times are selected by exact match tol 1e-12).
- Fine grid (FINE): 1025 times equal to the g7 nominal times (step 4.8828125e-6).
  Every run is evaluated on FINE by componentwise piecewise-linear interpolation
  of its trajectory nodes. For g7 the nodes are exact FINE points.
- Interpolation bias is quantified separately by subsampling g7 on strides
  2,4,8,16,32 of FINE and measuring the plain RMS of linear interpolation error
  against exact g7 at FINE points (x, v, w, z; full and early windows).

## Metrics

Fields x, v, w, z. Spatial mean square over m=9 for x,v,w and m=3 for z.
Windows: FULL = [0, 0.005], EARLY = [0, 3.125e-4].
Per (pair, grid, field, window): plain RMS, corrected time-weighted RMS
(tw_rms.tw_rms_trap on the same grid; raises on empty/invalid input), max
absolute component difference and its time. Tolerances for descriptive
pass flags (unchanged from T008/T009): x 1e-5, v 1e-3, w 1e-2, z 1e-5.

## Comparisons (all on NOM and FINE)

vs references: F-A, F-B, F-C, F-D each vs g7; each vs g6 (secondary).
Self (lim_friction): F-A vs F-B, F-B vs F-C, F-A vs F-C.
Self (grid, same lim 0.5): F-B vs F-D.
Context: g6 vs g7; C_g4 vs F-A (same lim 1.0, g4 vs g3).

## Pre-registered verdict rules (FINE grid)

R_mag: for pairs F-B vs F-C and F-B vs F-D, for every field, FULL plain RMS,
FULL corrected TW RMS and EARLY plain RMS are all <= tolerance.
R_trend: for every field, FULL plain RMS(F-B,F-C) <= 0.6 * FULL plain
RMS(F-A,F-B); the 0.6 factor allows approximate halving with margin.
R_ref: for F-B vs g7, for every field, FULL plain RMS and EARLY plain RMS are
<= tolerance.

Verdict (three-valued, per candidate method):
- SELF_CONVERGED_AGREES_G7 if R_mag and R_trend and R_ref.
- SELF_CONVERGED_DISAGREES_G7 if R_mag and R_trend but not R_ref.
- NOT_CONVERGED otherwise.
A SELF_CONVERGED_* verdict does not turn g7 into an exact solution; official
historical pass flags of T008/T009 remain unchanged either way.

## Secondary analyses (descriptive)

- Final state difference at t=0.005 (exact endpoints) between selected pairs.
- Peaks: max particle speed, max spin (trajectory), max |wn| and max slip
  (wt_norm_stage over pairs, substeps), max |z|; value and time, in FULL and
  EARLY windows, per run.
- Contact events: every event row from *_events.json per run (type, pair, t_est,
  bracket width, depth).
- Per-pair dissipations D_cn, D_ct and contact/friction step counts from
  *_summary_core.json pair_totals.
- Near-zero slip cost: an accepted step is a contact step if min pair
  q_stage < 1; it is near-zero-slip (NZ) if the max over pairs of
  wt_norm_stage < 1e-4. Per F run report NZ count, fractions, D_ct inside NZ,
  max k_fr_stage inside NZ, and friction-screened rejections whose t_start
  matches an NZ step t_start (1e-15).
- Binding constraint per accepted step: grid-capped if k >= k_cell*(1-1e-9);
  friction-binding if k_fr_stage >= 0.99*lim_friction; else other. Counts per F
  run.
- Cost: substeps, solve calls, Newton iterations, failures, pre/post/friction
  rejections, splits, min/mean/median accepted k, max Newton residual, wall and
  process time, wall per simulated second, ratios vs F-A.

## Outputs

data/f_compare.csv, f_verdict.json, f_state_diff_final.csv, f_peaks.csv,
f_events.csv, f_pair_dissipation.csv, f_near_zero_slip.csv, f_cost.csv,
f_interp_bias.csv, f_summary.json, figures/*.svg, summary.md.

Failure policy: any missing/unreadable input or non-finite value stops the run
with non-zero exit; no partial silent pass.
