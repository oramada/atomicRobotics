# T009 a003 summary: Part 2 early-phase observation (analysis-only)

Status: COMPLETED. Frozen code/params verified before run (E000308). Run command in E000309.
Exit code 0, stderr empty, stdout: EARLY_ANALYSIS_DONE figures=9 checks_reversals=4,
max_diff_before_first_count 10, min_reversal_delta_t 4.8828125e-06.
Inputs read-only: T008 a005 g1/g2 nominal states, T009 a002 g3-g7 runs and series_diffs.csv.
No solver run, no threshold or parameter changed.

## 1. Historical 17-point comparison reproduced
At pair 34 (g3 vs g4) the first non-zero sample t=3.125e-4 s contributes:
- v: 0.7571067408744773 of the 17-sample squared-difference sum (T008 value 0.757107)
- w: 0.7460909124817362 (T008 value 0.746091)
Matches T008 a008 and the independent review.
Pair 12 17-point RMS: v 5.104150891176285e-3, w 0.48814219933762587 (identical to a008).
Other pairs first-nonzero sample shares (v, w):
12: 0.25273 (at 9.375e-4), 0.28792; 23: 0.45534, 0.43442;
34: 0.75711, 0.74609; 45: 0.89265, 0.99185; 56: 0.09571 (at 9.375e-4), 0.01509 (at 1.875e-3);
67: 0.29537 (at 6.25e-4), 0.00390 (at 1.875e-3).
So the single-sample dominance in the original report is itself a coarse-grid, coarse-sampling
feature: on finer grids the 17-point maximum of the w difference moves to the first original
sample for all pairs 12-56 (at 3.125e-4 s), and to 1.875e-3 s only for 67.

## 2. Dense natural-common-time comparison (no interpolation)
Segment bounds: S1 0-3.125e-4 s, S2 3.125e-4-6.25e-4, S3 6.25e-4-1e-3, S4 1e-3-5e-3.
Time-weighted rms_tw integrates squared spatial mean difference in physical time.

Pair 34 (g3 vs g4), segment rms_tw / max_abs / sample share / time share:
- v: S1 3.127e-3 / 1.029e-2 @7.8125e-5 / 0.790 / 0.727; S2 1.679e-3 / 3.718e-3 / 0.163 / 0.210;
     S3 7.93e-4 / 1.744e-3 / 0.040 / 0.056; S4 8.55e-5 / 7.80e-4 / 0.007 / 0.007
- w: S1 0.3226 / 1.085 @7.8125e-5 / 0.780 / 0.718; S2 0.1764 / 0.4061 / 0.168 / 0.215;
     S3 0.0853 / 0.1921 / 0.043 / 0.060; S4 0.00921 / 0.0867 / 0.008 / 0.0075
- x: max in S4 (2.719e-7 @1.641e-3), S4 share 0.932
- z: max in S4 (2.083e-6 @2.812e-3), S4 share 0.798
Pair 45 (g4 vs g5), v/w: S1 time share 0.995 / 0.997, max 4.949e-3 and 0.4623 at 3.906e-5 s.
Pair 56 (g5 vs g6), v/w: S1 time share 0.998 / 0.9997, max 1.110e-3 and 0.1332 at 3.906e-5 s.
Pair 67 (g6 vs g7), v/w: S1 time share 0.990 / 0.9995, max 3.685e-4 and 0.03801 at 2.930e-5 s.
For pairs 34-67 the x and z maxima lie in S4 (position/stretch accumulate late), while the
v and w maxima move toward t=0 as grids are refined.

Early-maximum localization (from early_key_checks.csv):
- For 10 of 12 pair-field entries (v and w over 6 pairs) the global maximum |difference|
  occurs BEFORE the first original sample t=3.125e-4 s. Exceptions: pair 12 v (max at
  9.375e-4) and pair 12 w (max at 3.125e-4, at the first sample).
- Time share vs sample share of S1 for the finest pairs agree within 0.01-0.03, so the S1
  dominance is not a sample-count artifact.
- Single-original-sample (t=3.125e-4s) contribution to the dense sum: pair 34 v 0.08920 /
  w 0.08957; pair 45 v 0.001737 / w 0.001548; pair 56 v 1.09e-5 / w 2.64e-7; pair 67 v
  8.32e-5 / w 4.59e-8. Thus on refined grids the original first sample no longer dominates:
  the error is concentrated at earlier times inside S1.

## 3. g7 early dynamics at nominal nodes (recomputed from frozen formulas)
- Peak acceleration |a| = 2394.7 m/s^2, peak angular acceleration |alpha| = 1.1641e5 rad/s^2,
  both at t=0; max |w| = 9.2885 rad/s.
- Four spin component sign reversals at g7 nodes, each inside one accepted step of
  4.8828125e-6 s: particle 2 x between 4.883e-6 and 9.766e-6 (linear zero 5.236e-6);
  particle 0 y between 1.953e-5 and 2.441e-5 (2.233e-5); particle 0 x between 3.906e-5 and
  4.395e-5 (4.026e-5); particle 0 z between 6.592e-4 and 6.641e-4 (6.620e-4).
  Max per-step spin direction change 15.09 deg at 9.766e-6 s; max component |dw/dt| 9.896e4 rad/s^2.
- Slip regularization: slip |wt| falls below epsilon=0.005 first at 2.930e-5 s (pairs 01 and 12)
  and 6.836e-5 s (pair 02); linear epsilon down-crossings 2.672e-5, 2.887e-5, 6.545e-5 s.
  Minimum |wt|: pair 01 1.293e-5 at 1.147e-3 s, pair 02 5.66e-4 at 2.881e-4 s,
  pair 12 5.077e-4 at 8.789e-5 s. Max slip-vector rate is at t=0: 5931, 7063, 5429 s^-1
  (i.e. nominal step k times rate / epsilon = 5.79, 6.90, 5.30). Friction magnitude falls
  below 10 percent of initial at 7.32e-5, 4.59e-4, 1.71e-4 s and below 1 percent at
  3.96e-4, 1.66e-3, 1.67e-3 s. At t=2.441e-5 s pair 01 slip direction turns 73.4 deg in one
  nominal step (rate 1.50e7 deg/s); its torque direction turns at the same rate.
- Torque superposition: initial net torque norms are 0.01524, 0.01261, 0.01355 N m for
  particles 0,1,2 (max torque = at t=0). Net torque drops below 1 percent of its initial
  value at 1.641e-3 (p0), 1.626e-3 (p1), 8.30e-5 s (p2). Cancellation ratio 1-|net|/sum|pair|
  peaks at 0.482 (p0, 6.836e-5), 0.802 (p1, 1.665e-3), 0.968 (p2, 1.216e-3).
  Pair friction torques on the two particles of a pair are co-directed (couple plus lever-arm
  term), and their signs flip near 3.9e-5 s as pair 01 and 12 friction vanishes.
- Contact: all three pairs active (q<1) through S1-S3 (active fraction 1.000); contact exits
  at ~1.674 ms (02), 1.677 ms (12), 1.805 ms (01) in S4, active fraction in S4 0.20/0.17/0.17.
- Energy vs state g6-g7: max |dE_total| 6.913e-10 J at 5.469e-4 s (2.66e-7 of max |E|),
  but split components are much larger: max |dKE_trans| 3.721e-8 J and |dKE_spin| 3.764e-8 J
  both at 2.930e-5 s, compensated by potential/other terms (max |other| 6.99e-9 J).
  Max |dv| 4.14e-4 m/s and |dw| 0.0418 rad/s, both at 2.930e-5 s. Total energy agreement
  therefore hides early redistribution errors.

## 4. Substep and numerical activity by segment (grids 3-7)
g7: 1434 accepted substeps: S1 128 at k=2.441e-6, S2 128, S3 154, S4 1024 (median 4.883e-6,
min 2.38e-9). Every S1-S3 substep used k < k_cell (uniform half-step after pre-screen splits).
Pre-screen rejects (g7): 64/64/77/165 per segment; post-screen rejects 0; Newton failures 0;
event-switch splits 0/0/0/165 plus screen splits; command-kink splits 0/0/0; max Newton
residual 7.7e-13. Contacts active all three pairs in S1-S3; contact exits 0/0/0/3 and cutoff
exit 1 in S4; no contact entries in the whole run.
g3: S1 8 substeps (k=3.906e-5), S2 8, S3 10, S4 99 with 60 substeps below k_cell and ev_depth
10; same event sequence. Segment ledger shares: S1 absorbs the largest dissipation (D_resp
1.131e-4 J, D_contact_t 3.80e-6 J for g7) versus S2 9.21e-5, S3 6.79e-5, S4 2.90e-5; values
differ by <0.5 percent between g3 and g7 at segment level.

## 5. Figures (pure stdlib SVG, data/figures/)
fig1_w1z_grids_early.svg - particle 1 z spin, 0-0.2 ms, g4-g7 same axis
fig2_w2x_reversal_detail.svg - particle 2 x spin reversal, 0-50 us, g5-g7
fig3_max_dw_pairs_early.svg - max |dw| difference per pair, 0-0.5 ms, log scale
fig4_slip_speed_pairs.svg - |wt| per pair, 0-1 ms, log scale with epsilon line
fig5_pair_forces.svg - friction (solid) and normal load (dashed) per pair, 0-1 ms
fig6_angular_acceleration.svg - |alpha| per particle, 0-0.2 ms, log scale
fig7_torque_superposition.svg - net torque vs sum of |pair torque|, 0-0.2 ms, log scale
fig8_g7_step_sizes.svg - accepted step k vs time, g7, log scale with k_cell line
fig9_energy_component_diff.svg - |dE_total|, |dKE_trans|, |dKE_spin| g6-g7, 0-1 ms, log scale

## 6. Files
data/code_hashes.json, early_17point_samples.csv, early_17point_summary.csv,
early_segment_diffs.csv, early_key_checks.csv, g7_series.csv, g7_segment_dynamics.csv,
segment_ledger_by_grid.csv, segment_numerics_by_grid.csv, event_times_by_grid.csv,
energy_state_compare.csv, early_checks.json, figures/*.svg (9), logs/analyze_stdout.txt,
logs/analyze_stderr.txt, src/*, params/*, code_snapshot/*, pre_registration.md, summary.md.

## 7. Limits
Analysis only; no new numerical trajectory. g6/g7 differences are used as state-error proxy
because g7 is the provisional reference. The g7 local dynamics are evaluated at nominal nodes,
not inside substeps; within-step extrema are not resolved here. No claim is made about which
physical factor (friction, spin, overlap, multi-contact) causes the early discrepancy; that
requires the Part 3 diagnostic controls.
