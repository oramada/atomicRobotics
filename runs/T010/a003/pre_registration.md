# T010 a001 pre-registration: corrected time-weighted RMS (Stage 1A, correction only)

Task T010 stage 1, section 3. Written before running the correction analysis.
This attempt is analysis-only. All T009 directories and T008 a005 are read-only.

## Scope

T009 a011 `src/analyze_part5.py` (lines 102-110) passed the spatial mean squared
difference s(t) = (1/m) sum_j D_j(t)^2 into `interp_exact_sq`, which squares its
argument again, so the reported `rms_tw` values were sqrt of a double-squared
integrand. This attempt implements an independent correct time-weighted RMS,
unit-tests it, reproduces the independent review targets, and recomputes every
affected time-weighted statistic. Ordinary RMS, historical 17-point statistics
and all historical verdicts (T008 all_layer2_pass=False and every T009 conclusion)
are preserved unchanged.

## Correct definition (frozen)

E_tw = sqrt( (1/(t_N - t_0)) * integral_{t_0}^{t_N} s(t) dt ),
s(t) = (1/m) sum_{j=1..m} (y_j^a(t) - y_j^b(t))^2.

- Spatial components m: 9 for x, v, w (3 particles x 3 coordinates); 3 for z.
- Sampling instants: the natural common nominal time grid of the two compared
  trajectories (matching tolerance 1e-11 s, identical to T009 a011 align); no
  interpolation and no change of either trajectory's time sequence.
- Quadrature: trapezoid over the actual common time intervals,
  integral = sum_k 0.5*(s_k + s_{k+1})*(t_{k+1} - t_k); endpoint weights are half
  of the adjacent interval; interior weights are half-sum of neighbouring
  intervals. This equals the T009 a002 endpoint-half trapezoid convention on
  uniform grids and generalises to non-uniform grids.
- Normalisation: divide by T = t_last - t_first (not by sample count).
- Early window: samples with t <= 0.0003125 s, T = t_last - t_first of that window.
- Historical 17-point statistics: unchanged (plain RMS on matched 17 times).

## Invalid-input policy

Empty sample, single distinct time, non-finite value, or conflicting duplicate
time stamps raise ValueError. The function never returns 0.0 as a pass for an
invalid sample. Consistent duplicate time rows are merged; sorting by time is
applied first.

## Unit tests (frozen expected values)

1. constant 3-component vector [0.3,-0.4,0] on non-uniform times -> sqrt(0.25/3)=0.5/sqrt(3)
2. zero difference -> 0.0
3. D=t on t=[0,1,4], one component -> sqrt(6.5) (trapezoid of s=t^2 gives integral 26, T=4)
4. D=[sin(pi t), cos(pi t)] on t=[0,0.25,0.5,0.75,1] -> sqrt(0.5)
5. consistent duplicate t=0.5 in [0,0.5,0.5,1] with D=[0,0.5,0.5,1] -> sqrt(0.375)
6. two samples constant 1.0 on [0,2] -> 1.0
7. two components [t,0] on t=[0,1,3] -> sqrt(5/12)
8. empty sample -> ValueError
9. single sample -> ValueError
10. conflicting duplicate rows -> ValueError
11. all times duplicated (one distinct time) -> ValueError
12. NaN sample -> ValueError

## Reproduction targets (must match within 1e-12 relative)

T009-A g6 vs g7, field w:
- ordinary RMS = 0.0009650107877251412
- early RMS = 0.0038041202212234304
- weighted RMS = 0.000965952467054059

## Recomputations

- a011: every row of data/p5_accuracy_long.csv (vs_ref_g7 and adjacent rows,
  fields x,v,w,z, modes dense/early/hist), produced by re-running the identical
  alignment, time grid and comparison definitions with the corrected formula.
  Output old value, new value, absolute/relative difference, and whether the
  time-weighted tolerance decision would change (informational) and whether any
  pre-registered acceptance is affected (expected: no, primary gates use plain
  RMS).
- a004 and a007: same bug copied in their analyze_p3.py; recompute all rows of
  p3_convergence_long.csv and the rms_tw_dense column of p3_early_compare.csv.
- a013: same bug copied in analyze_regress.py; recompute all rms_tw rows of
  regress_accuracy.csv.
- a002: field_metrics uses uniform-sample trapezoid weights on sample mean
  square (no double squaring). Verify on all adjacent pairs/fields that this
  equals the actual-dt trapezoid within floating tolerance.
- a003: integrate_sq_segments integrates the sum of component squares
  piecewise-linearly then divides by m and duration before sqrt (correct).
  Recompute all 4 segment values x fields x pairs and compare with the saved
  table.

## Outputs

data/tw_unit_tests.csv, data/repro_reviewer_targets.csv, data/p5_tw_correction_long.csv,
data/p5_tw_correction_summary.csv, data/p5_accuracy_long_corrected.csv,
data/p5_accuracy_summary_corrected.csv, data/p3_tw_correction_long.csv,
data/a004_p3_convergence_long_corrected.csv, data/a004_p3_early_compare_corrected.csv,
data/a007_p3_convergence_long_corrected.csv, data/a007_p3_early_compare_corrected.csv,
data/a013_tw_correction.csv, data/a013_regress_accuracy_corrected.csv,
data/a002_convention_check.csv, data/a003_formula_check.csv,
data/figures/fig_tw_old_vs_new_w.svg, data/a001_summary.json.

## Expected

All 12 unit tests pass; reviewer targets match; max relative old-new difference
large (order 1) because old values square again; no pre-registered pass/fail
flag changes.

## Revision note (a002)

Copied from a001 (sealed manifest 830a413b...). a001 run1 failed only the first
unit test because the expected value 0.5 ignored the spatial average over m=3
components of [0.3,-0.4,0]; expected is 0.5/sqrt(3). a002 changes only that
expected value (and its wording in this file). Formula, implementation, inputs,
tests and outputs are unchanged; params are byte-identical.

## Revision note (a003)

Copied from a002 (sealed manifest 5b30011b...). a002 run1 computed all tables
and the figure then failed at the final summary JSON with NameError because a
local variable was named n_tw_dec_flip but referenced as n_tw_dec_flips.
a003 renames that local variable only. Formula, tests, inputs and outputs are
unchanged; params are byte-identical.
