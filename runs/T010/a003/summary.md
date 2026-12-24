# T010 a003 summary: corrected time-weighted RMS (Stage 1A)

Status: COMPLETED, exit 0, stderr empty. Frozen code/params hashes unchanged.

## What was wrong

T009 a011 `src/analyze_part5.py` computed the spatial mean square s(t) (already
squared), then gave it to `interp_exact_sq`, which squares its argument again.
Reported `rms_tw` values were therefore sqrt of a double-squared integrand and
wrong by orders of magnitude (for a constant difference they shrink as the
square of the difference). The same helper was copied into a004/a007
`analyze_p3.py` and a013 `analyze_regress.py`.

## Corrected definition

E_tw = sqrt( (1/T) integral_0^T (1/m) sum_j (y_j^a - y_j^b)^2 dt ), trapezoid
over actual common nominal time intervals (endpoint half weights), T = t_last -
t_first, m = 9 for x/v/w, m = 3 for z, no interpolation. Invalid samples raise;
they never return zero as a pass.

## Verification

- 12/12 unit tests pass (constant, zero, non-uniform ramp, nonlinear known
  sequence, consistent duplicate, two-sample, two-component, plus 5 invalid
  inputs raising ValueError).
- Reviewer targets reproduced for g6 vs g7 field w: ordinary
  0.00096501078772514106, early 0.0038041202212234304, weighted
  0.00096595246705405901 (relative match < 1e-12).
- a011: 180 rows recomputed; primary pass flags unchanged (0 mismatches);
  informational time-weighted tolerance decisions would flip on 8 rows where
  the old double-squared value happened to fall below tolerance while the
  corrected value exceeds it (these are secondary statistics only; no
  pre-registered acceptance used rms_tw).
- a004: 384 rows, a007: 96 rows, a013: 40 rows recomputed with corrected copies
  saved; plain RMS values match old tables to <=1e-15 relative; no acceptance
  flag depends on rms_tw.
- a002: sample-weighted trapezoid on uniform common grids equals actual-dt
  trapezoid to 2.8e-16 relative; no double squaring.
- a003: piecewise-linear sum-of-squares integration recomputed identically
  (max abs difference 0.0 over 96 rows).

## Consequence

Corrected values change reported secondary numbers but no historical verdict:
T008 all_layer2_pass=False and all T009 decisions stand. Note the corrected
time-weighted early w for T009-A g5 vs g7 is 0.01565 (>1e-2) and for g6 vs g7 is
0.00386, consistent with the plain early RMS values 0.01518 and 0.00380 already
reported in a011.
