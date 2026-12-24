# T010 a006 summary: does tightening the candidate friction rate limit converge? (section 4.3)

Analysis-only, pre-registered in pre_registration.md (sha 49b93d98...), inputs all
sealed: F_A = T009 a010 c_g3 (lim 1.0), F_B = T010 a005 f_b (lim 0.5),
F_C = f_c (lim 0.25), F_D = f_d (g4, lim 0.5), C_g4 = T009 a010 c_g4, references
T009 a002 g6 and g7 (uniform original scheme-C refinement). All full 0-5 ms runs,
no truncated windows. Exit 0; 112 comparison rows; 7 SVG figures.

## Metric caveat that the pre-registered interpolation-bias check exposed

The FINE grid (1025 g7 nodes, 4.8828125e-6 spacing) needs linear interpolation
of every non-g7 trajectory. Subsampling exact g7 and interpolating back gives
bias at spacing 9.765625e-6 (stride 2): w 2.14e-3, v 2.07e-5, z 1.33e-7,
x 3.53e-9. Scaling quadratically to the F mean step (~9e-7) leaves an estimated
F-side interpolation floor of ~1.8e-5 for w, ~2e-7 for v, ~1e-7 for z, which is
comparable to the smallest F-B vs F-C differences themselves. Therefore the
interpolation-free NOMINAL grid (65 exact common times, multiples of 7.8125e-5)
is the primary evidence; FINE-grid values are supplemental and are read with this
noise floor in mind. The pre-registered verdict was defined on FINE and is
reported below as registered; the NOMINAL grid gives the same verdict.

## Verdict (pre-registered, FINE grid)

NOT_CONVERGED. R_mag = True, R_trend = False, R_ref = True.

- R_mag holds: F-B vs F-C and F-B vs F-D are inside the legacy tolerances
  (x 1e-5, v 1e-3, w 1e-2, z 1e-5) for full plain RMS, full corrected TW RMS and
  early RMS in every field.
- R_ref holds: F-B vs g7 is inside all legacy tolerances in every field.
- R_trend fails: halving lim_friction from 0.5 to 0.25 does not halve the
  difference to F-B. Fine full plain RMS ratio RMS(F-B,F-C)/RMS(F-A,F-B):
  x 0.851, v 0.696, w 0.671, z 0.714 (threshold 0.60). On the interpolation-free
  nominal grid the ratios are x 0.854, v 1.280, w 1.299, z 0.813: for v and w the
  consecutive difference even grows slightly.

Meaning: the candidate T009-C + friction-rate-limiter method does NOT show clean
first-order convergence in 1/lim_friction at these settings, so per the
pre-registered rule it is recorded as a candidate that is NOT YET VERIFIED as a
converged reference. This does not contradict any historical acceptance: all
differences remain far below the legacy tolerances, and F-B/F-C agree with g7
within those tolerances.

## Accuracy numbers (FULL 0-5 ms; plain RMS / corrected TW RMS / EARLY plain RMS)

Fine grid (interpolated, see caveat):

| pair | x | v | w | z |
|---|---|---|---|---|
| F-A vs g7 | 6.52e-9 / 6.52e-9 / 8.16e-11 | 3.83e-6 / 3.83e-6 / 5.87e-6 | 1.64e-4 / 1.64e-4 / 6.01e-4 | 1.44e-7 / 1.44e-7 / 2.57e-9 |
| F-B vs g7 | 6.17e-9 / 6.17e-9 / 8.01e-11 | 3.60e-6 / 3.60e-6 / 5.67e-6 | 1.54e-4 / 1.54e-4 / 5.91e-4 | 1.34e-7 / 1.34e-7 / 3.10e-9 |
| F-C vs g7 | 6.01e-9 / 6.01e-9 / 8.28e-11 | 3.48e-6 / 3.49e-6 / 5.77e-6 | 1.52e-4 / 1.52e-4 / 6.02e-4 | 1.29e-7 / 1.28e-7 / 3.48e-9 |
| F-D vs g7 | 1.52e-9 / 1.52e-9 / 8.01e-11 | 1.90e-6 / 1.90e-6 / 5.67e-6 | 1.54e-4 / 1.54e-4 / 5.91e-4 | 5.27e-8 / 5.27e-8 / 3.10e-9 |
| F-A vs F-B | 7.27e-10 / 7.27e-10 / 2.96e-11 | 1.20e-6 / 1.20e-6 / 2.21e-6 | 5.99e-5 / 6.00e-5 / 2.19e-4 | 4.47e-8 / 4.47e-8 / 7.08e-10 |
| F-B vs F-C | 6.19e-10 / 6.18e-10 / 1.69e-11 | 8.32e-7 / 8.33e-7 / 1.05e-6 | 4.02e-5 / 4.03e-5 / 1.04e-4 | 3.19e-8 / 3.20e-8 / 4.70e-10 |
| F-B vs F-D | 4.92e-9 / 4.92e-9 / 1.83e-21 | 2.50e-6 / 2.50e-6 / 2.44e-17 | 2.35e-13 / 2.35e-13 / 5.84e-17 | 1.00e-7 / 1.00e-7 / 3.51e-19 |

Exact common nominal grid (65 times, no interpolation):

| pair | x | v | w | z |
|---|---|---|---|---|
| F-A vs g7 | 3.09e-9 | 6.20e-7 | 7.07e-5 | 1.15e-7 |
| F-B vs g7 | 2.64e-9 | 4.18e-7 | 5.34e-5 | 1.15e-7 |
| F-C vs g7 | 2.42e-9 | 1.66e-7 | 3.65e-5 | 1.14e-7 |
| F-D vs g7 | 9.02e-10 | 4.16e-7 | 5.34e-5 | 3.32e-8 |
| F-A vs F-B | 7.30e-10 | 2.38e-7 | 2.36e-5 | 5.73e-10 |
| F-B vs F-C | 6.24e-10 | 3.05e-7 | 3.06e-5 | 4.66e-10 |
| F-B vs F-D | 2.11e-9 | 2.23e-8 | 2.34e-13 | 8.19e-8 |
| g6 vs g7 | 3.49e-9 | 1.87e-6 | 1.69e-4 | 6.71e-8 |
| C_g4 vs F-A | 2.11e-9 | 2.23e-8 | 2.34e-13 | 8.19e-8 |

Interpretation (INFERENCE, not proof): on nominal nodes F-A -> F-B -> F-C moves
monotonically toward g7 for x, v and w. The residual F-B/F-C differences
(2e-7..3e-7 in v, 2e-5..3e-5 in w) are smaller than or comparable to the g6-g7
difference (1.87e-6 in v, 1.69e-4 in w), and F-vs-g7 differences are at or below
the g6-g7 level. So the remaining F-vs-g7 gap is consistent with the reference's
own discretization error, while the F_B-F_C difference itself is not shrinking
cleanly with lim_friction. Note g7 is a provisional reference, not an exact
solution. F-B vs F-D differences are at round-off level in w and early states,
and interpolation-mediated in FINE v/z; the exact nominal values (v 2.2e-8,
w 2.3e-13) show the grid cap has negligible effect at lim 0.5.

## Step size, events, peaks, dissipation

- Accepted step: F-A mean 1.76e-6 -> F-B 8.96e-7 -> F-C 4.51e-7 (F-D 8.89e-7).
  Substeps 2836 / 5582 / 11078 / 5623; friction-related splits 2732 / 5477 /
  10974 / 5454 (>98 percent of splits), grid-capped accepted steps 39 (g3) and
  80 (g4). So the limiter, not the grid cap, governs the contact phase.
- Contact event times are identical to all printed digits across F-A..F-D, C_g4,
  g6 and g7: contact_exit 02 at 0.001674 s, contact_exit 12 at 0.001677 s,
  contact_exit 01 at 0.001805 s, cutoff_exit 01 at 0.004956 s. Bracket widths for
  the 02/12 exits shrink with lim_friction: 9.54e-9 (F-A) -> 4.77e-9 (F-B) ->
  2.38e-9 (F-C), equal to g7 (2.38e-9). For exit 01 and the cutoff exit the
  bracket is event-depth limited by the base grid (3.81e-8 and 7.63e-8 on g3;
  half that on g4), so it does not shrink with lim_friction.
- Peaks agree to 6-7 significant digits: full speed peak 1.816665 (t=1.804e-3),
  full spin peak 9.28854 (t~1.666e-3), early speed 0.462548 at the 3.125e-4
  window edge, early spin 4.61604 at the edge, max |wn| 3.186131 at 1.805e-3 in
  every run. Peak slip differs only at the first substep (0.272807 in F-A/B/D/g6,
  0.281176 in F-C/g7, t=2.44e-6) because the initial transient is resolved by a
  different first accepted step.
- Per-pair dissipation is unchanged to 5 significant digits: e.g. pair 02 D_ct
  2.49942e-6 (F-A), 2.49945e-6 (F-B), 2.49946e-6 (F-C), 2.49927e-6 (g7); F-B and
  F-D match to all printed digits. Energy/momentum bookkeeping is unchanged
  relative to the sealed summaries (max Newton residual <= 9.993e-13).
- Near-zero-slip extra cost: ZERO accepted steps have max pair wt < 1e-4 in all
  five F-family runs (max slip stays 0.12-0.28). exp5_friction_spin never enters
  a static or near-zero-slip regime, so the near-zero-slip cost of the limiter
  cannot be assessed from this case; all 2732-10974 friction-related rejections
  occur in slip-active steps. Recorded as UNOBSERVED (not zero cost).

## Cost (wall includes serial CSV writing; ratios by substeps are more robust)

| run | substeps | solve calls | Newton iters | wall s | ratio sub | ratio wall | mean k |
|---|---|---|---|---|---|---|---|
| F-A | 2836 | 2881 | 5772 | 73.12 | 1.00 | 1.00 | 1.76e-6 |
| C_g4 | 2877 | 2922 | 5796 | 70.99 | 1.01 | 0.97 | 1.74e-6 |
| F-B | 5582 | 5628 | 11256 | 105.27 | 1.97 | 1.44 | 8.96e-7 |
| F-C | 11078 | 11124 | 22228 | 197.76 | 3.91 | 2.70 | 4.51e-7 |
| F-D | 5623 | 5669 | 11284 | 94.26 | 1.98 | 1.29 | 8.89e-7 |
| g6 | 737 | 777 | 1197 | 10.09 | 0.26 | 0.14 | 6.78e-6 |
| g7 | 1434 | 1474 | 2271 | 19.48 | 0.51 | 0.27 | 3.49e-6 |

Newton converges in about 2.0 iterations per solve in every F run. Tightening
1.0 -> 0.5 -> 0.25 costs 1.97x / 3.91x substeps and 1.44x / 2.70x wall.
Uniform g7 remains 3.7x cheaper than F-C and 5.4x cheaper than F-B in wall time.

## Files

data/f_compare.csv (112 rows), f_verdict.json, f_state_diff_final.csv, f_peaks.csv,
f_events.csv, f_pair_dissipation.csv, f_near_zero_slip.csv, f_cost.csv,
f_interp_bias.csv, f_summary.json, figures/ (7 SVG), logs/.
