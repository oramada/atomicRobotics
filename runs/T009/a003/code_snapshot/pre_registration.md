# T009 a003 pre-registration: Part 2 early-phase analysis (analysis-only)

Task: T009 (three-particle friction and spin accuracy localization and time-step control).
Attempt: a003. Scope: Part 2 early-phase observation for exp5_friction_spin.
No solver is run in this attempt. No material, friction, initial-state, or step-control
parameter is modified. All inputs are read-only frozen outputs.

## Frozen inputs (read-only)
- T008 a005 runs: exp5_friction_spin_g1_nominal_states.csv and _g2_nominal_states.csv
  (sealed T008 data; manifest 9b580054...).
- T009 a002 runs: p1_exp5_g3..g7 nominal states, substeps, rejected, splits, events JSON
  (sealed a002; manifest 60e75abd..., accepted provisional reference grid 7, k=4.8828125e-6).
- T009 a002 data/series_diffs.csv (for figure 3 only).
- Frozen exact copies of common_t008.py (f03314de...) and physics3.py (3565b92a...) from a002.
- Case, physics and solver parameters copied verbatim from a002 params/p1_params_readonly_copy.json
  (identical to a002 p1_params.json, sha 81701d5de414ad5dd946388e1772bfa65b64fb436b40dca5bc906bded6e95e7b).

## Segments (physical time)
S1: 0 to 0.0003125 s (first original sample)
S2: 0.0003125 to 0.000625 s
S3: 0.000625 to 0.001 s
S4: 0.001 s to T=0.005 s
Samples on a segment boundary are assigned to the half-open segment [t_lo, t_hi),
except the final time T which belongs to S4.

## Method
1. Historical 17-point comparison: exactly the T008 sampling grid (g1 nominal times at
   multiples of 1.5625e-4 s). For each coarse/fine pair (12,23,34,45,56,67) and each
   field x,v,w,z: at each of the 17 times compute spatial mean squared difference over
   the three particles and three components. Sample share = that value divided by the
   sum over the 17 samples. Also record max absolute component difference, max vector
   norm difference, max over 17 samples, RMS over 17 samples. Expected reproduction:
   v first non-zero sample share 0.757107 and w 0.746091 (T008 independent review values).
2. Dense comparison: natural common nominal times of the two trajectories (exact float
   match, no interpolation). Differences are field values (no interpolation). Per segment:
   n_samples, rms_plain = sqrt(mean over samples of spatial mean squared difference),
   rms_tw = sqrt(I / duration) where I is the time integral of the piecewise-linear-in-time
   squared spatial mean difference over the segment (quadratic per interval, integrated
   exactly), max absolute component difference, max vector norm difference, times and
   particle of those maxima, sample_share = segment sample sum square / total, time_share = I/total I.
   Key checks: max difference restricted to t < 0.0003125 s, whether the global max occurs
   before the first original sample, sample and time shares of S1, and share of the single
   original sample at t=0.0003125 s evaluated from the dense sequence.
3. g7 local dynamics: at each g7 nominal node recompute from frozen formulas (pair_solver_grad,
   stage_contact_pair) per-pair conservative force, D-law friction force, torque on each
   particle, normal load, normal damping force, tangential friction magnitude, slip vector
   and magnitude, overlap q, separation d, dissipation terms; per-particle net force and
   torque, acceleration a=F/m, angular acceleration alpha=tau/I, spin components and magnitude,
   torque cancellation ratio 1-|sum tau|/sum |tau_pair|; independent central finite-difference
   acceleration from nominal nodes as consistency check. Per segment: peaks of acceleration,
   angular acceleration, torque, spin, friction, load, slip, slip vector rate, slip direction
   change, torque direction change, spin component sign flips and per-step spin direction angle.
4. Substep ledger by segment: work terms of each accepted substep allocated to segments by
   overlap fraction of [t_start,t_end] with segment bounds. Numerics by segment using segment
   index of the substep midpoint: substep count, min/median/max k, counts of k<k_cell,
   min-bracket steps, Newton iterations and max residual, max ev/nf/scr depths, pre/post
   screen rejects, Newton failures, switch and screen and command-kink splits, event counts,
   active-contact fraction per pair and all-three active fraction. Event times by grid from
   events JSON.
5. Energy-state comparison g6 vs g7 at common nominal times: total energy difference, split
   into translational kinetic, spin kinetic, potential and other terms; max |dv|, |dw|.
6. Figures: pure stdlib SVG via svgplot.py, nine files in data/figures/: w1z across grids
   early, w2x reversal detail, max |dw| pairs early from a002 series_diffs, slip speeds,
   pair forces, angular acceleration, torque superposition, g7 step sizes, energy components.
   Same physical time axis; logarithmic y where noted.

## Deliverables
data/early_17point_samples.csv, early_17point_summary.csv, early_segment_diffs.csv,
early_key_checks.csv, g7_series.csv, g7_segment_dynamics.csv, segment_ledger_by_grid.csv,
segment_numerics_by_grid.csv, event_times_by_grid.csv, energy_state_compare.csv,
early_checks.json, figures/*.svg, summary.md.

## Rules
No tolerance is changed, no gate is relaxed, no z is clipped, no rejected candidate is
entered in the energy ledger, Newton tolerance remains 1e-12. Analysis failures are
recorded as FAIL and a new attempt is opened rather than editing frozen files.
