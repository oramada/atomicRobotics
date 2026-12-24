# T010 a004 pre-registration: independent audit of actual accepted time grids (Stage 1B, section 4.1)

Analysis-only attempt. Reads T009 a002 (p1_exp5_g3/g4/g7) and T009 a010
(c_g3, c_g4) read-only; copies p1_params.json read-only for physics constants.

## Definitions (frozen)

- Actual accepted interval: (t_start, t_end) of an accepted substep row from
  `<run>_substeps.csv`, compared at 14 decimal places
  (round(float, 14)), no interpolation.
- Identical intervals between two runs: exact match of both rounded endpoints.
  Physical time coverage of identical intervals: sum of their durations.
- Full prefix identical: first min(n_a, n_b) sorted intervals are pairwise equal.
- Step distribution: count, min, mean, median, 5/25/75/95 percentiles, max and
  counts by bisection depth d = round(log2(k_cell/k)) where k_cell is the grid
  maximum time step (g3 7.8125e-5, g4 3.90625e-5, g7 4.8828125e-6).
- Cutoffs: 7.8125e-5 s, 0.0003125 s, 0.005 s (T009-C full run end).
- Trigger attribution (T009-C): pre_screen rejected rows classified by
  k_fr_pre > lim_friction versus original triggers (ratio_omega > 1 or
  ratio_lambda > 1 or ratio_rel_motion >= 1); post_screen rows by k_fr_post >
  lim_friction versus same ratio fields; event_switch_split rows counted
  separately (reason from rejected.csv). Counts reported as friction_only,
  original_only, both, neither.
- Friction contribution reconstruction: for each accepted substep use stored
  stage pair columns q_stage, d_stage, wt_norm_stage, wn_stage; s = d/q; split
  s into ri, rj using node z interpolation (mean of adjacent accepted-node z
  from trajectory.csv) via ri = s * exp(lambda zi)/(exp(lambda zi)+exp(lambda zj));
  N = K h^3 (1-q)/(q^3 s); kf = mu N/sqrt(wt^2+eps^2);
  kappa = 2/m + (ri q)^2/I + (rj q)^2/I; cnd = cn if wn < 0 else 0;
  rate_ij = kf kappa + cnd 2/m; incident sums per particle; bound = max_i.
  Validation: relative discrepancy versus stored fr_rate_stage must be reported
  (median and max). Attribution reported for subsets all, high-rate
  (k_fr_stage > lim_friction), and S1 (t_end <= 0.0003125).
- Binding constraint per accepted substep: if k >= k_cell (1-1e-12) classify
  grid_cap; else argmax of ratios r_friction = max(k_fr_stage, k_fr_post_max)/
  lim_friction, r_omega, r_lambda, r_rel (using max pre/post magnitudes over
  lim). Reported per segment S1..S4 with medians and counts.

## Expected

- c_g3 vs c_g4 reproduces review counts: 122/122 common through 7.8125e-5,
  860/890 and 860/890 through 0.0003125, 2681 common overall.
- Friction limit triggers dominate pre-screen splits in T009-C.
- Reconstruction relative error small (order 1e-5 or less); rotational terms
  dominate friction rate.

## Outputs

data/step_overlap.csv, data/step_distribution.csv, data/step_histogram.csv,
data/split_triggers.csv, data/friction_reconstruction.csv,
data/friction_contrib_by_pair.csv, data/friction_contrib_by_particle.csv,
data/binding_constraint_by_segment.csv, data/pair_dissipation.csv,
data/a004_audit_summary.json, data/figures/fig_step_size_c_g3_c_g4.svg.
