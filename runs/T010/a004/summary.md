# T010 a004 summary: actual accepted time-grid audit (Stage 1B, section 4.1)

Status: COMPLETED, exit 0, stderr empty. Analysis-only; inputs read-only.

## Key findings

1. Actual accepted steps are far smaller than nominal grid maxima. T009-C c_g3:
   2836 accepted substeps, k_min 9.54e-9 s, median 6.10e-7 s, mean 1.76e-6 s,
   95th percentile 1.53e-6 s; only 39 of 2836 steps equal the grid cap
   (k_cell = 7.8125e-5 s). c_g4: 2877 substeps, similar distribution, depth-0
   count 80 (grid cap 3.90625e-5 s). Original grid runs: g3 125 substeps median
   3.91e-5 s, g4 213 median 1.95e-5 s, g7 1434 median 2.44e-6 s.

2. Coincidence of c_g3 and c_g4 actual intervals (14-decimal endpoints):
   - through 7.8125e-5 s: 122/122 identical (common duration 7.8125e-5 s, 100%).
   - through 0.0003125 s: 890/890 steps each, 860 identical; common duration
     3.0334e-4 s = 96.6% of the window. First difference at 2.7679e-4 s.
   - full 0.005 s: 2681 common intervals out of 2836 (c_g3) and 2877 (c_g4),
     common duration 1.8853e-3 s = 94.5% / 93.2% of the run length.
   By contrast original scheme C g3 vs g4 share 0 intervals through 0.3125 ms
   and 26 intervals (common duration 1.94e-4 s, 20.8%/12.2%) over the full run;
   g3 vs g7 share 11 intervals (8.8%/0.77%). So the reviewer concern is real:
   the two nominal grids of T009-C differ only on ~5% of the physical time
   early on, although their step sequences diverge from 0.277 ms onward.

3. Triggers in T009-C are overwhelmingly the friction limit: c_g3 pre-screen
   rejects 2727 rows = 2703 friction-only, 23 both, 1 original-only; post-screen
   6 = 6 friction-only; split records 2772 with friction_split true 2732.
   c_g4: 2704 pre = 2657 friction-only, 46 both, 1 original-only; 6 post all
   friction-only. 39 event-switch splits (configuration events), no kink splits.

4. Reconstruction of the friction rate from stored stage columns (q, d, wt, wn)
   plus node z interpolation matches stored fr_rate_stage to 6.5e-16 relative
   (median 1.3e-16), confirming per-pair/per-particle attribution:
   pair 01 contributes the largest share and is the max pair in 98.0% of c_g3
   accepted substeps; mean shares 01 0.559, 02 0.412, 12 0.404 (sum > 1 because
   pairs overlap on shared particles; the bound is max over particles).
   Particle p0 is the max-bound particle in 94.1% of steps, p1 3.9%, p2 0%.
   In S1 (first 0.3125 ms) the same ordering holds (pair 01 max in 100%).
   The high-rate subset (k_fr_stage > lim_fr) is empty by construction: the
   post-screen enforces max(stage, post) bound <= lim_fr on every accepted step,
   so k_fr_stage <= lim_fr for all accepted substeps.

5. Binding constraint by accepted step (non-grid-cap steps classified by argmax
   ratio): S1 890/890 friction; S2 675/675 friction; S3 614/614 friction;
   S4 c_g3 594 friction, 7 omega, 0 lambda, 17 rel-motion plus 39 grid-cap
   steps; S4 c_g4 593 friction, 9 omega, 16 rel-motion plus 80 grid-cap steps.
   Median r_friction in S1 is 0.536, S2 0.894, S3 0.766, i.e. the friction
   limit is active throughout the contact phase and becomes inactive in the
   late tail only.

## Files

data/step_overlap.csv, data/step_distribution.csv, data/step_histogram.csv,
data/split_triggers.csv, data/friction_reconstruction.csv,
data/friction_contrib_by_pair.csv, data/friction_contrib_by_particle.csv,
data/binding_constraint_by_segment.csv, data/pair_dissipation.csv,
data/a004_audit_summary.json, data/figures/fig_step_size_c_g3_c_g4.svg.
