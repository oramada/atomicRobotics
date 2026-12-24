# T009 a013 Part 10 regression analysis summary

Candidate T009-C (engine3_fric.py with lim_friction 1.0) evaluated on read-only
T008 a005 baselines and a012 runs. 117 pre-registered checks, 4 flagged; see
data/regress_checks.csv.

## Symmetry (all pass, candidate g3 vs baseline g3)

- exp2 mirror: candidate mirror_x 1.36e-15, v 3.60e-13, w 0, z 2.44e-13
  (baseline 3.22e-15, 3.43e-13, 0, 1.76e-14); thresholds 1e-9, 1e-8, 1e-7, 1e-9.
- exp4 C3: candidate c3_x 9.64e-14, v 1.17e-11, w 7.91e-10, z 3.33e-13,
  side 1.61e-13, com_pos 2.87e-17, com_vel 1.21e-15 (baseline 5.67e-14,
  6.91e-12, 4.26e-10, 2.00e-13, 9.82e-14, 2.88e-17, 1.21e-15). Symmetry kept
  to roundoff; tiny w residual scales with the roundoff spin (~4e-10).

## Two-particle degeneracy (exp1_enter)

- Distant particle 2 stays exactly inert: displacement 0.0, |v2| 0, |w2| 0,
  z2 0 in candidate g2 and g3.
- Candidate g3 vs read-only baseline g3 dense RMS: x 3.66e-8, v 2.72e-6,
  w 5.99e-5, z 2.52e-8 (all below 1e-5/1e-3/1e-2/1e-5).
- Candidate g2 vs g3 dense RMS: x 6.14e-8, v 3.99e-6, w 1.09e-5, z 8.04e-8;
  baseline g2 vs g3: x 1.79e-7, v 1.29e-5, w 3.15e-4, z 1.41e-7. Candidate
  preserves the two-particle degeneracy and slightly improves g2-g3 agreement.

## Numerical health (10 a012 runs)

All COMPLETED; max Newton scaled residual 9.68e-13 to 9.99e-13; ledger gap
-2.4e-20 to 2.3e-16; max |R_disc| <= 2.2e-15; min d >= 0.0460; |z| <= 0.155.
Newton failed candidates: 0 everywhere except exp6 candidate g2 10 and g3 6,
exactly equal to the read-only baseline exp6 g2 10 and g3 6 (pre-existing, no
new numerical failures). The strict pre-registered clause "zero Newton
failures" is therefore flagged for exp6; the "no new failures vs baseline"
comparison passes. No abnormal energy, momentum or state values.

## Cost vs read-only baseline at g3 (candidate/baseline)

- exp2: substeps 1768/1120 (1.579), solve calls 1.571, wall 31.30/14.16 s
  (2.211). Friction pre-rejects 717, post 3; D_contact_t = 0.0 (slip is
  identically zero by symmetry; the cost comes from the conservative
  low-slip bound at mu*N/eps). Not flagged.
- exp4: substeps 2027/1159 (1.749), solve calls 1.724, wall 60.86/18.87 s
  (3.224). Friction pre 942, post 7; D_contact_t ~ 3e-27 (zero slip by
  symmetry). Wall ratio exceeds the pre-registered 3.0 flag (substeps below 2).
- exp6: substeps 3065/3065 (1.000), solve calls 1.000, wall 79.24/55.07 s
  (1.439). No friction splits at g3 (max accepted k*Lambda 0.298); the wall
  increase is pure screening overhead. Not flagged.
- exp1: substeps 1236/850 (1.454), solve calls 1.442, wall 42.73/13.94 s
  (3.065). Friction pre 428, post 3; D_contact_t 1.48e-7. Wall ratio 3.065
  flagged (substeps below 2).

## Accuracy control in new friction scenarios

- exp6 (broadcast drive): candidate g3 trajectory is bit-identical to the
  baseline g3 (all fields 0 difference) because the friction bound never
  binds there; candidate g2 vs g3 dense RMS equals baseline g2 vs g3 exactly:
  x 1.38e-8, v 1.18e-6, w 2.02e-6, z 7.34e-8, all far below tolerance.
- R1 (new pre-frozen asymmetric friction-spin state): baseline g3 vs g4 dense
  w 7.01e-2, early S1 w 2.26e-1, dense v 7.49e-4, early v 2.44e-3; candidate
  g3 vs g4 dense w 3.77e-13, early 0, x 2.08e-9, v 2.82e-8, z 3.31e-8.
  Candidate is grid-converged; candidate g3 differs from baseline g3 by dense
  w 7.64e-2 (early 2.51e-1) and candidate g4 from baseline g4 by dense w
  1.12e-2 (early 4.25e-2), so the candidate removes the grid sensitivity of
  the original scheme C on this previously unseen state. Activity confirmed:
  1372 all-three-contact substeps (baseline g3 25, g4 48), max spin 24.84,
  D_contact_t 5.50e-6, 3 contact exits.

## Reading

T009-C passes symmetry, two-particle degeneracy, energy/state health, accuracy
control on unseen friction cases and removes the grid sensitivity of the
original scheme in R1. Its remaining weaknesses are cost: 1.0-2.0x substeps
and 1.1-3.2x wall on ordinary scenarios, with the wall-time flag (>3x) hit on
exp4 and exp1; on exact zero-slip symmetric squeeze/contraction the low-slip
bound mu*N/eps is conservative and adds 1.6-1.8x substeps with zero friction
work. exp6 already has Newton failed candidates in the original scheme; the
candidate adds none. Therefore T009-C is a valid accuracy-candidate but not
yet an efficient universal replacement; the screening cost and low-slip
conservatism should be addressed before claiming general use.

Figures: fig_reg_R1_v_diff.svg, fig_reg_R1_w_diff.svg,
fig_reg_exp6_v_diff.svg, fig_reg_exp6_w_diff.svg.
Tables: data/regress_symmetry.csv, regress_two_particle.csv, regress_health.csv,
regress_cost.csv, regress_accuracy.csv, regress_checks.csv, regress_summary.json.
