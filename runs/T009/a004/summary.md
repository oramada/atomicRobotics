# T009 a004 summary: Part 3 separation-of-factors diagnostic controls

Status: runs COMPLETED (35/35, all numeric gates pass); analysis COMPLETED on second try.
Run harness exit 0, 35 runs completed, total run wall 520.4 s (sum of run wall times).
Analysis run 1 failed with FileNotFoundError because data/figures directory did not exist;
its seven partial tables are preserved in data_failed_run1/ and logs/analyze_run1_*.txt.
After creating data/figures the same frozen analyzer was rerun (exit 0, stderr empty).
Frozen code and params unchanged between the two analysis runs.

## 1. Controls (frozen as in pre_registration.md and params/p3_params.json)
F0 baseline exp5 g3-g7 read-only from a002 (not rerun).
F1 mu=0. F2 mu=0.325 (50 percent). S1 initial w=0. S2 initial w=0.5*w0.
C1 each initial pair compression (1-q) halved by target distances and Kabsch rigid mapping:
   q01 0.920548023164 -> 0.960274011582, q02 0.933223225412 -> 0.966611612706,
   q12 0.936019517031 -> 0.968009758515 (max q error < 1e-12).
P1 pair 01 unchanged, particle 2 moved to (0,0,0.5) and set inert (v=w=0, z=0).
F1S1 cross mu=0 and w=0.
All 35 runs used unchanged scheme C, grids g3-g7 and limits, Newton 1e-12.

## 2. Run validity and coverage
All 35 runs COMPLETED; all numeric gate checks pass (newton max <= 1e-12, per-step and
cumulative normalized energy <= 1e-10, momentum/angular <= 1e-6, screens within local
limits, z < 1, min core d >= 0.035, dissipation nonnegative). No Newton failures.
At g7: substeps 1427-1467 per control, splits 403-443, pre-screen rejects 363-433,
post-screen rejects 0, contact exits 3 (F0/F1/F2/S1/S2/F1S1), 1 for P1 (pair 01),
0 cutoff exits for C1/P1 (their q_max stays below 1.2).
F0 reproduction on dense D67: w 9.650108e-4 and v 9.476168e-6 vs a002 9.650e-4 and
9.476e-6.
Coverage at g7:
- F0/F2/S1/S2/F1S1: all three pairs start in contact (q 0.9205/0.9332/0.9360), contact
  duration fractions 0.33-0.36, max speed 1.81, max spin 8.78-9.29, friction work
  D_contact_t 3.25e-6 to 3.85e-6 J, normal damping work 4.06e-7 to 4.24e-7 J.
- F1: contacts and motion occur (speed 1.849, contact fractions 0.34-0.35), friction work
  exactly 0.0, normal damping work 4.39e-7 J, max spin 3.082 = initial p1 spin magnitude
  (spin is conserved: normal damping force is along the center line and its moment arm is
  along the same line, so with mu=0 there is no torque).
- C1: all pairs start in contact (q 0.960-0.968), contact fractions 0.36-0.40, speed 0.878,
  spin 5.57, friction work 3.67e-6 J (not smaller than F0).
- P1: pair 01 starts in contact q=0.9205, contact fraction 0.422, speed 1.461, spin 4.515,
  friction work 8.26e-7 J; pairs 02/12 have q >= 9.9986 and contact fraction 0.000, so
  multi-contact with particle 2 is truly absent.
- F1S1: identical dynamics to F1 for v and contact (speed/spin as F1; initial spin zero
  stays zero), confirming spin initial value has no effect when mu=0.

## 3. Early S1 (0-0.3125 ms) RMS ratios relative to F0 at same grid pair
Control  pair45 v/w    pair56 v/w    pair67 v/w
F1       0.0068/0.0000  0.0277/0.0000  0.0171/0.0000   (w ratios are 1e-14 machine level;
                                                         absolute w diff 3e-16)
F2       0.179/0.177    0.316/0.328    0.232/0.223
S1       0.513/0.485    0.831/0.717    0.811/0.705
S2       0.682/0.706    1.189/1.060    0.466/0.467
C1       0.193/0.200    0.298/0.310    0.168/0.178
P1       0.952/0.872    0.238/0.221    0.595/0.536
F1S1     0.0068/0.0000  0.0277/0.0000  0.0171/0.0000

Dense D45/D56/D67 RMS for v and w:
F0   v 2.934e-4 / 4.194e-5 / 9.476e-6      w 2.942e-2 / 4.147e-3 / 9.650e-4
F1   v 7.066e-6 / 2.957e-6 / 5.231e-7      w 3.7e-16 / 3.5e-16 / 3.7e-17
F2   v 5.303e-5 / 1.338e-5 / 2.333e-6      w 5.199e-3 / 1.361e-3 / 2.156e-4
S1   v 1.509e-4 / 3.486e-5 / 7.687e-6      w 1.427e-2 / 2.975e-3 / 6.808e-4
S2   v 2.004e-4 / 4.986e-5 / 4.427e-6      w 2.079e-2 / 4.397e-3 / 4.508e-4
C1   v 5.667e-5 / 1.251e-5 / 1.611e-6      w 5.872e-3 / 1.287e-3 / 1.722e-4
P1   v 2.789e-4 / 1.000e-5 / 5.638e-6      w 2.567e-2 / 9.168e-4 / 5.168e-4
F1S1 v 7.066e-6 / 2.957e-6 / 5.231e-7      w 7.7e-16 / 2.2e-16 / 3.0e-16
Every control passes the pre-registered convergence rule on both dense and historical
17-point tables for x, v, w, z. Early S1 RMS is about 3.8-4.1x the full dense RMS for all
controls except F1/F1S1 (1.1-1.5x because their w error is at machine level), and the max
|dw| in every control remains at t=2.93e-5 s (F1 max |dw| is 1e-16).
For P1 restricted to pair 01 particles (0,1), D45/D56/D67 w = 3.14e-2/1.12e-3/6.33e-4
versus F0 pair 01 subset 3.03e-2/4.57e-3/1.09e-3: at 45 P1 pair error is larger, at 56
it is 4x smaller, at 67 it is 0.58x. Removing the third particle does not remove the
early discrepancy.

## 4. Interpretation (diagnostic only)
- Friction is necessary for the w discrepancy: with mu=0 the spin stays constant and w
  trajectories agree to 1e-16 across g3-g7, while v errors shrink by 40-150x but do not
  vanish. This identifies the tangential friction torque (equivalently the response of the
  regularized friction law to slip variations) as the carrier of the spin-grid error. It
  does not prove that "friction is the only cause", since slip itself depends on velocity
  and spin.
- Initial spin is not the dominant factor alone: S1 still leaves 48-83 percent of F0 early
  error at 45/56, and S2 is non-monotone (1.19 at 56, 0.47 at 67), so error is not a
  linear function of initial spin. Spin enters through the slip vector w x r at contact.
- Initial compression matters strongly in amplitude: halving initial overlap cuts early
  error to 0.17-0.31 of F0 while preserving the same qualitative early-time peak and
  even slightly increasing contact duration and friction work. It reduces the contact load
  scale and friction force at early times rather than removing friction.
- Multi-contact is not required for the discrepancy: P1 with a single pair still shows the
  same early peak and, at the coarsest pair, nearly the same error as F0. Multiple contacts
  modify its magnitude and convergence order.
- F1S1 equals F1; with mu=0 there is no torque so initial spin is dynamically inactive.
- The dose response in mu (F2) is superlinear: halving mu reduces early error by factors
  3-5.5, consistent with friction stiffness and slip-history sensitivity rather than a
  simple linear perturbation.
These are diagnostic controls on one initial state; none of them alone is a unique root
cause and none replaces the time-step convergence analysis of Part 2.

## 5. Files
params/p3_params.json, pre_registration.md, src/*, code_snapshot/*, data/code_hashes.json,
data/run_index_p3.csv, data/p3_harness_summary.json, data/p3_run_checks.csv,
data/p3_coverage.csv, data/p3_coverage_meta.csv, data/p3_convergence_long.csv,
data/p3_convergence_summary.csv, data/p3_early_compare.csv, data/p3_p1_pair01_subset.csv,
data/p3_summary.json, data/figures/fig_p3_w_diff_g5g6_early.svg,
data/figures/fig_p3_v_diff_g5g6_early.svg, data/runs/* (175 files),
data_failed_run1/* (7 partial tables), logs/*, summary.md.
