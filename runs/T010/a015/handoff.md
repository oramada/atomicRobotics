# T010 handoff: T009 numerical validation closure and minimal 3D four-particle structure validation

## Question

Two stages, each with its own pre-registration, sealed runs and report, no
historical result modified.

Stage 1 (T009 closure): (1) correct the time-weighted RMS double-squaring
error found in T009 reporting and verify the correction independently;
(2) test whether the T009 friction-rate-limited candidate method (T009-C)
is independent of the nominal grid and genuinely converged under real
accepted-step refinement; (3) check six preconditions before starting the
four-particle work.

Stage 2 (minimal 3D four-particle structure, N <= 4): extend the validated
three-particle scheme-C core to a general N <= 4 joint solver without
changing material physics, regularisation, contact rules or the formal
manuscript method, and test a tetrahedral four-particle structure for
single-step conservation, three-particle degeneracy, symmetry, invariance,
grid convergence, friction/spin response, heterogeneous material broadcast,
cost, and figures. Scope is strictly N <= 4; there is no claim about eight
particles, robot motion search, morphology optimisation, task reward or
mechanism discovery.

## Source

Ledger entries E000367 (START) through E000421. References used:
E000232, E000292, E000294-E000352 (T009), E000354-E000366. Read-only inputs:
T008 a005 and a008, T009 a002, a008, a010, a011, a012, a013, a014, and
T009 review_gpt_01. T008 all_layer2_pass = False is unchanged. No T006, T007,
T008 or T009 file, review directory, author code or manuscript was modified;
no Git or Overleaf action; no dependency installed. Locked interpreter:
T002 a003 virtualenv python with numpy 2.3.5 and scipy 1.17.0, no matplotlib;
figures are pure standard-library SVG.

Attempt map (all sealed, SHA256 manifests in manifest_index.md):
- a001 FAIL: corrected TW RMS analysis, run1 failed one unit-test expectation
  (constant 3-component difference expected 0.5 instead of 0.5/sqrt(3));
  sealed and preserved.
- a002 FAIL: same analysis, run1 failed at final JSON write with NameError
  n_tw_dec_flips (variable was n_tw_dec_flip); tables had correct values;
  sealed and preserved.
- a003 PASS: corrected TW RMS analysis COMPLETED exit 0.
- a004 PASS: actual accepted time-grid audit COMPLETED exit 0.
- a005 PASS: friction-limit refinement runs, 7/7 COMPLETED.
- a006 PASS: F-family convergence analysis, pre-registered verdict
  NOT_CONVERGED.
- a007 FAIL: precondition audit v1, own threshold 1e-14 too strict (observed
  max ledger gap 8.34e-14 at energy scale 2.6e-3 J); sealed and preserved.
- a008 PASS: precondition audit v2 with threshold 1e-13; items 1-5 MET,
  item 6 pending.
- a009 FAIL: four-particle pre-registration frozen here (item 6 satisfied
  before any N=4 run) and Layer-1 harness run; 4/300 checks failed due to
  test typos (loss sign and isolated z compared with 0 instead of the exact
  isolated response); 296/300 passed.
- a010 PASS: Layer-1 harness v2, 300/300, exit code now 1 on any failure.
- a011 PASS: Layer-2 production, 31/31 runs COMPLETED.
- a012 FAIL: Layer-2 gate evaluation, KeyError on descriptive case_id and a
  mirror transform bug for polar force; sealed and preserved.
- a013 PASS: Layer-2 gate evaluation v2 COMPLETED exit 0: 303 rows,
  264 PASS, 22 FAIL, 14 INSUFFICIENT, 3 INFO.
- a014 PASS with 6 retained gate FAIL: corrective Q4F controls on a
  non-contacting tetrahedron, G4 grid extension, full analysis and 20 figure
  files; 20/20 runs COMPLETED; A7 81 rows 75 PASS 6 FAIL (wrong signed
  prediction, kept as FAIL).
- a015 this handoff (report only, no new simulation or analysis).

## Method

### Stage 1

Corrected time-weighted RMS (a003): E_tw = sqrt( (1/T) integral_0^T
(1/m) sum_j (y_j^a - y_j^b)^2 dt ), trapezoid over the actual common nominal
intervals with endpoint half weights, T = t_last - t_first, m = 9 for x, v, w
and m = 3 for z, no interpolation, invalid samples raise and never return
zero as a pass. Twelve unit tests include constant, zero, non-uniform ramp,
known nonlinear sequence, consistent duplicate, two-sample, two-component and
five invalid inputs.

F-family (a005/a006): scheme C (T009 a010 engine) plus the T009 candidate
friction rate screen k * Lambda_f <= lim_friction, all physics, material
parameters, regularisation, contact switch, Newton 1e-12 and original screens
unchanged. F-A: g3 lim 1.0, identical to sealed T009 a010 c_g3; F-B: g3
lim 0.5; F-C: g3 lim 0.25; F-D: g4 lim 0.5. Each ran a short 0.3125 ms phase
first; the full 5 ms phase ran only after the pre-registered phase gate. The
65-time exact nominal grid is the primary evidence because linear
interpolation from g7 has a noise floor near 1.8e-5 in w, comparable to the
smallest F-B vs F-C differences; fine-grid values are supplemental. The
pre-registered verdict uses magnitude (R_mag), trend under halving
(R_trend) and reference agreement (R_ref).

Precondition audit (a007/a008): six pre-registered items on corrected TW RMS,
unchanged T009-A conclusions, original scheme-C health, T009-C coincidence
quantification, T010 a005 run health, and the frozen four-particle
pre-registration.

### Stage 2

Solver: physicsN.py / engineN.py generalize the validated three-particle core
to N <= 4. Every unordered pair is enumerated once; each particle accumulates
all incident pair contributions; one joint implicit-midpoint /
discrete-gradient Newton solve handles 7N unknowns (N=4 gives 28: velocities
v, spins w, internal coordinates z; positions follow the midpoint kinematic
relation). There is no sequential pair update. Mechanical stiffness and
internal response local bounds include all neighbours and were checked
against full matrices and finite differences. Original scheme-C physics and
material law are unchanged: h=0.025, lambda=0.12, rho=8.0, K=20000.0,
Gamma=0.25, delta=0.2, mu=0.65, eps=0.005; m=5.2359878e-4, I=1.3089969e-7,
volume 4*pi*h^3/3, cn=0.5*h^2*sqrt(rho*K); Newton tol 1e-12, event location
max depth 10, 16 extra bisections. Materials MAT_S = [b,chi,eta,kappa] =
[0.5,0.8,1.2,1.0] and MAT_D = [0.5,0.5,0.6,2.0].

Grids G1..G4: k = 0.01/32 = 3.125e-4, 1.5625e-4, 7.8125e-5, and
0.01/256 = 3.90625e-5; omega and lambda limits are 640*k and relative-motion
limit is 8*k (G4: 0.025, 0.025, 3.125e-4). Legacy tolerances: x 1e-5, v 1e-3,
w 1e-2, z 1e-5; early window [0, 3.125e-4] s; full window [0, 0.005] s.

Cases (TET(edge) is a regular tetrahedron with vertices s*(1,1,1),
(1,-1,-1), (-1,1,-1), (-1,-1,1), s = edge/(2*sqrt(2))):
Q1 symmetric contraction TET(0.048), v_i = -0.12*x_i/|x_i|, w=0, z=0, MAT_S,
u=0. Q2 single-vertex asymmetric compression, base equilateral with edge
0.048, lateral edges 0.047, apex velocity (0,0,-0.18), base inward radial
0.06 plus up 0.06, u=0, MAT_S. Q3 same-material uniform broadcast TET(0.048),
v=w=z=0, MAT_S, u=+0.15. Q4 2x2 material-broadcast design TET(0.048),
v=w=z=0, gamma ones: S0 all MAT_S u=0; S1 all MAT_S u=0.15; D0 p0,p1 MAT_S
and p2,p3 MAT_D u=0; D1 same assignment u=0.15. Q5 friction and spin pressure
TET(0.048), prescribed translational and spin velocities, z=0, MAT_S, u=0.
Invariance runs on Q1 at G2: translation, rotation, mirror, permutation
forward and reverse. Cost baseline at G2: N=2, N=3, N=4. Corrective Q4F
controls added in a014 use TET(0.062) (q=1.24, non-contacting) with the same
four material/drive subcases S0F, S1F, D0F, D1F at G1, G2, G3, testing the
author-model internal response when no pair interacts.

Layer-1 gates: L1a static comparison against author material.internal on SQ
and SQ2 (force, moment, rate, energy, loss, power, grad, drive, pair
decomposition, finite-difference gradients); L1b local bounds versus full
matrices on 50 seeded random four-particle states; L1c single-step
conservation on SQ, SQ2 and Q5 initial state at k=G2 and k/8; L1d N=4 versus
physics3 single step and 5 ms G3 runs vs fresh and sealed N=3.

Layer-2 gates: A1 solver state; A2 energy/work ledger normalized gap
<= 1e-10 and momentum/angular momentum drift <= 1e-6 relative; A3 case
symmetry per grid; A4 static and single-step invariance under 24 permutations
plus translate/rotate/mirror, and continuous G2 invariance for five
transforms; A5/A5' grid convergence for plain and corrected TW RMS (full and
early) within legacy tolerances; A6 Q4 qualitative relations; A7 Q4F exact
static and radius-only response versus the exact isolated ODE
z_iso(t) = chi*gamma*u/kappa * (1 - exp(-kappa*t/eta)).

## Expected vs observed

Stage 1:
- Corrected TW RMS (a003): 12/12 unit tests pass; reviewer targets reproduced
  for g6 vs g7 w: ordinary 0.00096501078772514106, early 0.0038041202212234304,
  weighted 0.00096595246705405901 (relative < 1e-12). Recomputed 180 a011 rows,
  384 a004 rows, 96 a007 rows and 40 a013 rows; plain RMS matches old tables to
  <= 1e-15; no primary acceptance flag changed; 8 secondary informational
  rms_tw decisions in a011 flip under the corrected value; no pre-registered
  acceptance used rms_tw.
- Actual steps (a004): T009-C c_g3 used 2836 accepted substeps, median
  6.10e-7 s, mean 1.76e-6 s, min 9.54e-9 s, only 39 at the grid cap; c_g4 used
  2877. c_g3 and c_g4 intervals coincide 122/122 through 7.8125e-5 s, 860/890
  through 3.125e-4 s (common duration 96.6 percent), and 2681 intervals over
  the full run (93-94 percent of duration). Friction dominates triggers:
  c_g3 pre-screen 2727 rows = 2703 friction-only + 23 both + 1 original-only;
  2732 friction splits. Reconstructing the friction rate from stored stage
  columns matches stored values to 6.5e-16 relative.
- F-family (a005/a006): 7/7 runs COMPLETED, harness wall 534.1 s, max Newton
  residual 9.993e-13, min d 0.0460, max |z| 0.0926, |dP| 2.14e-15,
  |dL| 2.02e-17. Full 5 ms: F-A 2836 substeps, mean k 1.76e-6, wall 73.12 s;
  F-B 5582, 8.957e-7, 105.27 s; F-C 11078, 4.513e-7, 197.76 s; F-D 5623,
  8.892e-7, 94.26 s. Ratios vs F-A: F-B 1.97x substeps and 1.44x wall; F-C
  3.91x and 2.70x; F-D 1.98x and 1.29x. Reference g6 737 substeps 10.09 s,
  g7 1434 substeps 19.48 s.
  Verdict: NOT_CONVERGED (R_mag True, R_ref True, R_trend False). Halving
  lim_friction from 0.5 to 0.25 changes full fine plain RMS by ratios
  x 0.851, v 0.696, w 0.671, z 0.714 (threshold 0.60; not halved); on the
  exact nominal grid ratios are x 0.854, v 1.280, w 1.299, z 0.813. Yet both
  F-B and F-C lie inside all legacy tolerances relative to g7: nominal grid
  F-B vs g7 x 2.64e-9, v 4.18e-7, w 5.34e-5, z 1.15e-7; F-C vs g7 x 2.42e-9,
  v 1.66e-7, w 3.65e-5, z 1.14e-7; F-B vs F-C x 6.24e-10, v 3.05e-7,
  w 3.06e-5, z 4.66e-10; F-B vs F-D w 2.34e-13. Contact exit times (0.001674,
  0.001677, 0.001805 s) and cutoff exit (0.004956 s) agree to all printed
  digits across F-A..F-D, g6 and g7; total dissipation per pair agrees to five
  digits. No accepted step had maximum pair slip < 1e-4 (slip stays
  0.12-0.28), so near-zero-slip cost of the limiter is UNOBSERVED, not zero.
- Preconditions: a008 reported met 5, pending 1, not_met 0; the sixth item was
  satisfied by freezing the four-particle pre-registration in a009 before any
  N=4 run, so all six preconditions were met before Layer-2 execution.

Stage 2:
- Layer-1 (a010): L1_DONE checks 300 failed 0, exit 0. Static quantities vs
  author material.internal rel diff <= 5.9e-16 on SQ and SQ2 (loss exactly
  0.0 / 4.1e-16); finite-difference force 5.6e-11 / 4.1e-11, grad_z 4.2e-9 /
  5.8e-9. Bounds on 50 seeded random states: omega_full/omega_loc
  1.0000000000000002, rho/lambda_loc 1.0, mechanical Hessian vs FD 2.79e-11.
  Single-step conservation 84/84; worst force sum 1.2e-16 relative, torque sum
  1.0e-16, ledger gap/work 1.6e-14, pair-order difference 4.0e-14. Degeneracy
  single step N4 vs physics3: x 6.8e-21, v 2.8e-16, w 6.2e-15, z 8.7e-16;
  isolated fourth particle x, v, w exactly 0 and z vs exact z_iso(k) relative
  3.535e-10. 5 ms G3: N4 125 substeps 7.24 s, fresh N3 125 substeps 3.02 s;
  N4 first three vs fresh N3 and sealed T009 a002 g3 plain/TW RMS x 1.17e-16,
  v 6.9e-14, w 2.3e-13, z 8.4e-15; isolated fourth z final vs z_iso(0.005)
  relative 2.350e-10.
- Layer-2 production (a011): 31/31 runs COMPLETED, harness wall 122.3 s.
  Substeps at G1/G2/G3 for the eight main cases: Q1 39/66/121; Q2 51/80/139;
  Q3 37/64/118; Q4_S0 37/64/118; Q4_S1 37/64/118; Q4_D0 54/83/137; Q4_D1
  54/83/137; Q5 73/105/163. Q5 initial slip magnitudes 0.27523, 0.08831,
  0.26195 > 1e-3. Global max Newton scaled residual 9.68e-13; min distance
  0.04699; max |z| 0.05265; max ledger gap 1.05e-14. All Q1 and Q4_S0 start
  at q=0.96 with all six pairs in contact; each N=4 main run records six
  contact exits and zero cutoff entries.
- Gate evaluation (a013): 303 rows, 264 PASS, 22 FAIL, 14 INSUFFICIENT,
  3 INFO. A1 31/31. A2 30/31: only COST_N2 normalized gap 1.317e-10 > 1e-10
  with absolute gap 2.66e-15; all four-particle runs normalized gap <= 4.90e-11
  and P/L drift at round-off. A3: Q1 all pass (edge spread <= 3.53e-14, |COM|
  <= 1.38e-17, |P|/P_scale <= 2.94e-14, |L|/L_scale <= 2.81e-19, max |w|
  2.23e-12, z spread <= 1.22e-14, six exit times identical, six simultaneous
  contacts); Q2 all pass (base edge spread <= 1.06e-13, lateral <= 3.14e-14,
  COM_xy <= 2.60e-18 m, apex xy <= 1.51e-16 m); Q5 6/6 pairs D_ct > 0 at every
  grid; Q3 and Q4_S1 fail only the pre-registered W_drive > 0 gate because
  W_drive = -7.9407e-7 J at all grids (u=0.15 is weaker than the contact
  z-gradient at q=0.96, so the drive absorbs work), while z/edge/P/L/equal
  work all pass and Q3 equals S1 to 0.0; Q4_S0 fails the static gate
  (max displacement 5.13e-3 m, max |z| 0.0276; |w| <= 5.5e-13 passes);
  Q4_D0 fails the static gate (displacement 5.02e-3 m, |w| 0.368, max |z|
  0.0526) because q=0.96 is not an equilibrium and the material-dependent
  internal response acts without drive. The 22 FAIL rows are exactly the
  10 W_drive rows and 12 static rows from these two false design premises;
  they are not solver, conservation or symmetry defects. A4 72/72 static and
  single-step, 20/20 continuous invariance (max relative 8.5e-14; continuous
  plain RMS e.g. rotate x 4.1e-16, v 1.52e-13, w 1.47e-12, z 7.67e-14).
  A5 56/64: 8 rows (14 gate entries) INSUFFICIENT, all early-window dominated:
  Q2 w G1-G2 0.121/0.295 and G2-G3 0.0185/0.0610, Q2 v G1-G2 full 1.86e-3 and
  early 4.50e-3, Q5 w 0.104/0.201 and 0.0285/0.0909, Q5 v G1-G2 full 1.01e-3
  and early 1.93e-3, Q4_D0 and Q4_D1 z G1-G2 full 1.06e-5 (early passes,
  G2-G3 passes). A6 all pass: D1 z_S - z_D = +0.02312, six-edge relative
  spread 3.10e-3, e01 vs PQ mean 1.57e-3, e23 vs PQ mean 1.53e-3, S1 edge
  spread <= 6.8e-14. Q3 vs Q4_S1 exactly 0.0 at all grids.
- a014 extension: 20/20 runs COMPLETED, harness wall 94.5 s. G4 main runs:
  Q1 230 substeps 9.25 s; Q2 256 / 14.95 s; Q3 224 / 9.46 s; Q4_S0 224 /
  8.98 s; Q4_S1 224 / 9.71 s; Q4_D0 243 / 11.01 s; Q4_D1 243 / 11.69 s;
  Q5 272 / 12.95 s. Q4F runs on TET(0.062): q_min 1.239908-1.240000 at all
  nominal nodes (no pair in interaction range); 16/32/64 substeps at G1/G2/G3,
  zero splits, wall 0.05-1.54 s. A5' G3-G4: 32 rows, 30 SUFFICIENT and 2
  INSUFFICIENT. All full-window fields now pass legacy tolerances, including
  Q2 w 6.370e-3, Q5 w 6.904e-3, Q4_D0 z 7.106e-7, Q4_D1 z 7.082e-7, Q2 v
  9.775e-5, Q5 v 7.081e-5, x 3.7e-8 to 6.7e-8. Only early-window w remains
  insufficient: Q2 2.293e-2 and Q5 2.487e-2 vs 1e-2. Trend of
  max(full, early)/tolerance for Q2 w: 12.14 (G1-G2), 6.10 (G2-G3), 2.29
  (G3-G4); for Q5 w: 20.1, 9.09, 2.49. A7 Q4F: 81 rows, 75 PASS, 6 FAIL.
  S0F and D0F (u=0) are exactly static: displacement, |w|, |z|, W_drive all
  0.0 at G1-G3. S1F (all MAT_S, u=0.15): displacement 0, |w| 0, z group spread
  0, z_final +4.989597788e-4 on all four particles, r - h +1.4969 um, W_drive
  1.567528e-8 J, per-particle 3.918821e-9 J equal (spread 0.0), final z vs
  exact isolated ODE relative error 5.7e-9 / 1.5e-9 / 4.4e-10 at G1/G2/G3.
  D1F (p0,p1 MAT_S; p2,p3 MAT_D; u=0.15): displacement 0, |w| 0, within-group
  z spread 0, z_S +4.989598e-4, z_D +6.198205e-4, r_S - h +1.4969 um,
  r_D - h +1.8595 um, W_drive 1.392272e-8 J, z vs exact ODE relative 5.7e-9
  (S) and 9.0e-8 (D) at G1. The 6 FAIL rows are all the signed gates
  zS_minus_zD = -1.2086e-4 (limit > 1e-6) and rS_minus_rD = -3.6261e-7 m at
  G1, G2, G3. Cause: the pre-registration predicted z_S > z_D by analogy with
  the contacting D1, but for an isolated particle the short-time slope
  dz/dt(0) = chi*u/eta is 0.100 /s for MAT_S and 0.125 /s for MAT_D, so over
  5 ms MAT_D rises slightly more; the observed z values match the exact ODE.
  The signed prediction was wrong, the physics is correct; the FAIL rows are
  kept and the corrected two-sided reading is reported here.
- Cost baseline (G2, N=2/3/4): unknowns 14/21/28; active pairs 1/3/6; substeps
  57/54/66; splits 25/22/34 (pre-screen rejects 15/12/24, recorded
  event-switch splits 0/0/0); solve calls 67/64/76; Newton iterations
  107/122/159; Jacobian builds 107/122/159; FD Jacobian columns
  1498/2562/4452; residual-evaluation lower bound 1672/2748/4687; wall
  0.2445/0.8403/2.6750 s; wall per substep 4.29/15.56/40.53 ms; wall per
  simulated second 48.9/168.1/535.0 s. Contact and screening sub-costs were
  not separately timed (unobserved).
- Figures: 19 static SVG plus replay.html in a014/data/figures: Q1 and Q2
  wireframe states, Q3 vs Q4 edge histograms over time, Q4 edge splitting,
  Q1 mean edge per grid, volume/height/base-area vs time, Q4 final edge
  lengths, z and radius change, Q5 spins, friction power, torque on p0, cost
  counters, wall cost, refinement error trend, anim_Q1_g3.svg (65 nominal
  frames, 6.5 s loop), and replay.html (Q1, Q2, Q4_D1, Q4_D1F; slider, edge
  table, V_s, z, true scale with 20 mm scale bar). No magnification is used
  in any figure; deformed displays are true-scale and labelled.

## First discrepancy

T010 started from a reporting defect, not a solver defect: T009 a011
analyze_part5 squared the spatial mean difference (already squared) through
interp_exact_sq, so reported rms_tw was the square root of a double-squared
integrand. The corrected definition and independent recomputation are in
a003; no historical verdict depends on rms_tw.

In Stage 2 the first apparent failures were also false pre-registered
physical premises or a wrong signed prediction, not solver errors:
(1) TET(0.048) has q=0.96 < 1, so it is not a static equilibrium even with
u=0: contact forces and the contact z-gradient act from t=0, and S0/D0 relax
with material-dependent z response; (2) u=+0.15 at q=0.96 is weaker than the
contact z-gradient, so z decreases and the drive field absorbs work
(W_drive < 0); (3) for isolated particles at short time dz/dt(0) = chi*u/eta
is larger for MAT_D (0.125 /s) than MAT_S (0.100 /s), opposite to the
contacting D1 ordering at 5 ms. All three were resolved by reasoning from the
author material law and confirmed by exact ODE values, energy/symmetry
relations and the corrective Q4F controls; no solver parameter was changed
and no tolerance was relaxed.

## Reproduce

Run from each attempt directory with the locked interpreter and
PYTHONDONTWRITEBYTECODE=1:
- a003: python -B src/fix_weighted_rms.py
- a004: python -B src/audit_steps.py
- a005: python -B src/run_f.py
- a006: python -B src/analyze_f.py
- a007/a008: python -B src/check_preconditions.py
- a010: python -B src/test_layer1.py
- a011: python -B src/run_layer2.py
- a013: python -B src/analyze_gates.py
- a014: python -B src/run_ext.py ; python -B src/analyze_ext.py ;
  python -B src/make_figures.py
All attempts have SHA256SUMS.txt verified with sha256sum -c. Note: a010
l1_summary.json internally prints attempt label "a009" and run labels
a009_L1d_N4 / a009_L1d_N3fresh; this is a copied label artifact only, the
directory and manifest are a010. Frozen hashes are in each data/code_hashes.json
and code_snapshot; a014 analysis scripts are hashed separately in
data/code_hashes_analysis.json after simulation freeze and before execution.

## Evidence

Stage 1: a003 data tables and summary.md; a004 step_overlap, step_distribution,
step_histogram, split_triggers, friction_reconstruction, binding_constraint
tables and 1 SVG; a005 data/runs raw run files and f_runs_index.csv; a006
comparison tables and 7 SVG; a008 precondition audit CSV.
Stage 2: a010 l1_summary.json and Layer-1 tables; a011 l2_runs_index.csv,
l2_prechecks.csv, raw run CSVs and _summary_core.json / _events.json for 31
runs; a013 a1_solver.csv, a2_conservation.csv, a3_symmetry.csv, a4_static.csv,
a4_continuous.csv, a5_grid_convergence.csv, a6_q4.csv, geom_final.csv,
gates.csv, summary_gates.json; a014 a5_g3g4.csv, a7_q4f.csv, q4f_final.csv,
q5_pairs.csv (690 rows), q5_pair_totals.csv (18 rows), 32 geom_<case>_g*.csv,
cost.csv, merged_status.json, and 20 files in data/figures.
Manifests: manifest_index.md lists sha256 and file counts for a001-a014 and
this a015.

## Eleven-question annex (evidence class tagged)

1. TW RMS correction [OBSERVED]: double-squaring bug fixed in a003; 12/12
   tests; reviewer targets reproduced to < 1e-12; 700 rows recomputed; primary
   flags unchanged; 8 secondary informational flips.
2. F-family under true refinement [OBSERVED]: accepted steps really shrink
   (F-A 890 -> F-B 1775 -> F-C 3548 in the short window; full runs 2836 /
   5582 / 11078); all F runs and comparisons to g7 sit inside legacy
   tolerances; pre-registered verdict is NOT_CONVERGED because the difference
   does not halve with lim_friction.
3. Four-particle runs [OBSERVED]: 31 + 20 = 51 production/extension runs all
   COMPLETED; max Newton residual 9.68e-13 (production); min distance 0.04699
   > 3.5 h; max |z| 0.05265.
4. Six pairs simultaneous [OBSERVED]: every unordered pair enumerated once;
   all N=4 runs include six contacting pairs at t=0; A1-A4, conservation and
   invariance pass at round-off (A4 max relative 8.5e-14; four-particle A2
   normalized gap <= 4.90e-11).
5. Same broadcast symmetry [OBSERVED + DERIVATION]: Q3/Q4_S1 remain symmetric
   in z, edges, momentum and equal per-particle drive work to round-off, but
   at q=0.96 u=0.15 is weaker than the contact gradient, so W_drive =
   -7.9407e-7 J (drive absorbs work) and the structure deforms globally; Q3
   and Q4_S1 are identical. Non-contacting S1F is an exact uniform expansion
   (r - h = +1.4969 um, z = exact isolated response).
6. Heterogeneous material [OBSERVED]: contacting D1 separates particles by
   material (z_S - z_D = +0.02312, six-edge relative spread 3.10e-3, edge vs
   PQ differences ~1.5e-3); non-contacting D1F shows opposite short-time
   ordering (z_D > z_S by 1.2086e-4, r_D > r_S by 0.363 um) because
   chi/eta differs, with both matching the exact ODE.
7. Radius vs position [DERIVATION from OBSERVED quantities]: edge length is
   r_i + r_j with r = h*exp(lambda*z), so changes combine radius change from
   z (for S1F uniform scale only) and vertex-position change (contact
   compression/relaxation in Q1-Q5, D1); the analysis tables separate them via
   edge lengths, z, radii and COM.
8. Cost [OBSERVED]: at G2 N=2/3/4 use 14/21/28 unknowns, 1/3/6 pairs, 57/54/66
   substeps, 107/122/159 Newton iterations, 1498/2562/4452 FD columns, wall
   0.2445/0.8403/2.6750 s; per substep 4.29/15.56/40.53 ms; per simulated
   second 48.9/168.1/535.0 s. Contact and screening sub-costs not timed.
9. New numerical/physical issues [OBSERVED]: a009 harness typos; a012 gate
   harness bugs; COST_N2 normalized gap 1.317e-10 just over 1e-10 with
   absolute 2.66e-15; early-window w remains 2.29x (Q2) and 2.49x (Q5) the
   legacy tolerance at G3-G4; q=0.96 is not static; u=0.15 at q=0.96 gives
   negative drive work; Q4F signed expectation wrong; residual-evaluation
   count is a lower bound; contact/screen sub-cost unobserved.
10. Eight particles [UNKNOWN]: only N <= 4 was implemented and validated; cost
    grows from 1 to 3 to 6 pairs and per-substep wall grows 4.29 -> 15.56 ->
    40.53 ms; no N=8 run, no convergence claim for N=8. Further work is
    needed before any eight-particle statement.
11. Suggested next research [INFERENCE]: early-time spin transient step
    control / adaptive local step size for the early window; event location
    in the contact phase; a cost model separating screening, contact and
    Newton work; heterogeneous radius-driven deformation versus contact
    network effects; controlled extension beyond four particles.

## Limits and open items

- No tolerance was relaxed, no difficult case deleted, no registered duration
  shortened, no failure removed. a014 A7 keeps 6 FAIL rows for the wrong
  signed prediction; a013 keeps 22 FAIL rows for false design premises and 14
  INSUFFICIENT rows for early-window coverage.
- T008 all_layer2_pass remains False; T009-C remains NOT_CONVERGED as a
  standalone reference, while original scheme C is the formal method used in
  Stage 2. T009 and T010 do not amend any formal manuscript claim.
- Early-window spin coverage at the legacy 1e-2 tolerance is still open at
  G3-G4; only full-window fields pass at the finest pair.
- N <= 4 only; no eight-particle, robot motion, morphology, reward or
  mechanism-discovery result.

## Question for Omar

1. The a014 A7 D1F signed gates are kept as FAIL because the pre-registered
   sign was wrong; the exact isolated ODE gives z_D > z_S at 5 ms. Do you
   accept reporting this as a two-sided material-dependent response in the
   final manuscript without converting the FAIL to PASS?
2. Early-window w error is still 2.29x (Q2) and 2.49x (Q5) above 1e-2 at the
   G3-G4 pair, while all full-window fields pass. Should this stay recorded as
   an open coverage limitation, or do you require further refinement or
   adaptive early-time control before four-particle claims are used?
3. Q3/S1 negative drive work and S0/D0 non-static response follow from the
   author material law and contact geometry (q=0.96). Confirm that these are
   reported as observed physics rather than method failures.
4. Confirm that the scope boundary (N <= 4 only, no eight-particle claim, no
   robot motion search or morphology optimisation) is acceptable for T010.
5. Confirm that the formal method remains original scheme C, T009-C stays
   NOT_CONVERGED, and T008 all_layer2_pass remains False.
