# T009 handoff: three-particle multi-contact friction and spin accuracy and time-step control

## Question

T008 left exp5_friction_spin failing the Layer 2 grid-convergence gate (g3-g4
spin RMS 0.06629 > 0.01). T009 asks: does continued uniform refinement
eventually satisfy the original tolerances; is the error concentrated in a
very early time interval not resolved by the original 17 samples; how do
friction, initial spin, initial compression and multiple contacts contribute;
does the formal manuscript time-step control miss a velocity-dependent
frictional/rotational rate; and can that accuracy be reached at lower cost
with an adaptive local step control without changing material physics.

## Source

Ledger entries E000294-E000352 (T009), in particular E000232, E000279-E000293.
Read-only inputs: T008 a005 (params, src, runs), a008, a009, review_gpt_01,
author manuscript appendices B and I. T008 all_layer2_pass = False is
unchanged; no T006/T007/T008 file, author code or manuscript was modified.

Attempt map (all sealed, SHA256 manifests in manifest_index.md):
a001 exp6 signed-work errata; a002 Part 1 g3-g7 reference; a003 Part 2 early
analysis; a004 Part 3 controls; a005-a007 cross control S1F2; a008 Part 4
control-formula audit; a009-a010 Part 5 strategies; a011 Part 5/9 analysis;
a012-a013 Part 10 regression; a014 this handoff.

## Method

Scheme C (T008 a005 engine, Newton 1e-12, 16 extra bisections, event location,
energy/momentum ledgers) was extended only for the candidate: engine3_fric.py
adds the local dissipative rate bound
Lambda_f = max_i sum_{j incident i} [ mu*N_ij/sqrt(|w_t_ij|^2+eps^2) *
(2/m + |a_bi|^2/I + |a_bj|^2/I) + cnd_ij * 2/m ],
derived from the formal friction law (appendix B) and the generalized force
Jacobian J = -L^T (Df/Dw) L, checked against independent central finite
differences (relative Frobenius error 1e-10 to 2e-9). The extra screen
k*Lambda_f <= 1.0 is applied at the existing pre-screen and post-screen; the
threshold comes from the implicit midpoint amplification factor
R = (1-x/2)/(1+x/2) with x = k*Lambda (x<=1 gives |R| in [1/3,1], no sign
oscillation, local amplitude error about 3.5 percent). No material law,
regularisation eps, contact switch, tolerance or original screen was changed
and nothing was fitted to any case. Rejected candidates never commit.
Part 3 controls: F1 mu=0, F2 mu=0.325, S1 initial spin 0, S2 spin halved,
C1 initial compression halved by rigid geometry reconstruction, P1 pair 01
only with particle 2 inert at (0,0,0.5), F1S1 and cross S1F2.

## Expected vs observed

- Uniform refinement (T009-A): g3-g5 fail early S1 spin; g6 passes dense and
  early (dense w 9.65e-4, early w 3.80e-3; v 9.48e-6 / 3.72e-5); g7 is the
  provisional reference with dense w 9.65e-4 and early w 3.80e-3 relative to
  g6 and historical 17-point w 1.82e-5. g3/g4 reproduce T008 exactly (max
  state difference 0.0).
- Early concentration (Part 2): dense RMS differences vs g7 for pairs 45, 56,
  67 put 99.0-99.9 percent of the squared difference in the first 0.3125 ms
  (time share close to sample share, so it is not a sampling artefact); 10 of
  12 pair-field global maxima lie before 3.125e-4 s (max |dw| 1.09 at
  7.8125e-5 s). The historical 17-point first-sample shares reproduce
  0.757107 (v) and 0.746091 (w) but drop to 0.089 / 0.090 of the dense sum
  once refined. g7 shows four spin-component sign reversals within a single
  4.883e-6 step, max angular acceleration 1.164e5 rad/s2 at t=0, slip below
  eps from 2.93e-5 s, torque cancellation peaks 0.48/0.80/0.97 and three
  contact exits at 1.67-1.81 ms. Total energy is conserved to 6.9e-10 J while
  translational/spin kinetic components differ by 3.7e-8 J at 2.93e-5 s.
- Controls (Part 3): mu=0 makes spin differences 1e-16 (necessary for spin
  error) and shrinks velocity error 40-150x but not to zero; zero initial spin
  leaves 48-83 percent of early error; half compression leaves 17-31 percent;
  single pair 01 gives 22-95 percent; S1F2 early ratio versus product of F2
  and S1 ratios is 1.80-2.00 at pair 45 and 0.90-1.08 at pair 56/67, i.e.
  non-multiplicative coupling. No single factor is claimed as unique cause.
- Control formula (Part 4): the original three screens contain no
  velocity-dependent dissipation. Lambda_f is 1.6e6 /s at 2.93e-5 s and
  1.78e6 /s at 7.8e-5 s, versus omega_loc about 1e3 and lambda_loc about 1e2;
  39-48 percent of accepted substeps exceed k*Lambda_f > 0.2 at every grid;
  68 percent of Lambda_f at t=0 comes from rotational inertia; at low slip
  kf = mu*N/eps is 28-58x the high-slip value. Pointwise evaluations are not
  interval upper bounds; the 0.2 threshold would force steps 8-40x smaller
  than g7, far stricter than the tolerance needs.
- Strategies (Part 5/9): all of A g6, B g3/g4 and C g3/g4 pass the
  pre-registered primary accuracy gate. C is grid-converged: c_g3 vs c_g4
  dense w 2.3e-13, v 2.2e-8, early differences 0; its difference from g7
  (dense w 7.1e-5, early w 1.2e-4) is g7 residual error, within tolerance.
  Cost: A g6 737 substeps 10.09 s; A g7 1434 / 19.48 s; B g3 485 / 11.74 s;
  B g4 549 / 12.42 s; C g3 2836 / 73.12 s; C g4 2877 / 70.99 s. At equal
  accuracy g6 is cheapest; C costs 3.6-3.8x g7 wall and about 7x g6 wall, so
  it is not a low-cost replacement at the 1e-2 spin tolerance.
- Regression (Part 10): exp2 mirror residual 1.4e-15/3.6e-13/0/2.4e-13 and
  exp4 C3 residual 9.6e-14/1.2e-11/7.9e-10/3.3e-13 (all within T008 symmetry
  gates); exp1 distant particle exactly inert, candidate g3 vs baseline g3
  dense w 6.0e-5; exp6 candidate g3 bit-identical to baseline g3 (bound never
  binds) and g2-g3 difference equals baseline (w 2.0e-6); new pre-frozen R1
  asymmetric friction-spin case has baseline g3-g4 dense w 7.0e-2, early w
  2.26e-1 while candidate g3-g4 dense w 3.8e-13, early 0, with 1372
  all-three-contact substeps and spin 24.84. All energy/gap/state gates pass.
  Cost on ordinary scenarios 1.0-2.0x substeps and 1.1-3.2x wall; wall flags
  (>3x) trigger on exp4 (3.22x) and exp1 (3.07x); exp2/exp4 zero-slip cases
  pay 1.6-1.8x substeps for a conservative low-slip bound (mu*N/eps) with
  zero tangential work. exp6 Newton failed candidates equal the baseline's
  (10 at g2, 6 at g3): no new failures, but the strict zero-failure clause
  is flagged.

## First discrepancy

T008 exp5 g3-g4 spin RMS 0.06629 > 0.01 (E000283, E000292). T009 localises it
to the first ~0.3 ms, where the regularised friction Jacobian is stiff
(k*Lambda_f up to 8.7 at g7 and up to 55 at node level g3), and shows that
uniform refinement needs g6 (k = 9.765625e-6) before the early S1 spin RMS
falls below 1e-2; the g7 reference itself still carries about 1.2e-4 residual
early spin RMS relative to the C-converged solution. T008 all_layer2_pass
remains False throughout.

## Reproduce

Locked interpreter: the T002 a003 virtualenv python recorded in WORKBUDDY.md;
always run with -B and PYTHONDONTWRITEBYTECODE=1 and cwd set to the attempt
directory (attempt_root reads cwd).
- a002: python -B src/run_p1.py ; python -B src/analyze_p1.py
- a003: python -B src/analyze_early.py
- a004: python -B src/run_p3.py ; python -B src/analyze_p3.py
- a007: python -B src/analyze_p3.py (cross S1F2 analysis)
- a008: python -B src/audit_controls.py
- a010: python -B src/run_part5.py
- a011: python -B src/analyze_part5.py
- a012: python -B src/run_regress.py
- a013: python -B src/analyze_regress.py
All frozen hashes are stored in each attempt's data/code_hashes.json and
code_snapshot. Every attempt has SHA256SUMS.txt verified with sha256sum -c.

## Evidence

Part 1: a002 tables (p1_convergence_long/summary, run checks) and summary.md.
Part 2: a003 tables early_17point_samples/summary, early_segment_diffs,
g7_series, segment_ledger_by_grid, energy_state_compare, 9 SVG figures.
Part 3: a004 p3_convergence_summary, p3_early_compare, p3_coverage,
p3_run_checks; a007 cross results.
Part 4: a008 formula_audit.md, rate_profile_g7.csv, jacobian_check.csv,
dg_eigen_check.csv, rate_summary.json, 2 SVG figures.
Part 5/9: a011 p5_accuracy_summary.csv, p5_accuracy_long.csv, p5_cost.csv,
p5_energy_terms.csv, p5_event_times.csv, p5_summary.json, 4 SVG figures;
a010 raw runs.
Part 10: a013 regress_checks.csv (117 checks, 4 flagged), regress_symmetry.csv,
regress_two_particle.csv, regress_cost.csv, regress_accuracy.csv,
regress_health.csv, 4 SVG figures; a012 raw runs.
Manifests: manifest_index.md lists sha256 and file counts for a001-a013.

## Question for Omar

1. Is the conservative low-slip dissipation bound (kf = mu*N/eps, which adds
   1.6-1.8x substeps in exactly zero-slip symmetric cases) acceptable, or
   should the candidate screen be refined (e.g. slip-aware curvature or a
   nonlinear force-based step control) before any general claim?
2. Given that uniform g6 already meets the 1e-2 spin tolerance at 10 s while
   the friction-aware candidate costs 71-73 s, do you regard T009-C as a
   diagnostic/research candidate rather than a practical replacement?
3. Should the g7 provisional reference be superseded by a C-converged
   reference (c_g3/c_g4 agree to 1e-13) in any later task, and do you confirm
   that T008 all_layer2_pass stays False?
