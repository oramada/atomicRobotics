# T010 overall summary

Task: T010 T009 numerical validation closure and minimal 3D four-particle
structure validation. Two stages, attempts a001-a014 plus this handoff a015;
ledger entries E000367-E000421. T008 all_layer2_pass remains False; no
T006/T007/T008/T009 file, review directory, author code or manuscript was
modified; no Git or Overleaf action; no dependency installed; maximum four
particles; no robot motion search, morphology optimisation, task reward or
mechanism discovery.

## Stage 1: T009 closure

1. Corrected time-weighted RMS (a001 FAIL unit-test expectation, a002 FAIL
   NameError, a003 PASS). The old helper squared an already squared spatial
   mean; the corrected definition integrates (1/m) sum_j (y_j^a - y_j^b)^2
   with endpoint half weights over actual common intervals. 12/12 unit tests
   and reviewer targets match: g6 vs g7 w ordinary 0.00096501078772514106,
   early 0.0038041202212234304, weighted 0.00096595246705405901. 180 a011,
   384 a004, 96 a007 and 40 a013 rows recomputed; plain RMS unchanged to
   <= 1e-15; no primary acceptance flag changed; 8 secondary informational
   TW decisions flipped; no acceptance ever used rms_tw.
2. Actual time-grid audit (a004). T009-C c_g3 used 2836 accepted substeps
   (median 6.10e-7 s, mean 1.76e-6 s, only 39 at the grid cap); c_g3 and c_g4
   share 122/122 intervals through 7.8125e-5 s, 860/890 through 0.0003125 s,
   2681 over the full run (93-94 percent of duration). Friction triggers
   dominate: 2732 friction splits at c_g3; reconstructed friction rate matches
   stored values to 6.5e-16 relative.
3. Friction-limit refinement (a005 7/7 runs COMPLETED, a006 analysis). F-A
   (lim 1.0, g3) 2836 substeps 73.12 s; F-B (0.5, g3) 5582, 105.27 s; F-C
   (0.25, g3) 11078, 197.76 s; F-D (0.5, g4) 5623, 94.26 s. Cost vs F-A:
   F-B 1.97x substeps / 1.44x wall, F-C 3.91x / 2.70x, F-D 1.98x / 1.29x.
   Pre-registered verdict NOT_CONVERGED (R_mag True, R_ref True, R_trend
   False): halving lim_friction 0.5 to 0.25 changes fine full plain RMS by
   ratios x 0.851, v 0.696, w 0.671, z 0.714 (threshold 0.60), nominal exact
   grid x 0.854, v 1.280, w 1.299, z 0.813. All F runs agree with g7 inside
   legacy tolerances; nominal F-B vs g7 x 2.64e-9 v 4.18e-7 w 5.34e-5
   z 1.15e-7; F-C vs g7 x 2.42e-9 v 1.66e-7 w 3.65e-5 z 1.14e-7; F-B vs F-C
   x 6.24e-10 v 3.05e-7 w 3.06e-5 z 4.66e-10. Contact exit times identical to
   all printed digits across F-A..F-D, g6, g7. Zero accepted steps had max
   pair slip < 1e-4 (slip 0.12-0.28): near-zero-slip cost is UNOBSERVED.
4. Preconditions (a007 FAIL predicate, a008 PASS). a008 met 5, pending 1,
   not_met 0; item 6 satisfied by freezing the four-particle pre-registration
   in a009 before any N=4 run. All six were satisfied before Layer 2.

## Stage 2: minimal 3D four-particle structure (N <= 4)

Solver: physicsN.py / engineN.py generalize the three-particle scheme-C core
to N <= 4: one unordered pair list, all incident contributions accumulated
per particle, one joint Newton solve of 7N unknowns (N=4: 28) with positions
slaved by the midpoint relation; no sequential pair updates; physics, material
parameters, regularisation, contact rules and formal scheme C unchanged.

5. Layer-1 validation (a009 FAIL test typos, a010 PASS 300/300). Static
   comparison vs author material.internal <= 5.9e-16; local/full bounds
   1.0000000000000002 and 1.0; FD Hessian 2.79e-11; single-step conservation
   84/84 (ledger gap/work 1.6e-14, pair order 4.0e-14); degeneracy N4 vs
   physics3 single step x 6.8e-21 v 2.8e-16 w 6.2e-15 z 8.7e-16, isolated z
   vs exact z_iso rel 3.535e-10; 5 ms G3 N4 125 substeps 7.24 s vs sealed
   T009 g3 x 1.17e-16 v 6.9e-14 w 2.3e-13 z 8.4e-15; isolated fourth z rel
   2.350e-10. Layer-2 allowed.
6. Layer-2 production (a011): 31/31 runs COMPLETED, harness wall 122.3 s.
   8 main cases at G1/G2/G3, 5 invariance runs at G2, N=2/3 cost runs at G2.
   Substeps G1/G2/G3: Q1 39/66/121; Q2 51/80/139; Q3 37/64/118; Q4_S0
   37/64/118; Q4_S1 37/64/118; Q4_D0 54/83/137; Q4_D1 54/83/137; Q5 73/105/163.
   Q5 initial slip 0.27523/0.08831/0.26195 > 1e-3. Global max Newton
   residual 9.68e-13; min distance 0.04699; max |z| 0.05265; max ledger gap
   1.05e-14. All Q1/Q4_S0 start with six contacts at q=0.96; each N=4 main
   run has six contact exits and zero cutoff entries.
7. Gate evaluation (a012 FAIL harness, a013 PASS): 303 rows, 264 PASS,
   22 FAIL, 14 INSUFFICIENT, 3 INFO. A1 31/31; A2 30/31 (COST_N2 normalized
   gap 1.317e-10 just over 1e-10 with absolute 2.66e-15; all four-particle
   runs <= 4.90e-11); A4 72/72 static and single-step, 20/20 continuous
   invariance (max relative 8.5e-14). A3 failures are two false premises:
   Q3/S1 W_drive = -7.9407e-7 J < 0 because u=0.15 is weaker than the contact
   z-gradient at q=0.96; S0/D0 are not static because TET(0.048) q=0.96 is
   not an equilibrium (S0 displacement 5.13e-3 m, z 0.0276; D0 displacement
   5.02e-3 m, |w| 0.368, z 0.0526). Q1/Q2 all symmetry checks pass (edge
   spreads <= 3.53e-14, momentum and angular momentum at round-off, six
   identical exit times); Q5 all 6 pairs D_ct > 0; Q3 equals S1 exactly; A6
   all pass (D1 z_S - z_D = +0.02312, edge spread 3.10e-3). A5 56/64, 8 rows
   (14 entries) INSUFFICIENT mostly early-window w for Q2/Q5, plus Q2 v
   G1-G2, Q5 v G1-G2 and Q4_D0/D1 z G1-G2. No tolerance relaxed.
8. Corrective controls and G4 extension (a014): 20/20 runs COMPLETED, harness
   wall 94.5 s. G4 (k = 3.90625e-5) main substeps: Q1 230, Q2 256, Q3 224,
   Q4_S0 224, Q4_S1 224, Q4_D0 243, Q4_D1 243, Q5 272. Q4F on TET(0.062):
   q_min 1.239908-1.240000 (non-contacting), 16/32/64 substeps at G1/G2/G3,
   zero splits. A5' G3-G4: 30/32 SUFFICIENT; all full-window fields pass
   (Q2 w 6.370e-3, Q5 w 6.904e-3, Q4_D0 z 7.106e-7, Q4_D1 z 7.082e-7, Q2 v
   9.775e-5, Q5 v 7.081e-5); only early-window w fails: Q2 2.293e-2, Q5
   2.487e-2 vs 1e-2. Trend max(full, early)/tol: Q2 w 12.14, 6.10, 2.29;
   Q5 w 20.1, 9.09, 2.49.
9. A7 Q4F controls: 81 rows, 75 PASS, 6 FAIL. S0F and D0F exactly static
   (displacement, w, z, W_drive all 0). S1F: displacement 0, w 0, z group
   spread 0, z = +4.989597788e-4 on all four, r - h = +1.4969 um, W_drive
   1.567528e-8 J equal per particle, z vs exact ODE rel 5.7e-9 / 1.5e-9 /
   4.4e-10. D1F: displacement 0, w 0, within-group z spread 0, z_S
   +4.989598e-4, z_D +6.198205e-4, r_S - h +1.4969 um, r_D - h +1.8595 um,
   W_drive 1.392272e-8 J, z vs ODE rel 5.7e-9 / 9.0e-8. The 6 FAIL are the
   signed gates zS_minus_zD = -1.2086e-4 and rS_minus_rD = -3.6261e-7 m at
   G1-G3: the pre-registered sign was wrong because isolated short-time slope
   chi*u/eta is 0.100 /s (MAT_S) vs 0.125 /s (MAT_D); physics matches the
   exact ODE. Kept as FAIL and reported two-sided.
10. Cost baseline at G2 (N=2/3/4): unknowns 14/21/28; pairs 1/3/6; substeps
    57/54/66; splits 25/22/34; solve calls 67/64/76; Newton iterations
    107/122/159; FD Jacobian columns 1498/2562/4452; residual-eval lower
    bound 1672/2748/4687; wall 0.2445/0.8403/2.6750 s; per substep
    4.29/15.56/40.53 ms; per simulated second 48.9/168.1/535.0 s. Contact
    and screening sub-costs not separately timed (unobserved).
11. Figures: 19 static SVG plus replay.html (true scale, 20 mm bar, no
    magnification) and anim_Q1_g3.svg (65 frames, 6.5 s loop). All generated
    from sealed nominal states in a014/data/figures.

## Deliverables

a015/handoff.md (sections: Question, Source, Method, Expected vs observed,
First discrepancy, Reproduce, Evidence, Eleven-question annex, Limits,
Question for Omar), this summary, manifest_index.md. Each attempt a001-a014
contains frozen hashes, raw runs or analysis tables and a verified
SHA256SUMS.txt; failures a001, a002, a007, a009, a012 are preserved. No new
task is started; this handoff awaits independent review.
