# T011 a005 summary: exact rest equilibrium and perturbation stability (without artificial rest, fixtures or reset)

## Scope and status (Evidence class: OBSERVED unless noted)
- Attempt status: SEALED after harness completion and frozen analysis.
- Frozen hashes unchanged: all 13 entries in data/code_hashes.json verified matching immediately before analysis.
- Harness src/run_stability.py exit code = 1 (recorded in logs/run_exit.txt). This is the FROZEN pre-registered convention: run_stability.py exits 1 whenever any executed run has status != COMPLETED (15 solver FAILED slots exist). It is NOT a Python crash; logs/run_stderr.txt is 0 bytes.
- Harness summary line: STAB_DONE planned 52 completed 25 budget_skipped 12 failed 15 cum_harness 3221.7 s. Total solver wall sum = 3220.27 s; max cumulative harness wall = 3221.75 s <= B_dyn = 3600 s.
- Frozen src/analyze_stability.py run under ledger PLAN E000491: exit code 0, stderr 0 bytes (OBS ledger E000492).

## Static exact equilibrium (Groups before dynamics, data/static_summary.json)
- Exact equilibrium tetrahedron X0: edge 2h = 0.05 m, z = 0, r_i = h = 0.025 m, q_ij = 1 for all 6 pairs; q=1 kink sits exactly at touching rest.
- All 5 compositions (4S, 4D, 3S1D, 1S3D, 2S2D) give bit-exact static force, torque and generalized-force residuals: fmax = tmax = rmax = gmax = 0.0; potential energy U = -0.000234375 J (= -6*coh, coh = 3.90625e-5 J) with energy_rel_err = 0.0. Reason (DERIVATION): every material MAT_S and MAT_D shares b = 0.5 so pair force balance at q=1 holds identically across all compositions.
- One-sided radial stiffness at q=1 (DERIVATION + numerical finite-difference check): k_left = 125 N/m (compression branch q<1, with damping c_n and friction) vs k_right = 1.5625 N/m (cohesive stretch plateau 1<q<1.2, zero normal damping). Stiffness ratio = 80:1. Finite-difference values: k_left_fd = 125.0375 (rel err 3.0006e-4), k_right_fd = 1.56249961 (rel err 2.5e-7); max rigid-body mode leakage = 3.05e-16.
- Static checks: 6/6 passed (STATIC_DONE checks 6 failed 0, ledger E000456).

## Unperturbed control runs (exact rest verification on G1, G2, G3 and T=0.3 s)
- g0_off_g1, g0_off_g2, g0_off_g3 (T=0.05 s) and g2_cross_off_g3 / g3_off_T03 (T=0.3 s) all COMPLETED and labelled 1_EXACT_STATIC.
- Kabsch RMS deviation from X0 d_eq_max = 1.4093e-17 m on all 5 runs (SVD round-off only). Max absolute coordinate difference |x - X0| per run:
  - g0_off_g1: max|x-X0| = 0 m
  - g0_off_g2: max|x-X0| = 0 m
  - g0_off_g3: max|x-X0| = 0 m
  - g2_cross_off_g3: max|x-X0| = 0 m
  - g3_off_T03: max|x-X0| = 0 m
- Core margin: core_d = 1.4h = 0.035 m. Over all 40 runs that executed dynamics (25 COMPLETED and 15 FAILED), min_d_nodes >= 0.0499592 m, i.e. center distances never dropped more than ~0.041 mm below the 0.05 m rest edge and stayed 43% above core overlap 0.035 m. Overlap near q~1 is ordinary elastic contact, never core overlap.

## Dynamic slot outcomes: COMPLETED vs FAILED vs NOT_RUN_BUDGET
- COMPLETED = 25 slots; all 25 were classified by the frozen 5-category rules.
- FAILED = 15 slots; ALL 15 failed with numerical_fault_newton_after_16_extra_bisections (terminal Newton line-search failure after 16 extra bisections, scaled residual > newton_tol = 1e-12 near q=1). Every one occurred just after crossing onto q>1 (q_max_nodes in [1.000012, 1.006783]), at min_d_nodes >= 0.0499592 m. Interpretation: numerical nonconvergence at the C1 stiffness/damping switch kink at q=1, NOT physical instability or core overlap.
- NOT_RUN_BUDGET = 12 slots; all are Group 3 T=0.3 s slots skipped BEFORE launch (0 substeps, 0 s wall) once cumulative harness wall reached 3221.75 s and remaining estimated reserves exceeded B_dyn = 3600 s. Budget discipline held mathematically (3221.75 <= 3600 s).
- IMPORTANT placeholder note: in frozen data/stab_classification.csv the non-completed 27 rows (15 FAILED + 12 NOT_RUN_BUDGET) carry label = 'NOT_RUN' with status column distinguishing FAILED vs NOT_RUN_BUDGET. 'NOT_RUN' label is an analyzer placeholder for unclassified non-completed rows and MUST NOT be read as 27 unlaunched slots. label_counts in stab_summary.json counts these 27 together under 'NOT_RUN'.

## Completed-run 5-category labels (frozen pre-registered operational thresholds, not linear stability proofs)
Counts among 25 completed runs: 1_EXACT_STATIC = 5; 2_BOUNDED_RESPONSE = 6; 3_ASYMPTOTIC_RECOVERY_CANDIDATE = 4; 4_NEUTRAL_OR_SUSTAINED_OSCILLATION = 3; 5_STABILITY_NOT_ESTABLISHED = 7. All completed runs have noise_caveat = False.

Key patterns on G2 T=0.05 s (and cross-grid checks):
- 1_EXACT_STATIC (5): g0_off_g1, g0_off_g2, g0_off_g3, g2_cross_off_g3, g3_off_T03.
- 3_ASYMPTOTIC_RECOVERY_CANDIDATE (4): stretch perturbations c=1e-4 and c=1e-3 on G2 (g1_stretch_c1e-4 d_eq_final=9.08e-8 m; g1_stretch_c1e-3 d_eq_final=2.5e-5 m peak decaying to 2.50e-7 m late mean) and cross-grid G3 stretch c1e-3 (same label) plus 4D g2_4D_stretch_c1e-4. These stretch perturbations relax into the soft cohesive branch q in (1, 1.2) and approach X0 within the 50 ms horizon. Their T=0.3 s Group 3 counterparts FAILED on the q=1 Newton kink, so asymptotic recovery over 0.3 s is NOT observed for these cases (horizon-limited candidate label only).
- 2_BOUNDED_RESPONSE (6): z_uniform_pos (1e-4, 1e-3) and z_vertex_pos (1e-6, 1e-4, 1e-3) on G2 plus 4D z_uniform_pos 1e-4; bounded non-amplifying z response within 50 ms.
- 4_NEUTRAL_OR_SUSTAINED_OSCILLATION (3): z_uniform_neg (1e-6, 1e-4, 1e-3) on G2; negative z shifts reduce radii and push contacts toward q~1 cohesive branch with weak dissipation, so z_rms decays slowly (final z_rms ~ 0.954 of initial for c=1e-4).
- 5_STABILITY_NOT_ESTABLISHED (7): compression (1e-6, 1e-4, 1e-3 on G2 and G3 cross 1e-3) and asymmetric_spatial (1e-4, 1e-3 on G2 and G3 cross 1e-4). They received label 5 via the frozen heuristic sep_grow trigger max_y > 5*y0 (transient rebound amplification >5x initial Kabsch deviation within 50 ms, e.g. compression 1e-4 y0 = 2.5e-6 m -> d_eq_max = 2.075e-5 m, final d_eq = 9.65e-6 m), driven by elastic rebound from the stiff compression side (k_left = 125 N/m) across the kink into the soft undamped cohesive side (k_right = 1.5625 N/m). This is NOT evidence of physical blow-up (displacements remain ~20 um, q in [0.9992, 1.0068]).

## Cross-grid and material cross-checks
- stab_cross_grid.csv: all 4 G2 vs G3 pairs have same_label = True: off_g2_vs_g3 (1_EXACT_STATIC / 1_EXACT_STATIC), comp1e-3_g2_vs_g3 (5 / 5; d_eq_max 2.077109e-4 vs 2.077037e-4 m), stretch1e-3_g2_vs_g3 (3 / 3; d_eq_max 2.5000e-5 m both), asym1e-4_g2_vs_g3 (5 / 5; d_eq_max 1.232677e-5 vs 1.232629e-5 m).
- 4D material cross-check slots completed and matched 4S labels (stretch 1e-4 -> 3, z_uniform_pos 1e-4 -> 2), consistent with common b = 0.5.
- Work input W_drive_end = 0.0 on all perturbation runs (u = 0 throughout; motion comes solely from initial perturbation energy).

## Group 3 (T=0.3 s) limitation and unresolved items
- All 9 launched Group 3 perturbation runs at T=0.3 s FAILED on numerical_fault_newton_after_16_extra_bisections (t_reached from 0.00132 s to 0.23668 s, always just after entering q>1 with q_max in [1.000012, 1.006783]). Only g3_off_T03 (u=0 exact equilibrium, never crossing q=1) completed at T=0.3 s (1920 substeps, 5.04 s).
- Remaining 12 Group 3 slots were NOT_RUN_BUDGET. Therefore perturbation stability at 0.3 s horizon is NOT ESTABLISHED / unresolved at the level of long-horizon trajectories; the dominant obstruction is scheme-C C1 kink Newton nonconvergence, not verified physical instability.

## Provenance and reproduction
- Frozen code hashes: pre_registration.md and src/params snapshots listed in data/code_hashes.json; engineN.py and physicsN.py byte-identical to author scheme C (sha256 51a020ec... and f25932a6...).
- Re-run frozen analysis (new files must not collide; delete derived data/stab_classification.csv etc. only in a fresh copy, never in this sealed dir): PYTHONDONTWRITEBYTECODE=1 T008_ATTEMPT_ROOT=<abs a005> <locked venv python> -B src/analyze_stability.py from cwd runs/T011/a005.
- Integrity check: cd runs/T011/a005 && sha256sum -c SHA256SUMS.txt.
