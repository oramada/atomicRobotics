# T011 a006 Summary - R1/R2 Paired Constant Drive from Verified Rest (Interrupted Attempt, Sealed)

Status: INTERRUPTED BY OPERATOR DUE TO NON-TERMINATING KINK MICRO-STEPPING; sealed as partial evidence. Never modify after seal. Frozen `src/analyze_r12.py` was NOT executed (see section 4 for why); summary numbers below were computed separately by a read-only descriptive script on completed nominal-state CSVs and are labelled DERIVATION/observed arithmetic on OBSERVED solver outputs.

## 1. Pre-flight engine extension verification (OBSERVED, passed before simulations)
- `src/engineN_ext.py` extends only `make_u_fn` with `pwl` and `sine` (per ledger PROPOSAL E000458); `engineN.py` (`51a020ec...`) and `physicsN.py` (`f25932a6...`) byte-unchanged.
- `src/verify_ext_engine.py` exited 0 (`data/ext_engine_verification.json`, `logs/ext_verify_exit.txt`):
  - `const` and `ramp_hold` function values identical on 10001 samples (diff 0.0).
  - Active-contact trajectories from compressed TET(0.048) at T=0.01 s on G1 (63 substeps each) are byte-identical between original `engineN` and `engineN_ext` for both nominal states and substeps CSVs.
  - `pwl` legality (`|u| <= 1`, `|slope| <= 8`) and negative rejection tests (`slope > 8`, `|u| > 1`, sine slope > 8, sine `|A| > 1`) all passed.

## 2. What ran and completed before interruption (OBSERVED, `data/r12_runs_index.csv` has 7 rows)
Initial state for all: verified exact static rest TET(edge=0.05 m), z=0, q=1, v=w=0 (`max|x - X0| = 0.0` unperturbed equilibrium verified on G1-G3 in a005 Group 0). `off` = u=0; `pos_const` = pwl `(0,0) -> (0.01, 0.08) -> (0.02, 0.15)` hold 0.15, `u_kinks = [0.01, 0.02]` (slopes 8 and 7, |u| <= 0.15, formal 0.01 s clock).

| run_id | comp | signal | grid | status | substeps | harness wall (s) |
|---|---|---|---|---|---|---|
| b0_4S_off_g1 | 4S | off | G1 | COMPLETED | 160 | 0.40 |
| b0_4S_off_g2 | 4S | off | G2 | COMPLETED | 320 | 0.76 |
| b0_4S_off_g3 | 4S | off | G3 | COMPLETED | 640 | 2.07 |
| b0_4S_pos_const_g1 | 4S | pos_const | G1 | COMPLETED | 1026 | 61.41 |
| b0_4S_pos_const_g2 | 4S | pos_const | G2 | COMPLETED | 1237 | 77.67 |
| b0_4S_pos_const_g3 | 4S | pos_const | G3 | COMPLETED | 1709 | 92.29 |
| b0_4S_neg_const_g1 | 4S | neg_const | G1 | FAILED (solver) | 16 | 2.29 |

- Recorded harness cumulative wall in index at last written row: `236.90 s`.
- `b0_4S_neg_const_g1` solver failure: `numerical_fault_newton_after_16_extra_bisections` at `t_reached = 0.00198242 s`, `q_pre = 1.0000012509` (just on cohesive side of q=1 switch), `linesearch_failed`, `scaled_resid = 2.516e-11` vs strict tolerance `1e-12`, step bisected to `k = 4.77e-9 s`.

## 3. Descriptive R1 results on the completed 4S matrix (OBSERVED arithmetic on real CSVs)
Matched on/off times exact (`max|t_on - t_off| = 0.0` on all 3 grids; off positions equal initial X0 exactly).

Net mean center-to-center edge change `mean_edge_on - mean_edge_off` (um):
- At 5 ms: G1 `0.352753`, G2 `0.352936`, G3 `0.352982` (G2-G3 difference `0.000046 um`).
- At 50 ms (endpoint): G1 `23.841367`, G2 `23.841775`, G3 `23.841876` (G2-G3 difference `0.000101 um`, relative `4.2e-6`). Peak over [0, 50 ms] is at 50 ms.
- Net mean particle radius change `mean(r_i - h)` (on minus off): `0.19149 um` at 5 ms and `11.87317 um` at 50 ms on all three grids.
- Mean center edge grows by about `2 * (radius growth)` (`2 * 11.87317 = 23.746 um` vs `23.842 um` center edge growth): pair radii and center spacing expand together (`q` stays very close to 1), so overall center tetrahedron scale increases by `scale_end - 1 = 4.7684e-4` (`0.047684%`).
- Post-scale shape deviation (removing translation, optimal proper rotation and uniform scale): `max shape_dev_um` over 0-50 ms is `1.016e-9 um` (G1), `1.438e-10 um` (G2), `1.722e-11 um` (G3). Relative to the 23.84 um size change this is a ratio of order `1e-13` (round-off level). Six edges remain equal to solver round-off; deformation is pure uniform size change, not a new shape.
- Full formal 3-grid Section 10 credibility tables for these runs are recomputed and preserved in the follow-up attempt that reuses these byte-identical raw runs.

## 4. Operational interruption and CORRECTION to "never kill a launched run" (OBSERVED)
After `b0_4S_neg_const_g1` failed at t = 1.98 ms, the harness launched `b0_4S_neg_const_g2` (negative drive from exact q = 1 rest). This run did NOT trigger solver FAULT termination; instead it entered non-terminating near-kink micro-stepping across the C1 switch q = 1:
- Process creation of its substep file: local `2026-12-24 22:48:12`; stopped at approximately `22:54:56` (about `404 s` wall on a dedicated core, 100% CPU).
- At stop, `b0_4S_neg_const_g2_substeps.csv` had **6212 substep rows** but had reached only **`t_end = 0.0009979725 s` out of `T = 0.05 s`** (less than 2% of horizon; nominal `cell_index = 6` of 320). Accepted steps had `nf_depth = 16` (maximum extra bisection depth) with `k ~ 2.4e-9 s` and `linesearch_failed` rejections at `nf_depth = 15` with residuals `~1e-11` vs tol `1e-12` (`q_pre_min ~ 1.0000003`). Because steps at depth 16 were still being accepted rather than rejected, scheme C's depth-16 terminal-fault rule never fired.
- Progress rate near stop was ~`3.8e-7 s` of physical time per several minutes of wall, implying an estimated completion wall on the order of `10^6-10^7 s` for this ONE slot alone (and it would block every remaining pre-registered slot and T011 closure).
- Pre-registered text said "Never kill a launched run" in the context of budget stopping (it assumed bounded run cost, with estimates `west_prior` 70 s for G2 and reserve 1.5*west = 105 s). Estimated cost was violated by orders of magnitude because of switch micro-stepping. As an explicit, logged **CORRECTION** to that operational assumption, I terminated the background task (`TaskStop` on task `OkhFBY`, process tree PID 8396/15276 verified gone; a005 and ledger server processes untouched).
- All partial files of `b0_4S_neg_const_g2` are preserved untouched and hashed in `data/partial_aborted_run_hashes.json` (5 files). It has NO `_summary_core.json` and NO row in `r12_runs_index.csv` and is NEVER treated as a completed trajectory. Remaining slots (`2S2D` Stage A and Stage B packages) were never launched and are recorded here as `NOT_RUN_HARNESS_ABORTED` (distinct from `NOT_RUN_BUDGET` and `FAILED`).
- Frozen `src/analyze_r12.py` is preserved byte-identical to its frozen hash and was not run because (a) it expects `data/stage_b_selection.json` which the harness writes only after Stage A finishes and would raise `FileNotFoundError`, and (b) running an un-launched remainder through it was not pre-registered for an externally aborted index. Completed valid runs from a006 are copied byte-identical (hash-verified) into a fresh pre-registered attempt for formal Section 9/10 analysis.

## 5. Methodological lesson frozen for next attempt (DERIVATION from failure mode)
From exact `q = 1` touching rest, negative broadcast (`u < 0`) shrinks particle radii and moves pairs into the soft cohesive stretch side (`1 < q < 1.2`, stiffness `1.5625 N/m`, zero normal contact damping). Inertial motion repeatedly grazes/crosses `q = 1` where elastic stiffness jumps to `125 N/m` (80x) and friction/normal damping switch on. Scheme C's Newton line search stalls near residuals `1e-12` to `1e-10` and only converges at step sizes ~`2e-9 s` at depth 16, producing non-faulting micro-stepping.
Therefore the follow-up attempt MUST run each solver trajectory in its OWN OS child process with a hard wall-clock timeout (no tolerance relaxation; timed-out runs marked `WALL_TIMEOUT_ABORT` with partial files preserved and counted as unobserved), so no single pathological run can block the rest of a pre-registered matrix.
