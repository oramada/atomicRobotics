# T007 a001 Summary (Sealed Attempt)

## Status and directory discipline

- Part 1 (contact failure root-cause diagnosis): COMPLETED, exit 0. All pre-registered gates in a001_params.json passed (reconstruction, observation-only trace identity, fixed-branch residual identity). T006 `all_pass` is not changed; this is diagnostic evidence only.
- Part 4 (drive_far analytic script): FAILED on a Python type bug (`math.sin` applied to numpy array `tg` inside `u_cmd(tg)` at line 144 -> `u_cmd` line 65), exit 1. No Part 4 result JSON/CSV was produced.
- Unit tests in a001: exit 1 (`test_01` frozen hashes OK, `test_02` Part 1 certificates OK, `test_03` FileNotFoundError on missing Part 4 JSON).
- Per T007 rules and manuscript line 1199 (preserve original verdicts), a001 code and data are NOT edited in place and are NOT rerun. Corrected Part 4 runs in fresh `runs/T007/a002/` with the SAME frozen Part 4 tolerances (no threshold change). a001 is sealed by `SHA256SUMS.txt` after writing this summary.

## Part 1 evidence summary (OBSERVED, diagnostic labels fixed in advance)

Three T006 `drive_near` failing steps were reconstructed from the last row of T006 a005 `_trajectory.csv` at `failure_detail.t_start` and rerun with imported, unmodified T006 `dg_solver.solve_newton`:

| tag | t_start (s) | k_fail (s) | q_pre | T006 and reproduced Newton result | final max scaled residual |
|---|---|---|---|---|---|
| drive_near_dt1 | 0.017 | 0.001 | 1.00226144671 | linesearch_failed | 5.981318837e-3 |
| drive_near_dt2 | 0.243046875 | 1.5625e-5 (=0.0005/32, depth 5) | 1.00000306735 | linesearch_failed | 1.9540487297e-6 |
| drive_near_dt3 | 0.10775 | 0.00025 | 1.00021372057 | linesearch_failed | 1.4864325586e-4 |

Key observed facts (all numbers in `data/part1_summary.json` and CSVs):

1. Residual discontinuity across `q_stage(Y) = 1`:
   - T006 `stage_contact` applies normal damping force `(-cn*max(0,-wn)*indicator(q_stage<1))*n` on particle 0.
   - At fixed `Y`, toggling only this indicator changes the scaled 14-vector residual by `max|dr| = 0.408885` (dt1), `0.00137138` (dt2), `0.0914774` (dt3), with L2 jumps `0.603396`, `0.00206429`, `0.135977`. All are many orders of magnitude above Newton tolerance `1e-12`.
   - Segment bisection across `q_stage=1` confirms the same jump in original `scaled_residual` (for dt1 along `Y_init -> Y_last` crossing jump `jump_max=0.408885`).

2. Newton iteration behavior:
   - All three traces start near `q_stage` slightly above or at 1 (`Y_init` stage branch: dt1 `q_stage=0.99992697 <1` damping ON, then `it=1` jumps to `q_stage=1.0003954` OFF; dt2 `q_stage=1.0000000181` OFF; dt3 `q_stage=1.0000009204` OFF).
   - Iterates then converge toward the OFF-branch root from the `q_stage >= 1` side and get pinned at `q_stage - 1 = 1.64e-13` (dt1), `8.54e-11` (dt2), `2.81e-14` (dt3).
   - From those points the Newton step points INTO `q_stage < 1` (toward the OFF-branch root whose fixed-branch solve lands at `q_stage < 1`), but any trial point with `q_stage < 1` activates the damping force and increases residual norm. Armijo line search rejects every branch-crossing trial and halves `alpha` (last accepted `alpha` reaches `1.22e-4`, `1.22e-4`, and `0` acceptance at final iteration; dt1 rejected-trial L2 norm stays around `0.006` or higher while exact branch jump L2 is `0.603`). Branch-crossing rejected trials: dt1 61, dt2 21, dt3 41. Accepted iterate branch flips: 3 (dt1 it 1, 2, 3 transitions), 0 (dt2), 0 (dt3).

3. Self-consistency of fixed-branch roots (auxiliary diagnosis only):
   - `drive_near_dt1` at `k_fail`: OFF-branch fixed root has `q_stage = 0.9999927606` (`<1`, violates OFF branch condition; original residual norm there `0.4102`); ON-branch fixed root has `q_stage = 1.0004016492` (`>=1`, violates ON branch condition; original residual norm `0.3362`). Neither fixed-branch root is a solution of the original discontinuous equations. Zero converged solutions found from 34 original-solver seed/mode combinations. Conclusion: at `k_fail = 0.001` NO self-consistent branch solution of either fixed branch exists (consistent with implicit midpoint jumping across the hard switch).
   - `drive_near_dt3` at `k_fail`: OFF-branch root has `q_stage = 0.9999999484` (`<1`, invalid); ON-branch root has `q_stage = 1.0000118451` (`>=1`, invalid). Zero converged from 34 original-solver combinations. Same nonexistence phenomenon at `k_fail = 0.00025`.
   - `drive_near_dt2` at `k_fail`: OFF-branch root has `q_stage = 0.9999999453` (`<1`, invalid). ON-branch root has `q_stage = 0.9999999567` (`<1`, self-consistent; original unmodified residual `2.68e-14 < 1e-12`). From T006's default initial guess `Y_init` (`q_stage=1.00000001813 > 1`, residual `2.6e-6`), Newton stalls at the jump boundary. However, changing ONLY the initial guess (relative `v_bar` scale factor 0.5, 0.75, 1.25, or 1.5, or halved-step `Y` seed) makes the UNMODIFIED T006 solver converge in 2-3 iterations to that exact same self-consistent root (`max_r` from `3.27e-15` to `5.01e-13`), even under standard `max_iter=25, max_ls=12` settings. So dt2 failure is initial-guess/basin trapping at a discontinuity, NOT absence of a discrete solution.

4. Other candidate causes checked and largely ruled out as primary cause:
   - Numerical differentiation crossing `q=1`: zero FD columns cross `q_stage=1` during early/mid iterations for all three cases (`max_fd_ncross` is 0 except final stall iteration of dt2/dt3 where `Y_last` sits `8.5e-11`/`2.8e-14` away from the switch). Jacobian condition number while stalling is benign for dt1 (`~22-35`) and moderate for early dt2/dt3 (`~40`); condition numbers of `4.5e10` and `1.4e13` occur ONLY on the last stalled iteration when FD perturbations straddle the jump.
   - Initial guess alone (dt1, dt3): cannot cure nonexistence — 34 seed/mode combinations of original solver all failed for dt1 and dt3.
   - Initial guess alone (dt2): decisive factor — 12 seed runs with original unmodified residual and standard or extended settings converge to the valid root.

5. Local shortening of the problem time step (local single-step ladder from frozen `state_start`, NOT Scheme B trajectory run):
   - For all three cases, simply halving the failing duration once (`n=1`, `k = k_fail/2`: `0.0005`, `7.8125e-6`, `0.000125` s) produces a converged unmodified T006 step in 2 Newton iterations with residual `<= 1e-12` and self-consistent OFF stage branch (`q_stage > 1`: `1.00109`, `1.00000151`, `1.000107`; `q_post` remains near or just below `1`: `0.999924`, `0.99999995`, `0.9999995`).
   - Every `n = 1..20` also converges (no re-entrant failure interval observed in the local single-step ladder).
   - Interpretation (INFERENCE supported by the table): at smaller `k` the implicit stage no longer leaps across `q=1` into the no-solution jump zone; contact onset is instead resolved across consecutive smaller steps.

## Part 4 status

Not executed to completion in a001 due to harness `TypeError` (no physics run failed). Corrected and pre-registered (same tolerances) in `runs/T007/a002/`.
