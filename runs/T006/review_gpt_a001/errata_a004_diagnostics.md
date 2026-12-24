# Errata for Sealed T006 Attempt a004 (Diagnostic Pairing and Control Formula Bugs)

## Status, scope and non-relaxation commitment

- Attempts `runs/T006/a001`, `a002`, `a003` and `a004` are ALL SEALED and immutable. None was modified, deleted or re-run after its completion/failure.
- In `a004` the full 24-run Layer 2 suite and 8 read-only unit tests executed end-to-end and produced complete raw CSVs, metrics and summaries. `run_trajectories.py` exited 3 (`all_pass=False`), unittest exited 0 (8/8 tests passed).
- Classification of failures: TWO diagnostic/harness formula bugs caused 21 of the 29 failed gate rows (`max_pairing_resid_abs` on 18 runs and `substep_dc_independent_formula_err` on `cons_ctrl` 3 runs). They were diagnostic computations ONLY and did NOT affect solver residuals, Newton iterates, state trajectories or the discrete energy ledger `R_disc`.
- NON-RELAXATION COMMITMENT: The remaining 8 gate failures (`drive_near` 3 `run_completed` Newton failures, 1 `drive_near_dt_2` `k_omega_max` screen failure, 1 `drive_near_dt_1` `case:w_drive_total` shortfall, and 3 `drive_far` `case:w_drive_neg_sum` expectation failures, plus `drive_near` convergence failure) are GENUINE physical/numerical or pre-registered expectation outcomes. Their solver code and frozen thresholds in `params/t006_params.json` are carried 100% byte-identical into `a005` and are EXPECTED to still FAIL in `a005`. Consequently `a005` `summary.json` `all_pass` is expected to be `False`, and the final delivery reports this honestly rather than claiming a clean pass of all pre-registered cases.
- Ledger trail: `E000170` OBS (a004 freeze), `E000171` PLAN, `E000172` OBS (a004 verify_inputs exit 0 with 25 hashes and Layer 1 159/159 PASS), `E000173` PLAN (Layer 2 + unittest), `E000174` OBS (a004 full Layer 2 results), `E000175` FAIL (seal a004 and diagnostic attribution), `E000176` OBS (sealed a004 SHA256 hashes), `E000177` PLAN (create a005 fixing only the two diagnostic formulas).

## Bug A: dg_work_pair_resid diagnostic column mixed mechanical work and potential differential

File/line: `src/dg_solver.py` line 454 (diagnostic computation after Newton convergence; never used in `residual_raw` or `scaled_residual`).

Original a004 line 454:
`dg_z_work = float(intl["dg"]["g"][1] * dz0 + intl["dg"]["g"][2] * dz1)`

Line 455 computed `dg_work_pair_resid = mech_cons_work + dg_z_work + (post_q["u_pair"] - pre_q["u_pair"])`, where:
- `mech_cons_work = fc0.dx0 + fc1.dx1 = -G_d*delta_d` is mechanical work done BY conservative pair forces;
- `dg_z_work` above used `+dU/dz * dz = +dU_z` (potential differential contribution) instead of mechanical work done BY internal forces `-dU/dz * dz = -dU_z`;
- adding `(u_plus - u_minus) = +dU` gave `-G_d*delta_d + dU_z + (G_d*delta_d + dU_z) = +2*dU_z`.

Evidence from sealed a004 raw CSVs (read-only recomputation):
- Worst substep of `cons_ctrl_dt1` (sub_index 77): `dg_work_pair_resid = -7.335084759409743e-08` exactly equals `2*(G[1]*dz0 + G[2]*dz1)`; on that same substep `G.delta - dU_pair = -6.617e-24`, mechanical work `mech_cons_work = -5.18815441244915e-08`, and solver energy residual `R_disc = -5.97e-19`.
- Recomputing `abs(mech_cons_work + (-G[1]*dz0 - G[2]*dz1) + dU_pair)` from CSV endpoint positions/z over ALL accepted substeps of ALL 24 runs gave maximum residual `1.0692732167901474e-18` (gate limit `1e-16`, margin ~100x). Angular momentum relative drift max across all runs was `8.28e-12`.

Fix in `a005/src/dg_solver.py` line 454 only (two minus signs, diagnostic term):
`dg_z_work = float(-intl["dg"]["g"][1] * dz0 - intl["dg"]["g"][2] * dz1)`

## Bug B: independent contact dissipation formula omitted dissipation_enabled switch

File/lines: `src/run_trajectories.py` lines 216-217.

Original a004 formulas always computed normal and tangential contact dissipation from `wn_stage`, `q_stage` and `wt_norm_stage` without multiplying by whether dissipation is enabled. Case `cons_ctrl` intentionally sets `dissipation_enabled=False` (pre-registered dissipation-off control case), so `stage_contact` legitimately produced `D_contact_n = D_contact_t = 0` (verified by passing gates `case:d_contact_total_zero` and `dissipation_nonneg_and_zero_proj` and `test_05`). Comparing 0 against the nonzero undamped formula produced `1.04e-6`, `5.23e-7`, `2.62e-7` (linear in dt).

Fix in `a005/src/run_trajectories.py` (adds `diss_fac = 1.0 if case["dissipation_enabled"] else 0.0` and multiplies `dcn_expect` and `dct_expect` by `diss_fac`). For every dissipation-enabled case `diss_fac == 1.0`, so values are unchanged. Frozen limit `1e-20` is unchanged.

## Genuine a004 results and failures preserved unchanged in a005

Preserved byte-identical:
- `params/t006_params.json` (`cfb36c17a61c574ab5e4b331a5f0bd614ce758896f836fa27aa568c748300935`), `params/cases.json`, `params/layer1_states.json`, `pre_registration.md`, `source_correspondence.md`.
- Solver equations: `residual_raw`, `scaled_residual`, `solve_newton` (tol 1e-12, max 25 iter, zero-order predictor, FD Jacobian, Armijo line search with max 12 halvings), `discrete_grad_pair`, `stage_contact`, `local_screens`, state updates and subdivision logic.

Genuine `a004` observations that are NOT relaxed and expected to remain failures in `a005`:
1. `drive_near` Newton failure on all three grids (`dt_1` at t=0.017 after 17 substeps, q_pre=1.00226, scaled_resid=5.98e-3; `dt_2` at t=0.243047 after 588 substeps at dyadic k=1.5625e-5, q_pre=1.0000031, scaled_resid=1.95e-6; `dt_3` at t=0.10775 after 471 substeps, q_pre=1.000214, scaled_resid=1.49e-4). All report `newton_failure` / `linesearch_failed` just above the `q=1` hard normal-damping switch where normal damping term `max(0,-wn)` turns on discontinuously (and `wn` itself jumps due to implicit velocity update). No silent refinement or tolerance relaxation applied; run aborted FAILED and subsequent runs continued per frozen rule.
2. `drive_near_dt_2` partial trajectory recorded `k_omega_max = 0.3498` exceeding frozen `0.2` local screen gate (local screens are recorded as diagnostic gates and are not automatic split triggers in the frozen subdivision rule; only q=1, cutoff switches and command kinks trigger bisection).
3. `drive_near_dt_1` partial trajectory `case:w_drive_total = 5.1527e-9` vs frozen gate `> 1e-8` (run aborted before accumulating threshold work).
4. `drive_far` negative signed drive work sum `w_drive_neg_sum = -2.0038e-9 / -2.0032e-9 / -2.0024e-9` (dt_1/2/3) vs frozen expectation gate `< -1e-8`. Values converge with dt (changes ~0.03% per halving), while positive drive work sum `4.466e-7` and total net drive work `4.446e-7` pass. This shows the pre-registered lower-bound expectation `-1e-8` for negative drive work magnitude was set ~5x larger than the physical value returned to the shell mode in this driven trajectory; it is reported as an expectation gate miss, NOT as an energy-ledger inconsistency (`R_disc` ~ `2e-17`, energy conservation law holds).

Positive `a004` physical results on completed runs (also expected to reproduce identically in `a005` since solver trajectories are unchanged):
- 21/24 runs COMPLETED; all 3 grids of 7 cases (`free`, `cons_ctrl`, `norm_app`, `tan_spin`, `enter`, `exit`, `drive_far`) completed and passed trajectory convergence (`free_exact` fine pos max error `3.52e-15`, z max error `1.80e-8` vs `1e-7`).
- Normalized discrete energy identity residual (`normErel`, normalized against `1 + total_abs_work` per manuscript line 1193 normalization) ranged `1.0e-17` to `5.25e-16` on completed runs, passing both task `1e-10` and manuscript `1e-3` gates. It holds across `q=1` crossings and command kinks.
- Linear and angular momentum drifts below `8.3e-12` relative on all completed runs; all author `material.internal` stage loss and node energy cross-checks passed on every substep.

## Other non-physics changes in a005

- `src/test_t006.py`: still exactly 8 test methods; `test_08` adds read-only verification of sealed `a004` hashes. `test_07` computes `expected_all` from actual pass flags, so it passes truthfully even when `all_pass=False` due to genuine gate failures.
- `src/build_handoff.py`: `First discrepancy` non-pass text now includes dynamic failed-gate counts and case list plus explicit cross-reference to `errata_a001` through `errata_a004`, separating earlier harness bugs from this attempt's remaining genuine frozen-gate failures. Reproduce block remains dynamic (`att_rel`) and copies all `errata_*.md` files.

## Sealed a004 non-modification hashes (from ledger E000176)

- `data/summary.json`: `177b22bde671dc1423ee89ecf463bbe2d1e00da7788380da28a747f8030f6aa4`
- `data/run_summaries.json`: `0ebb11eec29b4e6b6784b9e7d18001547ba0a950a489db9c2fc2e9eaf90a7539`
- `data/run_summaries_gates.csv`: `db7ff1940cb25149db2fdb6977efbf0c2eafeae1ec3d9c9271f6a8178e0c76e2`
- `data/convergence_table.csv`: `908274e919d3e4645fac717175a1db519802d8575cfc7237420259cd4d0d25db`
- `data/contact_events.csv`: `96b7d8ddf093a89488951930d9b2c04783aa8cd9e76a6fe890bd36726821f337`
- `data/subdivision_summary.csv`: `dcadce18526b6f01809c720a1f26f38cc8552155a2fb3b1321a62db31c9efaba`
- `data/code_hashes.json`: `3e78261d67d401f66c04552ada9c32338cb6dcf833418b9cad3450f91b1fdbb4`
- `logs/trajectories_exit.txt`: `1121cfccd5913f0a63fec40a6ffd44ea64f9dc135c66634ba001d10bcf4302a2`
- `src/dg_solver.py`: `fc35a33397533d1eda05b85fee78a732c4f96cf488468c0a7c47cfc113f7740a`
- `src/run_trajectories.py`: `5cbe4b4088afd7d5a72a91fcdd6ced158280a38cb312cacbe1c039daff02810a`
