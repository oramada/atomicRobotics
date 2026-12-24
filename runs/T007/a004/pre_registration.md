# T007 a004 Pre-registration: Schemes A, B, C Verification on Law D Two-Particle Pair

Status: FROZEN before running preflight, Scheme A/B/C formal trajectories, analysis, or unit tests in a004.
Program label: **Two-particle time-integration diagnostic program for specialized verification of manuscript Time grids controls and Newton-failure bisection. NOT full production solver acceptance.** Never called production solver acceptance in any output.

## 1. Governance and prior knowledge disclosure

- This is a targeted method verification on a known historical failure case (`drive_near` failed on all three T006 grids in T006 a005, a reviewed T006 fact in E000185-E000189) plus known successful regression cases (`enter`, `norm_app`, `tan_spin`). It is NOT blind prediction on unknown samples.
- Prior diagnostics used in designing implementation details (observed in sealed T007 a001, E000198):
  - At T006 failure steps, normal damping's hard `(q_stage < 1)` switch creates a large residual jump (max scaled jump `0.409`, `0.00137`, `0.0915`).
  - dt1 and dt3 have no self-consistent branch root at original `k_fail` (fixed OFF root lies inside `q_stage<1`, fixed ON root lies outside `q_stage>=1`), and halving `k_fail` once gives local convergence in 2 Newton iterations from the failure-start state.
  - dt2 has a self-consistent ON-branch root at `k_fail`, but default initial guess stalls at `q_stage=1+8.5e-11`; alternative initial guesses converge in 2-3 iterations.
- However, NO Scheme B or Scheme C trajectory has been run in T007 prior to this freeze. All thresholds, convergence rules, and gate definitions below are fixed now from T006's frozen gates and manuscript lines 1195-1199, without seeing any B or C trajectory result.
- Scope: law D two particles only, no gravity, no walls, no moving boundaries, no scenery, no multi-particle or morphology search. No author code or manuscript modification. No git operations, no dependency installation. T006 `drive_far` `-1e-8` gate and T006 `all_pass=False` remain unchanged (line 1199 preserve original verdicts).
- Governance (ledger E000190): Philip and GPT decide research conventions from manuscript text and numerical evidence; Omar is advisor/reviewer. The 8-column `handoff.md` `Question for Omar` section contains advisory questions only.

## 2. Manuscript original text vs chosen implementation details (explicit separation)

Manuscript `Time grids` (line 1196) original requirements:
- Controller period `.01`, base maximum step `k0 = .01/32` for primary resolution.
- Before each step estimate mass-scaled bound `omega_loc^2` on spectral norm of conservative mechanical tangent and bound `lambda_loc` on response relaxation rate, using block row-sum upper bounds including incident pair terms.
- Bisect step on fixed control clock until `k*omega_loc <= .20`, `k*lambda_loc <= .20` and predicted relative motion of any near pair below `.1*h`.
- Check again on the accepted step.
- Second grid halves both maximum step and local thresholds.
- Screens assess accuracy; stability requires separate analysis.
- Split at command changes, scored events, impacts and detected contact changes.
- Require scaled residual below `10^{-8}`, refining on failure. After 16 extra bisections return a numerical fault.
- Acceptance tests (line 1199): `1e-6` relative momentum drift (free), `1e-3` integrated energy residual relative to `1 + total absolute work`, `1e-3` unaccounted projection loss fraction, preserve original verdicts (finer adjudication cannot turn ordinary failed trajectory into success).

Our chosen implementation details for the two-particle specialization (NOT claimed to be verbatim manuscript text):
1. Newton unknowns, residual, discrete energy gradient, midpoint stage contact geometry, damping formula and tolerances: reuse T006 `dg_solver.attempt_substep` UNMODIFIED (imported directly from sha256-verified `runs/T006/a005/src/dg_solver.py`). We use T006's stricter Newton tolerance `1e-12` on `max(abs(scaled_residual))` for A, B and C. Relationship to manuscript: `1e-12 < 1e-8` (stricter than manuscript's `1e-8` scaled residual); we check both `<= 1e-12` and manuscript `<= 1e-8` (T006 check uses `max(abs(r)) <= tol` while T006 scaled_residual row field stores max abs final residual). Also T006's Newton line search uses Armijo L2 condition OR `max_try <= tol`, max 25 iterations, FD Jacobian `fd_rel=1e-7, fd_floor=0.001`, max 12 halvings (13 alpha trials). These FD/Newton details are T006 choices, not specified verbatim by manuscript.
2. Fixed clock for Scheme C: clock cells of length `k_max_grid` (`0.01/32`, `0.01/64`, `0.01/128`), starting at `t0=0`, bisected only by equal halving (except exact command kinks, none interior here). Every cell boundary is an exact dyadic fraction on the fixed clock; `0.01` controller period is an integer multiple of all three `k_max_grid` values (32, 64, 128), so controller ticks never fall inside a cell. Third grid further halves max step and local thresholds as requested by T007 task ("third grid further halves on this basis for diagnosis"); manuscript text explicitly specifies halving on second grid and halving limits again on disagreement adjudication, so third grid is labeled T007 diagnostic extension.
3. Local screen state evaluation: pre-step check at step-start node `(d_minus, z0m, z1m)` with `pred_rel_motion = k*||v1m - v0m||`. Post-check on candidate at stage midpoint `(d_stage, zb0, zb1)` and post endpoint `(d_post, z0p, z1p)` (take max `omega` and max `lambda` of the two for check), and `rel_motion_post = max(k*||vb1 - vb0||, ||dx1 - dx0||)`. In addition, Scheme C post-check requires T006's own already-computed stage-midpoint screen values in the candidate `row` (`row["k_omega"] <= lim_omega` and `row["k_lambda"] <= lim_lambda`) so that T006's reference screen gates on committed C leaves hold by construction even if T006's finite-difference Hessian samples across a `q=1` or `q=1.2` kink at `q_stage` within ~1e-6 of a kink (conservative screen-only strengthening, zero extra Newton cost, physics unchanged). We check only the one pair in our N=2 system (checking every pair is stricter than a near-pair filter).
4. Upper-bound claim precision: our `omega_loc` and `lambda_loc` formulas are **proven bounds AT each evaluation state** (no finite-difference Hessian approximation):
   - Mechanical conservative Hessian of pair potential `U(d, z0, z1)` wrt separation vector has exact eigenvalues `U_dd` (radial) and `U_d/d` (twice transverse), where `U_d = U_q/s`, `U_dd = U_qq/s^2`, `q = d/s`, `U_q = K h^3 A'(q) - coh B'(q)`, `U_qq = K h^3 A''(q) - coh B''(q)`. Mass-scaled 6x6 Hessian `M^{-1/2} H_full M^{-1/2}` satisfies spectral norm `<= 2*||H_r||_2/m = (2/m)*max(|U_dd|, |U_d|/d)` by triangle inequality on `[[H_r, -H_r], [-H_r, H_r]]` and block row-sum structure. This is the rigorous bound at that state. (For N particles, block row-sum sums incident pair contributions; for N=2 there is exactly one incident pair per particle.)
   - Response relaxation Jacobian `J_resp = D_z^{-1} H_zz` with `D_z = diag(v_h*eta_i)` and `H_zz` exact analytic second derivatives of `W + U_pair` wrt `(z0, z1)`. Gershgorin circle theorem bounds every eigenvalue of `J_resp` in disks of center `H_zz_ii/(v_h*eta_i)` and radius `|H_zz_ij|/(v_h*eta_i)`, so spectral radius (and relaxation rate magnitude) `<= max_i (|H_zz_ii| + sum_{j!=i}|H_zz_ij|)/(v_h*eta_i)` = `lambda_loc_bound`.
   - Scope limitation stated explicitly: because conservative stiffness `U_qq` jumps at `q=1` (`A''(1-)=1`, `A''(1+)=0`) and `B''` jumps at `q=1.2`, a pointwise bound at pre-step node does not by itself bound curvature at all intermediate points of a large step. We therefore (a) re-check on stage and endpoint after solve and reject/bisect on violation, and (b) do NOT claim our pointwise-at-sampled-states evaluation is a global interval-arithmetic supremum over the step.
5. Physical laws NOT changed: normal damping hard `(q_stage < 1)` switch is kept exactly as in T006 and author `material.py` (`material.py` uses `q<1` normal damping and `q<1` tangential normal load). No smoothing of friction, no change of contact switch, no Newton tolerance relaxation, no interpolation of rejected states, no skipping failed time intervals, no change of initial conditions.

## 3. Scheme algorithms (frozen exact pseudocode)

All schemes use fixed outer cells:
- Scheme A and B outer cells: nominal intervals `[t0 + n*dt_nom, t0 + (n+1)*dt_nom]` for `n = 0 .. N-1`, `N = round((T-t0)/dt_nom)`. `dt_nom` lists from T006: `drive_near` `[0.001, 0.0005, 0.00025]`; `enter`, `norm_app`, `tan_spin` `[0.000125, 0.0000625, 0.00003125]`.
- Scheme C outer cells: `[t0 + n*k_max_grid, t0 + (n+1)*k_max_grid]` with `k_max_grid` `[0.0003125, 0.00015625, 0.000078125]` (all divide `T` exactly for all four cases: verify `drive_near T=0.4`, `enter T=0.06` -> `0.06/0.0003125 = 192` exact; `norm_app T=0.06` same; `tan_spin T=0.05` -> `0.05/0.0003125 = 160` exact, and grid 2/3 integer ratios 2/4 so all divide `T`).

Recursive procedure `solve_interval(state, t_start, k, ev_depth, nf_depth, scr_depth, cell_index)`:

1. **Pre-screen (Scheme C only)**:
   Compute analytic bounds at `(state, t_start)` node. If `k*omega > lim_omega` or `k*lambda > lim_lambda` or `k*||v1m-v0m|| >= lim_rel_motion`:
   - Reject WITHOUT calling Newton: record in `_rejected.csv` with `reject_stage='pre_screen'`, increment `n_pre_screen_rejects` and `scr_depth` max stats.
   - If `k/2 < k_min_floor` (`k_min_floor = k_cell / 2^20`): return terminal FAULT `local_screen_fault_at_min_substep`.
   - Else return sequential recursion on `(state, t_start, k/2, ev_depth, nf_depth, scr_depth+1)` then on `(left.state, t_start + k/2, k/2, ev_depth, nf_depth, scr_depth+1)`. Neither half may exceed `k`; state is not advanced if left FAULTs.

2. **Candidate solve**: call unmodified `dg.attempt_substep(state, t_start, k, case_local, p, settings)` where `case_local` is `case` with `dt_nom_current = k_cell` and original `u_fn` and `dissipation_enabled` unchanged. Increment `n_solve_calls` and accumulate `n_iter` for cost (counted whether later accepted, split or rejected).

3. **Non-converged candidate**:
   - If `res.kind == 'newton_failure'`: record rejection (`reject_stage='newton_failure'`, `newton_reason`, `n_iter`, `scaled_resid`, `q_pre`, depths) in `_rejected.csv` and failure attempts JSONL list. Never ledger it. Never change `state`.
     - Increment cell's Newton-failure counter.
     - If `nf_depth >= newton_extra_bisect_max` (`16`): increment `n_terminal_newton_faults`, return terminal FAULT `numerical_fault_newton_after_16_extra_bisections` (termination reason recorded). NO 17th bisection.
     - Else increment `n_newton_bisect_splits`, return sequential recursion on left half `(state, t_start, k/2, ev_depth, nf_depth+1, scr_depth)` then right half `(left.state, t_start+k/2, k/2, ev_depth, nf_depth+1, scr_depth)`. Rollback is automatic because `state` (step-start accepted state) is passed to left, and right uses ONLY left's true accepted output state.
   - Else (domain/core/nonfinite/`z` fault): record rejection with `reject_stage=res.kind`, return immediate terminal FAULT `res.kind` (no bisection, no z clipping).

4. **Exact command kink split** (after converged `attempt_substep`): replicate T006 rule for kink `tk` with `t_start + 1e-15 < tk < t_start + k - 1e-15` (checked from `case['u_kinks']`, identical to `res['reasons']` `'command_kink'`). If `ev_depth >= event_max_depth + 20` -> FAULT `command_kink_split_fault`. Record parent candidate as rejected (`reject_stage='kink_split'`, its solve cost already counted in candidate totals, its ledger never committed). Recurse exact left `[t_start, tk]` with `(ev_depth+1, nf_depth, scr_depth)` and exact right `[tk, t_start+k]` from `left.state` with `(ev_depth+1, nf_depth, scr_depth)`.

5. **Contact/cutoff switch split**: `switch_reasons = [r for r in res['reasons'] if r != 'command_kink']` (`contact_switch`, `cutoff_switch` from T006 `(q_pre, q_stage, q_post)` flags).
   - If `switch_reasons` and `ev_depth < event_max_depth` (`10`): record parent as rejected (`reject_stage='event_switch_split'`), increment `n_switch_split_candidates`, recurse two equal halves `(state, t_start, k/2, ev_depth+1, nf_depth, scr_depth)` then right from `left.state`.
   - If `switch_reasons` and `ev_depth >= event_max_depth`: candidate is an event min-bracket candidate (`is_min_bracket = 1`) and proceeds to step 6 (C) or commit (A, B).

6. **Post-accept local screen re-check (Scheme C only)**: compute analytic bounds at candidate stage midpoint `(x0b, x1b, zb0, zb1)` (where `zb = 0.5*(z_minus + z_plus)` and `x0b = 0.5*(x_minus + x_plus)`) and endpoint `(x0p, x1p, z0p, z1p)`. Check ALL of:
   - `k * max(omega_stage, omega_post) <= lim_omega` AND `res["row"]["k_omega"] <= lim_omega` (T006 stage-midpoint screen on candidate)
   - `k * max(lambda_stage, lambda_post) <= lim_lambda` AND `res["row"]["k_lambda"] <= lim_lambda`
   - `max(k*||vb1-vb0||, ||dx1-dx0||) < lim_rel_motion` (with `vb = 0.5*(v_minus + v_plus)`)
   If any fails: reject candidate WITHOUT committing or ledgering (`reject_stage='post_screen'`, increment `n_post_screen_rejects`, record screen ratios). Roll back to `state`. If `k/2 < k_min_floor` -> FAULT `local_screen_fault_at_min_substep`; else recurse two equal halves `(state, ..., ev_depth, nf_depth, scr_depth+1)` and right from `left.state`.

7. **Commit leaf**: write `res['row']` plus depth/cell/screen columns into `_substeps.csv`, append end-state node into `_trajectory.csv`, update ledger accumulators (`W_drive, D_resp, D_contact_n, D_contact_t, R_disc, delta_E, abs_work_terms` etc.) and running min/max screens and domain stats exactly like T006 `accept_sub`, update `cur` to `res['state_p']`, and update running `cur_t`. If `is_min_bracket == 1`, extract T006-compatible q1/cutoff event records using T006's exact flag logic (`direction`, `t_est = 0.5*(t_left+t_right)`, `bracket_width = k`, `termination_reason = 'bracketed_to_min_substep_accepted'`).

Outer cell loop:
- Before cell: record `q_pre_cell` from current `cur`. Track cell stats (`n_sub` delta, splits, min bracket count, min k, max depth, Newton iters sum on accepted, `R_disc_sum`, `W_drive_sum`, etc. -- same field names as T006 `_nominal_steps.csv` plus `newton_fail_candidates`, `n_recovered_cell`, `ev/nf/scr` max depths).
- On cell FAULT: write cell row with `status='FAILED'`, close CSVs, `status = 'FAILED'`, break outer loop (`failure_reason`, `failure_detail` recorded).
- On cell OK: set `cur_t = t_cell1` (`t0 + (n+1)*k_cell`, exact T006 arithmetic `t_nom1`), `n_cells_completed = n+1`, append `cell_end_state` row to `_cells.csv` with `status='OK'` and full cell-end `x, v, w, z` values and cell ledger sums. Also write cumulative ledger sums per cell (`cum_D_resp`, `cum_D_contact_n`, `cum_D_contact_t`, `cum_W_drive`) into `_cells.csv` for exact cumulative dissipation comparison at cell times.
- After loop: compute `summary_core` with T006-compatible summary keys plus T007 cost/depth/recovery keys, write `<prefix>_summary_core.json` immediately (so partial evidence survives any later problem). `summary_core` also records `nom_end_states` equivalent cell-end list separately? To avoid huge JSON, store cell-end states only in `_cells.csv` and put `final_state` (clean lists) and summary statistics in `summary_core.json`. `t_reached` for completed runs equals `t0 + N*k_cell` (`cur_t` logic exact as T006).

## 4. Schemes A/B/C comparison matrix (36 runs, fixed order)

Case order: `["drive_near", "enter", "norm_app", "tan_spin"]`; grid index 1, 2, 3 inner.
- Scheme A: 4 cases x 3 T006 `dt_nom` grids = 12 runs. Also cross-checked against T006 a005 saved results for all 12 runs (T006 files read-only). T006 baseline data for these cases are also quoted directly where needed.
- Scheme B: 4 cases x 3 T006 `dt_nom` grids = 12 runs.
- Scheme C: 4 cases x 3 manuscript grids = 12 runs.
All 36 runs executed sequentially in ONE Python process (`src/run_schemes.py`), no parallel contention during wall-time measurement. Expected `run_schemes.py` exit code 0 = harness completed and wrote all 36 run summaries (individual physical pass/fail is stored in `summary_core.json` and `summary.json`, never hidden). If `run_schemes.py` itself crashes, record FAIL and seal/move to new attempt.

## 5. Preflight unit gate BEFORE trajectories

`src/preflight_bounds.py` runs first in a004 and must exit 0 before `run_schemes.py` is launched:
1. Analytic `U_q/s` vs T006 `solver_grad` `g[0]` on 5000 random valid states across `q` in `(0.75, 1.35)`: absolute error `abs(a-b) <= 1e-13` (forces are O(1-20) N so float roundoff is ~1e-15 and `1e-13` absolute is strict and well-conditioned).
2. Analytic `U_dd` and `H_zz` entries vs central finite difference of `dg.solver_grad` on up to 200 random draws away from exact kinks (`q` distance from `1.0` and `1.2` > `1e-3`): scale-aware relative error `< 1e-5`, using exact error formula `U_dd`: `abs(ours-central_FD)/max(abs(central_FD), 0.05*rms(central_FD))` (`rms` over sampled central FD values), and `Hzz`: per state `abs(ours-central_FD)/max(abs(central_FD), 0.05*frob_fd)` where `frob_fd = sqrt(hz00_fd^2 + hz11_fd^2 + 2*hz01_fd^2)`. Scale floors are included because near zero-crossings of a second-derivative component, central FD at `dz=1e-6` has O(1e-9) roundoff noise that would otherwise be divided by a tiny denominator; raw entrywise `abs-FD/max(abs(FD),1e-30)` is also reported informationally and NOT gated.
3. Eigenvalue dominance over 2000 random states (`q` in `0.75..1.35` avoiding `|q-1|<1e-4` and `|q-1.2|<1e-4`): exact 6x6 mass-scaled conservative Hessian spectral norm computed by `numpy.linalg.norm(..., 2)` from our `U_dd, U_d` must satisfy `norm2 <= omega_sq_bound * (1 + 1e-12)`, AND exact 2x2 `J_resp` eigenvalues `max|eig|` computed by `np.linalg.eigvals` must satisfy `max|eig| <= lambda_loc_bound * (1 + 1e-12)`. Also verify exact 6x6 mechanical Hessian formula itself against complex-step Hessian of pair potential `U` on 10 states to `< 1e-8` relative.

## 6. Acceptance and convergence gates (frozen; T006 thresholds unchanged)

From `runs/T006/a005/params/t006_params.json` (`gates.trajectory` and `gates.case_specific`):
- `run_completed` (`status COMPLETED`, `n_cells_completed == n_cells_planned`, `|t_reached - T| <= 1e-11`).
- `newton_scaled_resid_max <= 1e-12` (also report manuscript `1e-8` check), `newton_iters_max <= 25`.
- `norm_energy_identity_rel = max(|R_disc_sum_substeps|, |ledger_identity_gap|) / (1 + total_abs_work) <= 1e-10` (T006 strict) and `<= 1e-3` (manuscript line 1199).
- `max_abs_R_disc_sub <= 1e-14`, `max_pairing_resid_abs = max(max_dg_work_pair_resid, max_damp_power_resid, max_dw_work_err) <= 1e-16`.
- `momentum_drift_rel <= 1e-6` and `angular_drift_rel <= 1e-6` using T006's exact initial reference scale formulas (`p_ref_scale = max(|P0|, 2*m*0.05)`, `l_ref_scale = max(|L0|, 2*I*1.0 + m*0.05*initial_d)`, max node drift from initial).
- `z_abs_max <= 0.98`, `min_d_all >= 0.04`, `core_fault_min_d >= 0.035` (where `min_d_all` is min of `d_pre, d_stage, d_post` across accepted substeps and initial node `d`).
- `dissipation_nonneg_and_zero_proj` (`D_resp, D_contact_n, D_contact_t >= 0` and `P_proj == 0` on all accepted substeps).
- `raw_csv_ledger_and_boundary_consistency <= 1e-14` (per-substep `(E_post-E_pre) - (W_drive - D_resp - D_cn - D_ct)` and CSV substep-node time match), plus independent `D_cn` and `D_ct` scalar formula recomputation max abs error `<= 1e-20` (with `dissipation_enabled` factor, T006 formula).
- Author read-only cross-checks (`atomlab.material.internal` on stage and post nodes, T006 `run_trajectories.py` lines 270-298 and 370-374): `author_loss_over == 0` where each stage checks `|loss_auth - (D_cn+D_ct)/k| <= 1e-14 + 1e-11*|loss_auth|` (`author_stage_loss_abs`, `author_stage_loss_rel`), `author_node_eng_max_err <= 1e-15` (`author_node_energy_abs`), `author_call_failures == 0`; combined gate `author_stage_loss_and_node_energy_crosscheck`.
- For undriven cases (`u_max_abs_bound == 0.0`, i.e. `enter`, `norm_app`, `tan_spin`): T006 gate `undriven_energy_increase_max` (`max(E_node - E_init_node) <= 1e-14`).
- Case-specific gates from T006:
  - `drive_near`: `case:w_drive_total > 1e-8` (`sum W_drive` over accepted substeps; report value; do not hide T006's original `dt1` partial failure).
  - `norm_app`: `case:q_min_drop >= 1e-4`, `case:d_contact_n_sum > 1e-10`, `case:d_contact_t_sum <= 1e-20`, `case:spin_abs_max < 1e-8`.
  - `tan_spin`: `case:d_contact_t_sum > 1e-10`, `case:d_contact_n_sum > 1e-12`, `case:spin_change_max_norm > 0.05`.
  - `enter`: `case:q_min_strict_below` (`< 0.999`), `case:n_cross_q1_down >= 1`, `case:n_cross_cutoff_down >= 1`, `case:q1_bracket_width_max_over == 0` (for A/B width limit `dt_nom/2^10 * 1.000001`; for C width limit `k_max_grid/2^10 * 1.000001` with pre-registered justification), `case:q1_cell_transitions_all_bracketed == True` (for A/B named `q1_nominal_transitions_all_bracketed` using cell endpoints).
- Local screen reference gates (`k_omega_max <= 0.2`, `k_lambda_max <= 0.2`, `pred_rel_motion_max_m <= 0.0025`, `actual_rel_motion_max_m <= 0.0025` computed from T006's `local_screens` values in `row`): included in `all_t006_style_gates_pass` (primary screen verification for C, reference for A and B); excluded from `completed_and_physics_pass` for A/B as pre-registered in JSON.

Convergence gates (per case per scheme, T006 frozen rule):
- Requires all 3 grids of that scheme/case COMPLETED; if any failed to complete, `convergence_pass = False` and diffs on non-completed intervals still reported where common times exist.
- For each of position RMS diff `D_pos` and `z` RMS diff `D_z` (RMS over all 6 position coordinates or 2 z values across all common exact times; formula: `sqrt(mean over times and components of (q_g1 - q_g2)^2)` -- pre-register exact RMS definition: root mean square over all `6*N_t` position components for pos, and over `2*N_t` z components for z, with `D12 = D(g1, g2)` and `D23 = D(g2, g3)` computed at the SAME common exact time set of all 3 grids = multiples of `dt_grid1` (`k_max_grid1` for C) up to `T`):
  pass if `D12 <= floor` OR `D23 < D12`, with `pos_floor = 1e-13`, `z_floor = 1e-12` (exact T006 rule). `D_vel` (`vel_floor=1e-12`) and spin RMS diffs and estimated convergence orders `log2(D12/D23)` reported as supporting metrics (order computed when `D12>0` and `D23>0`).

Cross-scheme comparison (diagnostic, not hidden behind energy residuals):
- At common exact times `t = 0, 0.005, ..., T` (multiples of `0.005` s present in `_cells.csv` cell-end rows with match tol `1e-13` s): compare each pair of completed schemes (`B vs C`, and `A vs B` only up to A's abort time) on position `x` (per-particle and total RMS/max), velocity `v`, spin `w`, internal state `z`, and exact cumulative `D_resp, D_contact_n, D_contact_t` and `W_drive` (exact sums over accepted substeps up to that cell end, no interpolation).
- Auxiliary dense interpolation comparison at spacing `0.00025` s on accepted nodes (linear interpolation of node `x, v, w, z` only; clearly labeled auxiliary).
- Finest-grid cross-scheme diagnostic ratio `D_pos_cross(B3, C3) / max(max(D_pos_23_B, D_pos_23_C), 1e-12)` reported for position and `z`.

Contact-time comparison:
- Report all q1 crossing brackets/events (both T006-style min-bracket events and a clean node-crossing list computed from accepted substep `(q_pre<1) != (q_post<1)` in `data/node_crossings.csv` with `[t_start, t_end]`, midpoint estimate and width `k`).
- For each scheme/case where runs complete, match crossings by direction (`down`/`up`) and nearest midpoint between grid 1 and grid 2 and between grid 2 and grid 3 (require matching counts for cleanest comparison, report matched count and unmatched counts, median/max `|t_est_diff|`). Also compare contact crossing times between Scheme B and C finest completed grids.

## 7. Cost statistics method (frozen)

Measured and reported per run (`data/cost_summary.csv` and in the 10-item comparison table `data/comparison_10_metrics.csv`):
- `wall_time_s` and `process_time_s` of `engine_abc.run_trajectory_scheme` (integration + per-run CSV writing), sequential process.
- `n_solve_calls` (number of `dg.attempt_substep` calls = Newton solves started, including candidates later split or rejected).
- `n_newton_iters_all_calls` (sum of `newton_iters` for accepted candidates and `n_iter` for Newton-failed candidates -- domain-fault candidates have no `n_iter` field in T006 dict so counted in `n_solve_calls` and separately noted; at most one terminal domain-fault candidate per run).
- `n_newton_iters_accepted` (Newton iterations on accepted ledgered substeps).
- `n_accepted_substeps` (ledgered leaves), `n_newton_fail_candidates`, `n_newton_bisect_splits`, `n_cells_with_newton_failure` ("initial problem regions with Newton failure"), `n_cells_recovered_from_newton_failure` (cells with Newton failure that ultimately completed OK -- primary non-overlapping "recovery count"; candidate-level recovery also derived), `n_switch_split_candidates`, `n_kink_split_candidates`, `n_pre_screen_rejects`, `n_post_screen_rejects`.
- Depth and step size: `max_nf_depth_attempted`, `max_nf_depth_accepted`, `max_ev_depth_used`, `max_scr_depth_attempted`, `min_accepted_k`, `min_attempted_k`.
- Interpretation rule for Q4 (cost increase): Scheme A aborts early on `drive_near`, so compare B and C full-trajectory costs directly and report cost per simulated second (`wall_time_s / t_reached` and `n_solve_calls / t_reached`) for context, plus B vs A overhead on regression cases where A completes.

## 8. Unit tests after runs and sealing

`src/test_a004.py` run with locked interpreter `-B -m unittest`: at least 7 test methods verifying:
1. Frozen input sha256 unchanged (T006 dg_solver, cases, t006_params, author `material.py` and tex).
2. Preflight bounds test passed (`all_preflight_pass == True`).
3. Scheme A reproduces T006 saved results on all 12 A runs: status, `n_substeps`, `t_reached` equal, and max abs diff of final state components (`x, v, w, z`) `<= 1e-20` (expect 0.0), and ledger totals match within `1e-20` absolute.
4. Every run's accepted substeps form a contiguous non-overlapping time chain from `t0` to `t_reached` (gaps `<= 1e-12`), last state matches trajectory final node, `delta_E` telescoping error `<= 1e-15`, and per-substep max Newton residual on accepted leaves `<= 1e-12`.
5. Rejected candidates are never in ledger: rows of `_rejected.csv` have no sub_index in `_substeps.csv`, and for A all `nf_depth == 0`; for B Newton failures only bisect below `nf_depth=16` (`max nf_depth` in rejected Newton failures is 16 only if run terminated on Newton failure, and any `nf_depth=16` Newton failure must equal run's terminal failure time and k).
6. Scheme C grid and screen parameters match frozen JSON (`k_max`, `lim_omega`, `lim_lambda`, `lim_rel_motion`) and for completed C runs T006 screen reference values (`max_k_omega`, etc.) are within limits (reported from gates CSV).
7. Cross-scheme common-time comparison table internal consistency (every row marked `exact_cell_time` corresponds to actual cell-end times in both schemes' `_cells.csv`).

After all runs and tests: write English `a004_summary.md` and `source_correspondence.md` (mapping manuscript formulas/lines and T006 code lines), verify `code_snapshot/` matches frozen `src/`, generate `SHA256SUMS.txt` LAST (excluding itself and `logs/build_manifest*`), verify in memory (no extra files created after manifest), log ledger OBS/FAIL and manifest sha256, seal a003. Final T007 `handoff.md` and comprehensive handoff will be placed in a fresh packaging attempt directory `runs/T007/a004/` (or next unused `aNNN` after the sealed experiment directory) that references sealed a001-a003 manifests and hashes, so `a004` remains pure experiment outputs sealed immediately after run.

## 9. Differences from failed a003 and pre-freeze smoke-test disclosure (added before a004 freeze)

- a003 was sealed as a FAILED attempt (manifest sha256 `d53ba09c287c4bfb30d938df63dc79a558297429babef8aa7cc975f7c126907a`, ledger E000211/E000212) after two harness bugs in its `engine_abc.py`: missing `t_wall0`/`t_proc0` initialization (`NameError` after CSV loop) and missing Scheme A guard on Newton-failure bisection.
- Scientific algorithm, all case grids, `1e-12` Newton tolerance, `16` Newton extra bisection cap, `10` event max depth, local screen bounds and gates in Sections 1-8 are UNCHANGED from frozen a003 `pre_registration.md` (sha256 `aafd73ba66a3d566b17106b885b7edadf42315c2fd4421f13957928bb858da31`), except helper/module names renamed from a003 to a004 and `test_a004.py` adds a 9th data-level test (`test_09_scheme_a_no_newton_bisection_in_data`).
- Exact engine fixes vs a003:
  1. `t_wall0 = time.perf_counter()` and `t_proc0 = time.process_time()` are initialized immediately before entering the timed integration loop block (always bound).
  2. In `solve_interval` step 3 `kind == 'newton_failure'`: if `scheme == 'A'`, record the single rejected Newton-failure candidate, set terminal `failure_reason = 'newton_failure'` and immediately return `('FAULT', state_start)` with NO bisection (`n_newton_bisect_splits = 0`). Only `scheme in ('B','C')` bisects Newton failures, and only while `nf_d < nf_max` (`16`).
- Pre-freeze plumbing smoke disclosure: before freezing a004 and before running any preflight or real physics trajectory, an isolated synthetic-stub solver smoke script (stored as `src/smoke_plumbing.py` so it is frozen together with other sources, and run with external temporary directory environment `T007_A004_ROOT` pointing to an OS temp dir outside the repository) is executed once to verify control-flow invariants (A immediate abort on Newton failure with 1 solve call; B recovery with real half-step chaining; B 16-bisection cap left-spine call count 17 and terminal fault; non-Newton domain fault immediate abort; C pre/post screen reject and floor-fault branches; timing and summary JSON write). Stub runs write ZERO files inside `runs/T007/a004` and never call T006 `attempt_substep`. After smoke passes, `code_snapshot` and `data/code_hashes.json` are frozen, then formal preflight, 36 runs, `analyze_a004.py`, and `unittest` (`test_a004.py`) are executed in `a004` exactly per Sections 4-8. The smoke script itself is NOT part of formal trajectory evidence.
- Final T007 `handoff.md` and packaging will be placed in the next fresh unused attempt directory after the sealed experiment directory (`runs/T007/a005/` if a004 completes and seals cleanly, else next unused `aNNN`), referencing sealed a001, a002, a003 and experiment directory manifests and hashes.
