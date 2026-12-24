# T007 a001 Pre-registration (Frozen Before Running Part 1 and Part 4)

Status: FROZEN before executing any Part 1 diagnostic script or Part 4 formal script.
Date basis: T007 START ledger receipt E000191; reading/analytic notes E000192-E000195.

## 0. Governance, scope, and disclosure of prior knowledge

- This attempt is a targeted diagnostic of known historical T006 failures (drive_near three Newton line-search failures and drive_far negative drive work gate miss). It is NOT an independent blind prediction on unknown samples.
- Scope is restricted to law D with two particles, no gravity, no walls, no moving boundaries, no scenery, no morphology search, and no other material law.
- All T006 and author files are read-only. No author physics file, manuscript file, threshold, or historical ledger entry is modified. No dependencies are installed. No git operations are performed.
- T006 frozen verdicts are preserved: T006 remains `all_pass=False` (571/579 run gates), and `drive_far` gate `w_drive_neg_sum < -1e-8` J remains FAILED regardless of what this attempt finds.
- Physical and solver settings for Part 1 come unchanged from T006 a005 `params/t006_params.json` and `src/dg_solver.py` (sha256 `f0da37883fb7089908ff7533a138d7247751d9bc24adaf88307d1e4e46afd34f`).

## 1. Part 1: Contact-failure root-cause diagnosis

### 1.1 Exact reconstruction of the three failed steps

T006 `runs/T006/a005/data/trajectories/<tag>_summary_core.json` records `failure_detail` with `kind='newton_failure'`, `newton_reason='linesearch_failed'`, `k` and `t_start` and `q_pre`:

| tag | failure t_start (s) | failure candidate k (s) | T006 failure q_pre |
|---|---|---|---|
| drive_near_dt1 | 0.017 | 0.001 | 1.0022614467099349 |
| drive_near_dt2 | 0.243046875 | 1.5625e-5 (already depth 5 of nominal dt 0.0005) | 1.0000030673475306 |
| drive_near_dt3 | 0.10775 | 0.00025 | 1.000213720574904 |

The candidate state at `t_start` is read from the LAST data row of `<tag>_trajectory.csv` whose `t` equals `t_start` (CSV floats round-trip via Python `float(repr(...))`). That state is the last accepted substep end state in T006; `integrate_case` aborted before accepting the failing candidate step, so no state after `t_start` was accepted.

Unmodified reconstruction gate (run through imported, unmodified `dg_solver` functions):
- `abs(q_pre_reconstructed - failure_detail.q_pre) <= 1e-15`.
- Unmodified `make_context` + `solve_newton` returns `converged=False`, `reason == 'linesearch_failed'`, and `abs(scaled_resid - failure_detail.scaled_resid) <= 1e-12`.
If this gate fails, STOP Part 1 immediately and record FAIL (reconstruction mismatch).

### 1.2 Observation-only Newton trace (original method unchanged)

`src/diag_contact_failure.py` imports T006 `dg_solver` directly for all residual, contact, discrete-gradient and context evaluations. An observation-only re-implementation of `solve_newton`'s exact control flow logs data without altering any arithmetic:
- Initial guess `Y = [v0m, v1m, w0m, w1m, z0m, z1m]`; tol `newton_tol = 1e-12` on `max(abs(r_scaled))` (checked inside loop at iteration top, plus final check `max_r_final <= tol` exactly as in `dg_solver.solve_newton`), `max_iter=25`, `fd_rel=1e-7`, `fd_floor=0.001`, `max_ls=12`.
- FD Jacobian column `j`: `h_j = fd_rel * max(abs(Y[j]), fd_floor)`, forward difference `(r(Y+h_j e_j)-r(Y))/h_j`.
- Armijo acceptance: `nrm_try < (1 - 1e-4*alpha)*nrm` OR `max_try <= tol`; `alpha` starts at 1.0 and halves at most `max_ls` times (`alpha` sequence for `_ls` in `range(max_ls+1)` = 13 trials, matching T006 `solve_newton`).

Per outer iteration and per line-search trial we log (JSONL + summary CSV):
- `it`, `max_abs_r`, `l2_r`, and group norms of scaled residual: momentum (`r[0:3]`, `r[3:6]`), spin (`r[6:9]`, `r[9:12]`), response (`r[12]`, `r[13]`), plus raw physical residuals `rv0, rv1, rw0, rw1, rz0, rz1`.
- Stage and endpoint geometry at current `Y` and each trial `Y_try`: `q_pre`, `q_stage`, `q_post`, `d_stage`, `s_stage`, normal damping switch state (`q_stage < 1`), approach speed (`-wn`, positive = approaching), `wn`, tangential slip norm `wt_norm`.
- Forces at `Y` and trial: conservative pair force on particle 0 `fc0` (vector and norm), normal damping force on particle 0 `f_dn = (-cn*max(0,-wn)*(q_stage<1))*n` (vector and norm), tangential friction `f_dt` (vector and norm), torques `tau0`, `tau1`.
- Line search trials: `alpha`, branch flag at trial, `nrm_try`, `max_try`, Armijo bound `(1-1e-4*alpha)*nrm`, `accepted`, and rejection reason (`nonfinite_residual`, `armijo_not_satisfied`, or `accepted_maxtol` / `accepted_armijo`).
- Per-iteration Jacobian: `cond_2` from SVD, `sigma_min`, `sigma_max`; FD perturbation `h_j` per column; whether FD perturbation crosses `q_stage = 1` (`(q_stage(Y) < 1) != (q_stage(Y + h_j e_j) < 1)`), count and column indices crossing. Also branch flips between consecutive accepted iterates.
- FD sensitivity auxiliary (on the final iterate and at `it=1`): recompute Jacobian for `fd_rel` in `[1e-6, 1e-7, 1e-8, 1e-9]` and report relative Frobenius difference from baseline `J` and number of FD columns crossing `q=1`.

Observation-only certificate gate: traced Newton must give identical final `Y` (exact array equality) and identical `reason` and `n_iter` as unmodified `solve_newton` on all 3 cases. If not, trace harness is buggy -> STOP and seal failed attempt.

### 1.3 Residual jump measurement at `q_stage = 1`

Because `q_stage(Y)` is continuous in `Y` while the normal damping term has a hard `(q_stage < 1)` factor, we measure two quantities:
1. Exact same-point branch-toggle jump: at recorded iterates and trial points, compute `r_b1(Y) - r_b0(Y)` (using fixed-branch residuals defined in 1.4). At fixed `Y`, `wn`, `n`, `n_load` are identical, so this isolates the exact normal-damping jump `-cn*max(0,-wn)*n` and its scaled 14-vector contribution (L2 and max norm, plus group contributions).
2. Crossing jump along the final Newton direction and along the segment from initial guess `Y_init` toward an ON-branch converged root (if found): bracket a `q_stage=1` crossing, bisect `s` in `[0,1]` along the segment for 60 steps (pre-registered `jump_bisection_steps`), and evaluate original residual just on the `<1` side (`r_low`, L2 and max) and just on the `>=1` side (`r_high`, L2 and max) plus their difference (`jump_l2`, `jump_max`). This shows whether the original residual function is discontinuous and by how much compared with `1e-12`.

### 1.4 Fixed-branch auxiliary solves (DIAGNOSTIC ONLY)

Only the normal damping indicator `(q_stage < 1)` is replaced by fixed `b_fix` (0 = OFF, 1 = ON):
`f_d_fixed = (-cn*max(0,-wn)*b_fix)*n + (mu*n_load/sqrt(wt2+eps^2))*wt`, with torques from `f_d_fixed` and all other residuals unchanged. Tangential friction is unchanged (`n_load` is continuous and zero for `q_stage >= 1`).

- Standard pass: T006 `max_iter=25`, `max_ls=12`, tol `max(abs(r_scaled)) <= 1e-12`, from `Y_init`.
- Extended pass (to separate nonexistence of a root from poor Newton basin/globalization): `max_iter=100`, `max_ls=40` (same tol and scaling) from pre-registered seed set:
  - `Y_init`;
  - `Y_init` with relative `v_bar` difference `(vb1-vb0)` scaled by `f` in `[0.5, 0.75, 1.25, 1.5]` (applied to `vb1 = v_cm_bar + 0.5*scale*(vb1-vb0)`, `vb0 = v_cm_bar - 0.5*scale*(...)` with unchanged `v_cm_bar`, spins and `z_bar` unchanged);
  - `Y` solution vectors of converged unmodified single steps of duration `k_fail/2^n` from `state_start` for `n = 1..12` (using smaller-step `Y` directly as a guess vector in unknown coordinates `(vb, wb, zb)`).
- Roots are deduplicated at `||Y_a - Y_b||_inf < 1e-10`.
- Companion initial-guess check on the ORIGINAL unmodified solver at `k_fail`: run original T006 `solve_newton` (original tol/settings) from every seed above, and also original residual equations with extended `(max_iter=100, max_ls=40)` from every seed above. Any converged result is still checked against original residual norm `<= 1e-12` (unmodified `solve_newton` by definition has no fixed branch, so convergence already implies a self-consistent root of the original discrete step). This directly tests whether initial guess / Newton basin rather than nonexistence caused the failure.
- Self-consistency check (MANDATORY before any physical interpretation):
  - For `b_fix=0`: self-consistent iff `q_stage(Y_star) >= 1.0` (original stage branch is OFF there).
  - For `b_fix=1`: self-consistent iff `q_stage(Y_star) < 1.0` (original stage branch is ON there).
  - Also verify original unmodified `max(abs(scaled_residual(Y_star))) <= 1e-12` (certificate that fixed-branch residual equals original residual at that point).
  - Non-self-consistent roots (e.g. an OFF-branch root with `q_stage < 1`, or an ON-branch root with `q_stage >= 1`) are recorded as `INVALID_NON_SELF_CONSISTENT` and NEVER reported as valid physical step solutions. We also report `q_post` and `q_pre` at each root for information only.

### 1.5 Local single-step halving ladder (diagnostic, not Scheme B trajectory run)

For `n = 0, 1, ..., 20`, evaluate ONE candidate T006 discrete step of duration `k_n = k_fail / 2^n` starting from the FROZEN reconstructed state `state_start` at `t_start`, using unmodified `solve_newton` and unmodified `settings`. Record convergence, `reason`, `n_iter`, `scaled_resid`, `q_pre`, `q_stage`, `q_post`, and branch flag. No chaining of subsequent steps and no mutation of T006 results. This tests whether local shortening of the failing time step yields a converged self-consistent discrete step and whether the converged-`k` region is monotone or intermittent.

### 1.6 Root-cause classification rules (decided in advance)

For each of the 3 failed steps we classify the cause from evidence into one or more of:
- `q1_branch_nonselfconsistent_both_branches`: at current `k`, no converged fixed-branch root satisfies its own `q_stage` condition (even if branch roots exist, each lies on the wrong side of `q_stage=1`), OR a branch oscillation occurs. (We distinguish subcases: roots exist on both branches but both are non-self-consistent vs one or both branch solves fail to find a root.)
- `q1_discontinuity_linesearch_chatter`: traced Newton exhibits branch flips / rejected trials caused by branch switching and nonzero residual jump at `q_stage=1` prevents Armijo convergence, even if a self-consistent root may exist nearby.
- `local_step_size_too_large_for_branch_structure`: smaller `k` steps from the same state converge cleanly to a self-consistent root.
- `numerical_jacobian_fd_issue`: evidence that FD columns cross `q=1` or Jacobian is badly conditioned/inconsistent under `fd_rel` refinement in a way that materially changes steps.
- `initial_guess_or_scaling_issue`: initial guess outside basin of a self-consistent branch root while other pre-registered seeds find a self-consistent root of the ORIGINAL unmodified equations.
A conclusion that the `q=1` switch is the root cause requires direct evidence (residual jump + branch mismatch/oscillation + behavior under fixed-branch solves), NOT merely failure location near `q=1`.

## 2. Part 4: Independent drive_far negative drive-work analysis

### 2.1 Independence and non-retroactivity

`src/drive_far_analytic.py` derives everything from case parameters (`h, rho, K, Gamma, delta, lambda, mu, epsilon`, `c`, `gamma`, `u_spec`, `initial_state`, `T`) WITHOUT importing T006 `dg_solver` or author `material.py` / `substrates.py`. It reads T006 saved CSV/JSON only for the final comparison step.

Non-retroactivity: T006's frozen `w_drive_neg_sum < -1e-8` J gate remains FAILED. We never edit `t006_params.json`.

### 2.2 Geometric non-interaction proof (analytic, no trajectory integration)

1. For `q >= 1`: normal compression term `comp = max(0, 1/q - 1) = 0` so `A(q) = 0`, `A'(q) = 0`, normal load `N_ij` proportional to `-A'(q) = 0` (kills tangential friction too), normal damping indicator `q < 1` is 0 (kills normal damping). Thus dissipative force `f_d = 0` for ALL `q >= 1`, and conservative repulsion `K h^3 A(q)` is 0. Only cohesion `B(q)` acts for `1 < q < 1+delta`, and `B(q) = B'(q) = 0` for `q >= 1+delta = 1.2`. Hence for `q >= 1.2` all pair forces and pair z-gradients vanish identically.
2. Uncoupled internal ODE for particle i: `eta_i z_i' + kappa_i z_i = chi_i gamma_i A sin(omega t)` with `A=0.2`, `omega = 2*pi/0.8`. Invariant interval lemma: if `|z_i(0)| <= Z_i*` where `Z_i* = max(|z_i(0)|, chi_i*gamma_i*A/kappa_i)`, then at `z_i = Z_i*` outward derivative is `<= 0` and at `z_i = -Z_i*` inward derivative is `>= 0`, so `|z_i(t)| <= Z_i*` for all `t >= 0` rigorously. Numerical values: `Z_0* = max(0.05, 0.08) = 0.08`, `Z_1* = max(0.03, 0.06) = 0.06`.
3. Radius sum upper bound: `s(t) = r_0 + r_1 = h(exp(lambda z_0) + exp(lambda z_1)) <= h(exp(0.12*0.08) + exp(0.12*0.06)) = s_max`. Cutoff distance upper bound: `d_cut_max = 1.2 * s_max`.
4. Bootstrap / no-first-crossing argument: while `q >= 1.2`, all pair forces and torques are zero, so both particles follow exact ballistic straight lines `x_i(t) = x_i(0) + t v_i(0)`. Their separation is `d_lin(t) = ||a + t w_rel||` with `a*w_rel > 0`, so `d_lin(t) >= d_lin(0) = d_0` for all `t >= 0`. Since `d_0 > d_cut_max` with positive margin and initial `q(0) = 1.5 > 1.2`, a first time `t_c` with `q(t_c) = 1.2` is impossible (before `t_c` free flight holds and `d_lin(t_c) >= d_0 > 1.2 s_max >= 1.2 s(t_c)`, contradiction). Therefore `q(t) >= q_min_analytic = d_0 / s_max > 1.2` for all `t in [0, T]` (indeed all `t >= 0`), and the uncoupled ODE holds on the entire trajectory.

We also report (as observation, not as the proof) T006 saved `drive_far` trajectory node minimum `d` and `q` and maximum `|U_pair|`.

### 2.3 Closed-form solution and independent cross-checks

With `alpha_i = kappa_i/eta_i`, `F0_i = chi_i gamma_i A / eta_i`, `omega = 2*pi/T`:
- `C_i = F0_i*alpha_i/(alpha_i^2 + omega^2)`
- `D_i = -F0_i*omega/(alpha_i^2 + omega^2)`
- `E_i = z_i(0) - D_i`
- `z_i(t) = C_i sin(omega t) + D_i cos(omega t) + E_i exp(-alpha_i t)`
- `z_i'(t) = C_i omega cos(omega t) - D_i omega sin(omega t) - alpha_i E_i exp(-alpha_i t)`
- Drive generalized force `p_i(t) = v_h chi_i gamma_i A sin(omega t)` with `v_h = 4*pi*h^3/3`.
- Signed instantaneous drive power on particle i: `P_i(t) = p_i(t) * z_i'(t)`; total signed power `P_tot(t) = P_0(t) + P_1(t)`.

Checks:
- Max `|eta_i z_i' + kappa_i z_i - chi_i gamma_i u(t)|` on 10001 uniform points in `[0,T]` `< 1e-13`.
- Independent `scipy.integrate.solve_ivp` (DOP853, `rtol=1e-13`, `atol=1e-15`) on uncoupled ODE max `|z_ivp - z_exact| <= 1e-12` and max `|z_ivp' - z_exact'|` reported.
- Closed-form antiderivative `F_i(t)` of `P_i(t)` (explicit formula in source docstring and report) verified by comparing `F_i(b)-F_i(a)` against independent `scipy.integrate.quad(P_i, a, b)` on 500 uniform subintervals to absolute difference `< 1e-20` J per particle (gate `antiderivative_quad_interval_abs_tol = 1e-20`). Also report 5-point central-stencil derivative residual as informational.

### 2.4 Sign-change times and exact work integrals

- Scan `P_tot` (and `P_0`, `P_1` for supporting report) on `N=200000` uniform intervals of `[0,T]`, find all sign-change brackets (including exact zeros if any), refine each root with `brentq` (`xtol=1e-14`, `rtol=1e-14`), verify monotonic simple root (`|P'| > 0` at root reported).
- Exact continuous work on each sign interval is evaluated by exact antiderivative difference `F(t_b) - F(t_a)`:
  - **M1 (primary, T006-matching continuous limit)**: negative part of SUMMED power integrated: `W_neg_cont_M1 = sum_{intervals where P_tot<0} [F_tot(t_b)-F_tot(t_a)]` (equals `int min(P_tot,0) dt`). Positive part `W_pos_cont_M1 = sum over P_tot>0 intervals`.
  - **M2**: each particle's negative power separately then added: `W_neg_cont_M2 = sum_i int min(P_i(t),0) dt` (and positive `W_pos_cont_M2`).
  - Signed total `W_drive_cont_total = W_pos_cont_M1 + W_neg_cont_M1` (also equals `sum_i (F_i(T)-F_i(0))`).
- Independent `scipy.integrate.quad` on each sign interval (`epsabs=1e-30`, `epsrel=1e-12`) cross-checks antiderivative sums to `< 1e-20` J.
- Continuous energy-balance identity check: `W_drive_cont_total - (W_pot(T)-W_pot(0) + D_resp_cont)` `< 1e-18` J, where `W_pot = sum v_h kappa_i z_i^2 / 2` and `D_resp_cont = int sum v_h eta_i (z_i')^2 dt` (analytic antiderivative of `z_i'^2` or `quad` with `points=roots`).

### 2.5 Comparison with T006 saved results and three definitions of negative work

Also compute exact-z discrete T006-convention quantities for `k` in `[0.004, 0.002, 0.001]`: for each uniform step `[j*k, (j+1)*k]`, `W_sub_exact = p(t_mid)*(z_exact(t_end)-z_exact(t_start))` summed over particles; then `M3_exact = sum_{W_sub_exact < 0} W_sub_exact` (negative part of per-substep total drive work -- T006 discrete rule).

From T006 a005 raw files (read-only):
- `<tag>_substeps.csv`: recompute `W_pos_t006 = sum(W_drive where >0)`, `W_neg_t006 = sum(W_drive where <0)` (`M3_T006`), `W_tot_t006`. Check against `*_metrics.json` (`w_drive_pos_sum`, `w_drive_neg_sum`) and `run_summaries.json` to `< 1e-20` J absolute.
- Compare `W_neg_t006` to `M3_exact` and to `W_neg_cont_M1`: report absolute and relative differences (`|W_neg_t006 - ref| / |ref|`). Pre-registered consistency gates: relative difference `< 0.02` (2%) for all three k against BOTH `M3_exact` and `W_neg_cont_M1` (justification: preliminary analytic quadrature in E000195 showed exact-z discrete and continuous M1 agree within ~0.09% at k=0.004, whereas a 5x error is ~400% discrepancy; 2% is far tighter than factor-5 and far looser than expected discretization).
- Also compare T006 node `z` values (`_trajectory.csv`) against `z_exact` (max abs error, reported) to show T006 state accuracy is not the source of the gate failure.

Final verdict categories for Part 4 (all four explicitly answered with evidence):
1. Was original `-1e-8` threshold mis-estimated? (compare expected magnitude vs exact M1/M2/M3).
2. Are different negative-work definitions (`M1` vs `M2` vs `M3`) numerically different enough to explain the gap? (quantify `M2` vs `M1` and `M3` vs `M1`).
3. Is there a numerical computation error in T006's `W_drive` accumulation? (test by agreement of T006 `M3_T006` with independent `M3_exact` and energy identity).
4. Is evidence insufficient? (only if checks fail).

## 3. Outputs and sealing

- All formal scripts write with exclusive `'x'` mode inside `runs/T007/a001/`, pure ASCII.
- Logs, raw JSONL/CSV traces, branch-fixed root tables, local halving ladder table, Part 4 JSON/CSV, and unit-test outputs saved under `a001`.
- After all a001 runs finish, write English `a001_summary.md` and `source_correspondence.md` (mapping formulas to manuscript lines and T006 code lines), copy code into `code_snapshot/` (before run or exact copy check), freeze code sha256 before running, generate `SHA256SUMS.txt` LAST (excluding itself and logs of manifest build), verify with `sha256sum -c` (`sha256sum` in Git Bash or Python hashlib check) and never modify a001 afterward.
- Record ledger PLAN before runs and OBS/FAIL after each command with exit codes and output paths.
