# T006 Pre-registration: Law D Two-Particle Time Integration and Contact Energy Audit

Status: FROZEN before any Layer 1 numeric check and before any trajectory run. All thresholds below are fixed in advance. Never relax a threshold after seeing results. Any code or test fix after execution starts must preserve the failed version and run in a NEW attempt directory (`runs/T006/a002`, etc.).

Program label: `Two-particle time integration diagnostic program (pairwise discrete energy gradient); NOT a production solver`.

Language and environment: English pure-ASCII attachments, ledger bodies and `handoff.md`; easy-to-understand Chinese for communication with Philip. Locked interpreter `runs/T002/a003/.venv/Scripts/python.exe` (Python 3.13.14, NumPy 2.3.5, SciPy 1.17.0) with `-B` on every invocation. Standard library plus locked NumPy and SciPy only; SciPy is used only for version verification (and internally by read-only author `material.py` cKDTree). No dependency installation, no git commit or push. Author files, manuscript, `protocol.json` and all older attempts are strictly read-only.

## 1. Scope and carried corrections

In scope: law D (`dilation`) two material points advancing `x, v, omega, z` with internal contact only. No gravity, no walls, no fixtures, no moving boundaries, no scenery, no external scene friction coefficient, no other laws A/Q/K/F, no morphology or mission search, no full task runner.

Carried review conclusions (mandatory):
1. `/s` IS present in `atomlab/material.py` line 41 (`-p["mu"]*k*a/s/np.sqrt(...)*wt`); the earlier missing-`/s` claim was withdrawn in E000113 per E000110. Not treated as a defect here.
2. T004's saturation `Spush` residual cannot isolate manuscript discrete projection dissipation (E000111). T006 main tests forbid reaching saturation (`abs(z) >= 1`) and apply NO `z` clipping or projection; projection reaction `xi = 0` and ledger term `P_proj = 0.0` identically. Projection dissipation at `z = +-1` is NOT tested and NOT claimed.
3. T005 verified only instantaneous fixed-state contact force, spin moment and loss against independent algebra (E000128, E000133), NOT time integration.
4. Internal material contact uses `mu = .65`; scenery uses the world friction coefficient (manuscript line 555, E000131). T006 has no scenery and uses internal `mu = 0.65` in all protocol physical cases. The sole `dissipation_enabled=False` switch is a labeled numerical diagnostic control (`cons_ctrl`), explicitly recorded and never mixed into protocol physical results.
5. At `q = 1` normal damping is a hard on/off switch (`c_n[-w_n]_+(-n)*(q<1)`), while tangential friction load `N_ij = K h^3[-A'(q)]/s` tends continuously to 0 as `q -> 1+` because `A'(q) -> 0` (`B'(1) = 0` too). `D_contact_n` and `D_contact_t` are therefore recorded and gated separately.

## 2. Mass, inertia, legal parameters and physical constants

Physics dictionary in `params/t006_params.json` equals `protocol.json` physics: `h = 0.025`, `rho = 8.0`, `K = 20000.0`, `Gamma = 0.25`, `delta = 0.2`, `lambda = 0.12`, `mu = 0.65`, `epsilon = 0.005`.

- `v_h = 4*pi*h^3/3 = 6.544984694978737e-05`.
- Inertial mass `m = rho*v_h = 5.235987755982989e-04` (computed `0.0005235987755982989`).
- Spin inertia `I = 2*m*h^2/5 = 0.4*m*h^2 = 1.3089969389957476e-07`.
- SOURCE line 489: shell interaction radius `r_i = h*exp(lambda*z_i)` changes with `z`, while inertial core and mass/inertia `m`, `I` remain constant. Hence no `dm/dz` kinetic-energy term exists.
- Material row `c_i = (b_i, chi_i, eta_i, kappa_i)` legal ranges (line 491): `b, chi` in `[0, 1]`, `eta` in `[0.25, 4]`, `kappa` in `[0.5, 2]`. Every case checked by builder assertions. Broadcast efficacy `gamma = [1.0, 1.0]` is inside world range `U[.92, 1.02]` (line 641).
- Drive generalized force `p_i = v_h*chi_i*gamma_i*u(t)` with `|u| <= 1` and `|du/dt| <= 8` asserted for every case (`cases.json` fields `u_max_abs_bound`, `udot_max_abs_bound`).
- Pair potential `U_pair(d, z0, z1) = K*h^3*A(q) - Gamma*h^2*b0*b1*B(q)`, `q = d/(r0+r1)`, `A(q) = 0.5*max(1/q-1, 0)^2`, `B(q) = 1` for `q <= 1`, `(1-t^2)^2` for `1 < q < 1+delta` with `t = (q-1)/delta`, `0` for `q >= 1+delta`. Onsite `W = sum_i v_h*kappa_i*z_i^2/2`. `U_pair` is C1 at `q=1` and `q=1+delta` (second derivative jumps). Core resolution fault threshold `1.4*h = 0.035` m.

## 3. Exact discrete equations solved (pairwise discrete energy gradient)

Full source citations and derivations are in `source_correspondence.md`. Summary of the actual solved system:

For a substep of duration `k` from state `(x^-, v^-, omega^-, z^-)` to `(x^+, v^+, omega^+, z^+)`, solve for 14 unknowns `Y = (v_bar0(3), v_bar1(3), omega_bar0(3), omega_bar1(3), z_bar0, z_bar1)`:
- Position update: `x_i^+ = x_i^- + k*v_bar_i`, midpoint position `x_bar_i = 0.5*(x_i^- + x_i^+) = x_i^- + 0.5*k*v_bar_i`, displacement `dx_i = k*v_bar_i`.
- Velocity endpoint: `v_i^+ = 2*v_bar_i - v_i^-`, so `v_bar_i = 0.5*(v_i^- + v_i^+)` and `v_i^+ - v_i^- = 2*(v_bar_i - v_i^-)`.
- Spin endpoint: `omega_i^+ = 2*omega_bar_i - omega_i^-` (`omega_bar_i = 0.5*(omega_i^- + omega_i^+)`).
- Internal endpoint: `z_i^+ = 2*z_bar_i - z_i^-`, so `dz_i = 2*(z_bar_i - z_i^-)`.
- Stage command: `u_stage = u(t_start + k/2)`, `p_bar_i = v_h*chi_i*gamma_i*u_stage`.

Discrete gradient of `U_pair` in scalar triple `y = (d, z0, z1)`:
- `y_minus = (d_minus, z0_minus, z1_minus)`, `y_plus = (d_plus, z0_plus, z1_plus)` where `d_minus = |x_j_minus - x_i_minus|` and `d_plus = |x_j_plus - x_i_plus|` (geometric endpoint norms), `y_bar = 0.5*(y_minus + y_plus)`, `delta_y = y_plus - y_minus`.
- Metric `W_m = diag(1/h^2, 1, 1)` (physical nondimensionalization: `d` measured in units of `h`, `z` dimensionless; constant metric independent of step state, so format remains symmetric/time-symmetric).
- `gm = grad_y U_pair(y_bar)` analytic (`solver_grad`). If `den = delta_y^T W_m delta_y > dg_denom_min = 1e-28`: `G = gm + ((U(y_plus) - U(y_minus)) - gm.delta_y)/den * (W_m*delta_y)` (`branch = secant_correction`); else `G = gm` (`branch = continuous_limit`).
- Unnormalized `n_bar = (a_plus + a_minus)/(d_plus + d_minus)` with `a_plus = x_j_plus - x_i_plus`, `a_minus = x_j_minus - x_i_minus` (NOTE: `d_plus, d_minus` used in `n_bar` denominator are geometric norms of `a_plus, a_minus`). Exact identity `n_bar . (a_plus - a_minus) = d_plus - d_minus`.
- Conservative force on particle 0 `F_c0 = G[0]*n_bar`, on particle 1 `F_c1 = -F_c0`. Parallel to midpoint separation `x_bar1 - x_bar0`. Central conservative force produces NO spin torque (manuscript line 558, T005 verified).

Stage contact (`dissipation_enabled` flag):
- Geometry at midpoint: `x_bar0, x_bar1`, `z_bar0, z_bar1`, `r_bar_i = h*exp(lambda*z_bar_i)`, `s_bar = r_bar_0 + r_bar_1`, `d_bar = |x_bar1 - x_bar0|`, `q_bar = d_bar/s_bar`, `n_s = (x_bar1 - x_bar0)/d_bar`, single contact point `c_stage = x_bar0 + (r_bar_0/s_bar)*(x_bar1 - x_bar0)`, lever arms `ab0 = c_stage - x_bar0`, `ab1 = c_stage - x_bar1` (satisfy `ab0 - ab1 = x_bar1 - x_bar0` exactly).
- Stage velocities are solved `v_bar_i` and `omega_bar_i`. Slip `w_s = v_bar1 + omega_bar1 x ab1 - v_bar0 - omega_bar0 x ab0`, `wn_s = w_s.n_s`, `wt_s = w_s - wn_s*n_s`, normal load `N_s = K*h^3*(-A'(q_bar))/s_bar`, `c_n = 0.5*h^2*sqrt(rho*K)`.
- When `dissipation_enabled=True` (all physical cases): force on particle 0 `f_d = c_n*max(0,-wn_s)*(-n_s)*(q_bar < 1) + mu*N_s*wt_s/sqrt(|wt_s|^2 + eps^2)`, force on particle 1 `-f_d`, torques `tau_0 = ab0 x f_d`, `tau_1 = ab1 x (-f_d)`. Powers `D_c_n_pow = c_n*max(0,-wn_s)^2*(q_bar<1)` and `D_c_t_pow = mu*N_s*|wt_s|^2/sqrt(|wt_s|^2+eps^2)`. Then `f_d . w_s = D_c_n_pow + D_c_t_pow` and mechanical power into pair is `-D_c_n_pow - D_c_t_pow`.
- When `dissipation_enabled=False` (`cons_ctrl` only): `f_d = 0`, `tau = 0`, all contact dissipation powers zero. `c` (including internal `mu = 0.65`) is not modified.

14 equations (all enforced to Newton tolerance):
1. Linear momentum (6): `m*2*(v_bar_i - v_i^-) - k*(F_c_i + f_d_i_on_particle) = 0`.
2. Spin (6): `I*2*(omega_bar_i - omega_i^-) - k*tau_i = 0`.
3. Interior response (2, `xi = 0`): `v_h*eta_i*2*(z_bar_i - z_i^-)/k + G[1+i] + v_h*kappa_i*z_bar_i - p_bar_i = 0`. Here `v_h*kappa_i*z_bar_i` is exact midpoint derivative of quadratic `W` and satisfies midpoint work identity `v_h*kappa_i*z_bar_i*dz_i = W_i_plus - W_i_minus`.

Nonlinear solver (CHOICE, `t006_params.json` `solver`):
- Zero-order predictor `Y^(0) = (v0_minus, v1_minus, w0_minus, w1_minus, z0_minus, z1_minus)` (stage values initialized to start-of-step values).
- Forward finite-difference Jacobian columns with `h_j = newton_fd_rel*max(|Y_j|, newton_fd_floor)` = `1e-7*max(|Y_j|, 1e-3)`.
- Solve `J*step = -r` via `numpy.linalg.solve`. Armijo backtracking on Euclidean norm `||r||_2`: accept trial step if `||r_try||_2 < (1 - 1e-4*alpha)*||r||_2` OR `max_j|r_try_j| <= newton_tol`; `alpha` starts at 1.0 and is halved up to `newton_max_linesearch = 12` times.
- Fixed step-start scaling denominators: `s_f = m*v_scale` with `v_scale = max(0.05, ||v0_minus||, ||v1_minus||)` (impulse units: raw momentum residual `m*2*(vb-vm) - k*F` is impulse); `s_t = I*w_scale` with `w_scale = max(1.0, ||w0_minus||, ||w1_minus||)`; `s_z_i = 2*v_h*eta_i/k`. Scaled residual `r_s = raw / s` componentwise. Converged iff `max_j |r_s_j| <= newton_tol = 1e-12` within `newton_max_iter = 25` iterations.

Newton failure and event policies (CHOICE, task section 6 aligned):
- T006 intentionally does NOT do manuscript line 1191's silent substep refinement on Newton failure or 16 extra bisections. Any Newton non-convergence at ANY attempted substep aborts that run immediately (`status = FAILED`, `failure_reason = newton_failure` with reason detail), preserving partial CSVs. Disclosed as a diagnostic-policy choice/deviation from full production fault handling.
- Core guard rejects attempted substep if non-finite endpoint, or `min(d_minus, d_plus, d_mid) < 0.035` (`core_separation_fault`), or `max(|z0_plus|, |z1_plus|, |z_bar0|, |z_bar1|) >= 1.0` (`z_saturation_or_out_of_bounds`). Main tests also gate `max abs(z) <= 0.98` and `min d >= 0.04` (stricter than fault thresholds). No `z` clipping anywhere in the main solver.
- Pair interaction for two particles is always evaluated analytically from scalar `q` on every candidate substep; no pair neighbor list is frozen and nothing is omitted across cutoff (`1+delta = 1.2`). Author `material.internal` used for cross-check builds its own KDTree each call and its query radius `2*r_max*(1+delta)` is never smaller than `s*(1+delta)`, so no active pair is missed.

## 4. Event subdivision, minimum substep and nominal clock alignment

Each trajectory has fixed nominal control intervals `[t0 + n*dt_nom, t0 + (n+1)*dt_nom]` for `n = 0 .. N_nom-1` with `N_nom = round((T-t0)/dt_nom)`. Substeps never cross nominal interval boundaries and always partition the nominal interval contiguously from its start state.

For an attempted substep `[t_s, t_s + k]` at recursion depth `depth` starting from the last accepted state:
1. Solve Newton on candidate substep. If not converged -> immediate run `FAILED` (no halving on Newton failure).
2. Check finite/core/z guards. If violated -> immediate run `FAILED` (partial CSVs kept).
3. Compute three-point booleans at `(q_pre, q_stage, q_post)` where `q_pre = q(x_minus, z_minus)`, `q_stage = q(x_bar, z_bar)` from `stage_contact`, `q_post = q(x_plus, z_plus)`:
   - `contact_switch` if `(q < 1)` values are not all equal;
   - `cutoff_switch` if `(q >= 1 + delta)` values are not all equal;
   - `command_kink` if any `u_kinks` time `tk` lies strictly inside `(t_s + 1e-15, t_s + k - 1e-15)` (for `drive_near` `tk = 0.05` is exactly on all three nominal grids, so `command_kink` splits are expected 0; code still implements exact kink-time splitting if an interior kink were present).
4. If `command_kink` present: split exactly at `tk` into `[t_s, tk]` and `[tk, t_s+k]` from the solved left substep endpoint state (no interpolation), continuing recursion on each piece. Kink recursion depth increments `depth + 1` and has a hard recursion guard at `max_depth + 20` (`command_kink_split_fault` failure).
5. Else if `contact_switch` or `cutoff_switch` present and `depth < event_max_depth = 10`: bisect duration in half (`k/2`) and recurse left half from start state, then right half from left's accepted endpoint state. (Rejected unsplit candidate Newton solves are discarded; only accepted substeps advance state or ledger.)
6. Else (`depth >= 10` with switch still detected): ACCEPT this converged true discrete substep with `is_min_bracket = 1` and record a localized event with `termination_reason = bracketed_to_min_substep_accepted`, `t_est = 0.5*(t_left + t_right)`, `bracket_width = t_right - t_left = dt_nom/2^10`, `direction` (`down` if `q_pre >= thr` and `q_post < thr`, `up` if `q_pre < thr` and `q_post >= thr`, else `stage_excursion_endpoints_same_side`), `q_pre, q_stage, q_post`, `n_substeps_in_nominal`, `n_splits_in_nominal`, plus full pre/post `(x, v, omega, z)` of that substep in `data/contact_events.csv`.
   Rationale: a genuine crossing bracket has different endpoint contact booleans by definition, so demanding boolean agreement at the minimum substep could never terminate. Accepting the converged minimum dyadic substep preserves exact discrete telescoping (no state jump) and gives a guaranteed-finite localization bracket of width `k_min = dt_nom/2^10` (`1.220703125e-7` s for coarse contact `dt_nom = 0.000125` s). Trajectory convergence is then separately judged on coarse nominal grids as `dt_nom` halves (`dt_nom/2^10` also halves proportionally).

## 5. Per-substep and integrated energy and momentum ledger

Total energy at nodes: `E_tot = KE_tr + KE_sp + W + U_pair`, with `KE_tr = 0.5*m*(|v0|^2 + |v1|^2)`, `KE_sp = 0.5*I*(|w0|^2 + |w1|^2)`, `W = sum v_h*kappa_i*z_i^2/2`, `U_pair` from `solver_u` (cross-checked against `ref_pair.u_pair` and author `material.internal` `energy`).

Required separate ledger quantities on every accepted substep (`*_substeps.csv`) and summed per nominal interval (`*_nominal_steps.csv`) and run (`run_summaries.json` `ledger_totals`):
- `ke_tr_pre/post`, `ke_sp_pre/post`, `W_pre/post`, `Upair_pre/post` and `E_pre/post`.
- Signed drive work: `W_drive_step = sum_i p_bar_i*dz_i` (can be positive or negative).
- Internal response damping dissipation: `D_resp_step = sum_i v_h*eta_i*(dz_i)^2/k >= 0`.
- Normal contact dissipation: `D_contact_n_step = k*c_n*max(0,-wn_s)^2*(q_bar<1) >= 0`.
- Tangential contact dissipation: `D_contact_t_step = k*mu*N_s*|wt_s|^2/sqrt(|wt_s|^2+eps^2) >= 0`.
- Projection work term: `P_proj = 0.0` (zero projection applied; reaction `xi = 0`).
- Total energy residual: `R_disc_sub = (E_post - E_pre) - (W_drive - D_resp - D_contact_n - D_contact_t)`.

Why the identity holds algebraically: pairing momentum equations with `k*v_bar_i` gives `Delta KE_tr` and `k*(F_c_i.v_bar_i + f_d_i.v_bar_i)`; pairing spin equations with `k*omega_bar_i` gives `Delta KE_sp` and `k*sum tau_i.omega_bar_i`. Using `dx_i = k*v_bar_i`, `n_bar.(a_plus-a_minus) = d_plus - d_minus` and `G.delta_y = Delta U_pair`, conservative mechanical work equals `-Delta U_pair` exactly (up to float roundoff), and stage contact mechanical work `k*sum(f_d_i.v_bar_i + tau_i.omega_bar_i) = -k*f_d.w_s = -k*D_c_power = -(D_contact_n_step + D_contact_t_step)`. Pairing response equation with `dz_i` gives `D_resp_step + Delta W + G_z.dz = sum p_bar_i*dz_i = W_drive_step`. Summing all pairings yields `Delta E_tot = W_drive_step - D_resp_step - D_contact_n_step - D_contact_t_step` for every converged substep, even on a substep crossing the `q=1` hard switch (the switch only changes which continuous branch `q_bar` sits in; the solved discrete equations still pair exactly).

Linear and total angular momentum:
- Per-substep linear momentum `P = m*(v0 + v1)` and total angular momentum about fixed origin 0 `L_tot = x0 x (m*v0) + x1 x (m*v1) + I*(omega0 + omega1)` logged in trajectory CSV. Momentum drift uses ALL trajectory node rows (not only nominal ends), `max_t ||P(t) - P(0)||` divided by reference scale `P_ref_scale = max(||P(0)||, 2*m*0.05)` (with `m = 5.235987755982989e-4` kg). Angular drift uses `max_t ||L_tot(t) - L_tot(0)|| / L_ref_scale` with `L_ref_scale = max(||L_tot(0)||, 2*I*1.0 + m*0.05*initial_d)`. Both reference scales fixed from initial state only. Since internal forces cancel and stage moments about the shared contact point cancel (`ab0 - ab1 = x_bar1 - x_bar0`) and `F_c` is parallel to midpoint separation, both are conserved to Newton residual roundoff on no-external-force runs (including drive runs, because `p_i` acts on internal `z` only and exerts no external force or moment).

Auxiliary continuous quadrature (NOT a gate): composite trapezoidal integral on nominal nodes of author continuous `power - sum v_h*eta*rate^2 - loss` evaluated at full node velocities/positions via `material.internal` is stored as `metrics.quad_dE_minus_int_aux` and compared only diagnostically with endpoint `Delta E`. For `cons_ctrl` it is skipped (author continuous `loss` includes protocol contact loss disabled in that control). Discrete audit NEVER uses node quadrature for pass/fail.

## 6. Paper line 1193 exact citation vs task gates and three separated criteria

Manuscript line 1193 verbatim:
"Predefine relative tolerances of `10^{-6}` on free momentum drift against the reference momentum scales, `10^{-3}` on integrated energy residual relative to `1+` total absolute work, and `10^{-3}` on unaccounted projection loss as a fraction of `1+` supplied energy. At rest, no command and no external driving permit no increase of total energy beyond the numerical tolerance."

Interpretation applied:
- The `1e-3` normalization object is integrated energy residual divided by `1 + total absolute work` (not divided by `1 + E_tot`, and not a relative error of position trajectories). It belongs to the full manuscript acceptance suite (with scene, walls, saturation etc.) at line 1193. T006 reports `norm_e_rel = max(|sum R_disc_sub|, |ledger_identity_gap|)/(1 + total_abs_work)` and `total_abs_work = sum_substeps(|W_drive| + D_resp + D_contact_n + D_contact_t)` for every run and checks BOTH the paper `1e-3` (`manuscript_1e3_energy_check` in `run_summaries_gates.csv`) and T006's stricter task gate `<= 1e-10`.
- Unaccounted projection loss fraction gate `1e-3` relative to `1 + supplied energy`: in T006 `P_proj = 0` identically (zero projection, `xi = 0`), so unaccounted projection loss is identically `0`, reported and checked via exact `P_proj == 0` and energy identity gate. T004's RK4 stage-clip residual is NOT reused or reinterpreted.
- Free momentum drift `1e-6` relative to `P_ref_scale` is checked on all runs (stronger coverage; drive has no external linear momentum input). Angular drift also gated `< 1e-6`.
- Undriven (`u = 0` identically, six runs `free, cons_ctrl, norm_app, tan_spin, enter, exit`): total energy must not increase above initial beyond numerical tolerance, gated `max_t (E_tot(t) - E_tot(0)) <= 1e-14` J (plus manuscript rest-case principle discussed; none of our six undriven cases starts at rest, and general undriven non-increase is a stronger theorem of the flow).
- Three separate criteria never conflated:
  1. Nonlinear equation solve accuracy: `max_newton_scaled_resid <= 1e-12`, `max_newton_iters_used <= 25`.
  2. Discrete energy identity and pairing accuracy: `norm_e_rel <= 1e-10` (and `<= 1e-3` paper line), `max_abs_R_disc_sub <= 1e-14` J, `max_pairing_resid_abs <= 1e-16` J where `pairing_max = max(max_dg_work_pair_resid, max_damp_power_resid, max_dw_work_err)` (pure algebraic pairing identities independent of Newton tolerance), plus raw-CSV recomputation consistency `max(|(E_post-E_pre)-sum| error, time boundary gap) <= 1e-14`.
  3. Trajectory convergence across step halving: RMS differences on common coarse nominal nodes (below), NEVER inferred from small energy residual alone.

## 7. Layer 1 frozen states, checks and exact tolerances

Generator `src/build_layer1_states.py` produces `params/layer1_states.json` (no DG or author call inside generator). 14 states across groups:
- `basic`: `L1_d_pos`, `L1_d_neg`, `L1_all_dz`
- `zero_components`: `L1_pure_z_fixed_x` (both `x0`, `x1` fixed exactly, both `z` change), `L1_pure_z0_fixed_x` (`x` fixed, only `z0` changes), `L1_zero_increment` (`x` and `z` endpoints identical, `delta = 0` exact)
- `kinks` (`q=1` boundary): `L1_cross_q1_down`, `L1_cross_q1_up`, `L1_exact_q1_end` (ends at `q=1.0`), `L1_near_q1_below` (`0.9999999 -> 0.9999998`), `L1_near_q1_above` (`1.0000001 -> 1.0000002`)
- `cutoff` (`q=1.2` boundary): `L1_cutoff_down` (`1.23 -> 1.17`), `L1_cutoff_up` (`1.18 -> 1.22`)
- `central_direction` (non-unit `n_bar`, `norm(n_bar) - 1` about `-0.025`): `L1_oblique_nbar` (tilt `0.45` rad between `a_minus` and `a_plus`; builder asserts `|norm(n_bar)-1| > 1e-3`).

All 14 states satisfy `min(d_minus, d_plus, d_mid) >= 0.035` and `max |z| < 0.99` (builder asserts; observed min separation `0.04783`). Each has `u_stage = 0.15`, `gamma = [1,1]`, legal `c`, nonzero stage velocities and spins (`vb1, wb1` except where zero velocities/spins are intentionally part of `zero_components` cases; contact cross-check still valid).

Layer 1 gates (`t006_params.json` `gates.layer1`):
1. Analytic gradient cross-check `solver_grad` vs `ref_pair.grad_u` at `(d = 1.06*0.05, z0 = 0.03, z1 = -0.02)` and `(d = 0.94*0.05, ...)` for `b=(0.8, 0.6)`: max abs component difference `<= 1e-13`.
2. `substrates_u_match`: `|author substrates.potential(d_plus) - potential(d_minus) - du_ref_stdlib| <= substrates_u_abs + substrates_rel*abs(du_ref)` with `substrates_u_abs = 1e-15`, `substrates_rel = 1e-11`.
3. `dg_inner_work_identity`: `|G.delta_y - du_ref_stdlib| <= work_inner_atol + work_inner_rtol*abs(du_ref_stdlib)` with `work_inner_atol = 2e-17`, `work_inner_rtol = 1e-11`. Expected `du_ref_stdlib` computed by `ref_pair.u_pair` using pure stdlib `math` from endpoint scalar distances (independent of `dg_solver.solver_u` code path).
4. `n_bar_inner_identity`: `|n_bar.(a_plus - a_minus) - (d_plus - d_minus)| <= n_bar_identity_atol = 1e-15` using pure-Python list vectors and scalar `math` distances.
5. `action_reaction`: `||F_c0 + F_c1|| <= action_reaction_atol = 1e-22` (exact zero vectors give 0).
6. `cartesian_plus_z_work_equals_neg_dU`: `|(W_cart + W_z_work) + du_ref_stdlib| <= cartesian_work_atol = 2e-17` where `W_cart = F_c0.dx0 + F_c1.dx1` and `W_z_work = G[1]*dz0 + G[2]*dz1`.
7. `central_force_parallel_midpoint_sep`: `||F_c0 x mid_sep|| / (||F_c0||*||mid_sep||) <= central_direction_rel_atol = 1e-12` (0 if `F_c0 = 0` and `mid_sep != 0`). Also for `L1_pure_z_fixed_x` `dx0 = dx1 = 0` so `W_cart = 0` and formula reduces to pure z work (`d_minus == d_plus` geometrically).
8. `zero_increment_exact_limit_branch` for `L1_zero_increment`: requires `branch == "continuous_limit"`, `max|delta| == 0.0`, `max|G - gm| == 0.0`, `du_ref == 0.0` exact.
9. Continuous limit sequence from `limit_specs` in `layer1_states.json`:
   - Fixed midpoint `(d_bar = 0.05375, z0_bar = 0.05, z1_bar = -0.04)`, base increments `(dd_base = 0.003, dz0_base = 0.15, dz1_base = -0.12)`, `scales = [1.0, 0.1, 0.01, 0.001]`. At scale `s`, scalar endpoints are `d_bar - 0.5*s*dd_base` and `d_bar + 0.5*s*dd_base` (and similarly for `z0_bar, z1_bar` with `dz0_base, dz1_base`); 3D endpoints use fixed center `x_mid_center = [0.03, -0.01, 0.02]` and directions `u_dir = unit([0.6,0.8,0])` and `u_plus = cos(0.25)*u_dir + sin(0.25)*perp_dir`. Builder verified all 8 limit endpoints have `q` strictly inside `(1.02, 1.18)` (smooth cohesive branch, away from `q=1` and `q=1.2` kinks) and `d >= 0.035`.
   - Compare `G(s)` from `discrete_grad_pair` against independent `ref_pair.grad_u` at DG's midpoint `y_bar`; error `E(s) = max_j |G_j(s) - grad_ref_j(y_bar)|`. Expected `O(s^2)` decrease.
   - Gates: `limit_error_strict_monotone` (`E(s0) > E(s1) > E(s2) > E(s3)`) and `limit_error_ratio_last_over_first` (`E(0.001)/E(1.0) <= 1e-4`; asymptotic `s^2` gives `~1e-6`).
   - Why scales stop at `1e-3` (pre-run float64 conditioning analysis, BEFORE running DG): `U_pair` is of order `-5e-5` J so `u_plus - u_minus` suffers catastrophic cancellation of absolute size `~ulp(U) ~ 1e-20`; dividing by `den ~ s^2*den_base` and multiplying by `delta_z ~ s` gives roundoff error in `G` growing like `~1e-19/s`. At `s = 1e-8` this noise floor (`~1e-11`) would swamp smooth `O(s^2)` signal regardless of formula correctness. Choosing `[1.0, 0.1, 0.01, 0.001]` keeps the entire gated sequence in the smooth asymptotic regime while testing scale ratios of 1000.
10. Stage contact power and author cross-checks on all 14 states (stage state `(x_bar, v_bar, omega_bar, z_bar)`):
   - Independent pure-Python `ref_contact_independent` (stdlib `math` only) computes contact point, lever arms, slip, `f_d`, torques and `loss = slip.f_d` from manuscript lines 543-565 without calling `dg_solver` or `atomlab`.
   - `stage_contact_power_consistency`: `max(|p_mech_ref + (dc_n_ref + dc_t_ref)|, |(dc_n_solver + dc_t_solver) - (dc_n_ref + dc_t_ref)|) <= stage_power_balance_abs = 1e-15`.
   - Author `material.internal` moving minus static baseline at identical `(x, z, c, u, gamma)` isolates dissipative contact force on particles 0 and 1: max vector difference against reference and against solver `f_d` `<= author_contact_abs + author_contact_rel*||f_d_ref||` (`author_contact_abs = 1e-12`, `author_contact_rel = 1e-10`). Author `moment` vs reference torques uses same limit. Author `loss` vs reference `loss` uses same limit.
   - Author `internal` `energy` at stage vs `W_ref + U_pair_ref` `<= substrates_u_abs + substrates_rel*abs(E_pot_ref)`.

Layer 1 outputs (`data/layer1_gates.csv`, `data/layer1_state_details.csv`, `data/layer1_limit_sequence.csv`, `data/layer1_summary.json`). Script returns exit code 0 iff all gates pass, else exit code 2. Per frozen stop rule: if Layer 1 fails (exit nonzero or `all_pass=False`), `run_trajectories.py` refuses to run any trajectory and exits 4.

## 8. Layer 2 cases, three halved timesteps and saturation/core-avoidance basis

Eight cases across seven required categories (category 7 split into far and near broadcast pair for breadth). All have `t0 = 0`, `gamma = [1, 1]`, three `dt_nom` values related by exact factors `[1, 2, 4]` (`dt_factors` in `cases.json`); `u(t)` continuous forms implemented in `make_runtime_case`. Full numerical `initial_state` (`x, v, w, z`) in `params/cases.json`. Frame convention in builder: `n = unit(axis)`, `e1 = unit(cross(ref, n))`, `e2 = unit(cross(n, e1))`, `v0 = v_com - 0.5*v_rel`, `v1 = v_com + 0.5*v_rel` with `v_rel = vrn*n + vrt*e1`; `spin_spec = [s_n0, s_e2_0, s_n1, s_e2_1]`.

Summary table (`dt` in seconds, `T` end time):

1. `free` (cat 1, no contact no interaction): `q0 = 8.0`, `c = [[0.7,0.8,1.5,1.2],[0.6,0.7,2.0,1.5]]`, `z0 = [0.15,-0.1]`, `v_com = [0.03,-0.02,0.01]`, `vrn = 0.05, vrt = 0.04`, `w` set to `[[0.4,-0.3,0.2],[-0.2,0.5,0.3]]`, `u = 0`, `dissipation_enabled = True`, `T = 1.0`, `dt_nom = [0.01, 0.005, 0.0025]`. Initial `d = 0.40125` m, stays far (`q` grows beyond 8) so `U_pair = 0` and contact terms identically zero; exact analytic solution `v = v(0)`, `omega = omega(0)`, `x(t) = x0 + t*v0`, `z_i(t) = z_i0*exp(-(kappa_i/eta_i)*t)`.
2. `cons_ctrl` (cat 2, interaction present with contact dissipation OFF control): `q0 = 1.03`, `c = [[0.6,0.5,2.0,2.0],[0.6,0.5,2.0,2.0]]`, `z0 = [0,0]`, `v_com = [0.02,0.01,-0.01]`, `vrn = -0.22, vrt = 0.08`, `spin_spec = [0,3,0,-2]` (nonzero spin about `e2`), `u = 0`, `dissipation_enabled = False` (labeled numerical diagnostic switch only: sets stage `f_d = 0` and `D_c = 0` in solver step; `protocol.json` and `material.py` untouched, internal `mu = .65` untouched, internal response damping `D_resp` STILL ACTIVE and ledgered so `Delta E_tot = -D_resp` under the discrete identity), `T = 0.08`, `dt_nom = [0.000125, 0.0000625, 0.00003125]`. Static symmetric-z sublevel: `d_min >= 0.04826`, `|z| <= 0.2833`.
3. `norm_app` (cat 3, initial contact normal approach): `q0 = 0.99`, `c = [[1.0,0.5,2.0,2.0],[1.0,0.5,2.0,2.0]]`, `z0 = [0,0]`, `v_com = [0.01,0,0.005]`, `vrn = -0.25, vrt = 0`, spins 0, `u = 0`, `dissipation_enabled = True`, `T = 0.06`, `dt_nom = [0.000125, 0.0000625, 0.00003125]`. Static symmetric-z sublevel: `d_min >= 0.04744`, `|z| <= 0.4250`.
4. `tan_spin` (cat 4, initial contact tangential and spin): `q0 = 0.99`, `c = [[0.4,0.5,2.0,2.0],[0.4,0.5,2.0,2.0]]`, `z0 = [0,0]`, `v_com = [0.015,-0.01,0.01]`, `vrn = -0.10, vrt = 0.25`, `spin_spec = [4.0,20.0,-2.0,-15.0]`, `u = 0`, `dissipation_enabled = True`, `T = 0.05`, `dt_nom` same 3 values. Static symmetric-z sublevel: `d_min >= 0.04575`, `|z| <= 0.7197`.
5. `enter` (cat 5, from `q > 1` into `q < 1`, also crosses cohesive cutoff `1.2`): `q0 = 1.25` (outside `1.2`), `c = [[0.4,0.5,2.0,2.0],[0.4,0.5,2.0,2.0]]`, `z0 = [0,0]`, `v_com = [0,0.01,0]`, `vrn = -0.40, vrt = 0.05`, spins 0, `u = 0`, `dissipation_enabled = True`, `T = 0.06`, `dt_nom` same 3 values. Static symmetric-z sublevel: `d_min >= 0.04649`, `|z| <= 0.5893`.
6. `exit` (cat 6, exit from contact): `q0 = 0.99`, `c = [[0.4,0.5,2.0,2.0],[0.4,0.5,2.0,2.0]]`, `z0 = [0,0]`, `v_com = [-0.01,0,0.01]`, `vrn = +0.35, vrt = 0.05`, spins 0, `u = 0`, `dissipation_enabled = True`, `T = 0.05`, `dt_nom` same 3 values. Static symmetric-z sublevel: `d_min >= 0.04704`, `|z| <= 0.4930`.
7. `drive_far` (cat 7a, legal broadcast far pair): `q0 = 1.5`, `c = [[0.4,0.8,2.0,2.0],[0.3,0.6,2.5,2.0]]` (unequal `b` and `chi` test asymmetric material response to a single shared broadcast), `z0 = [0.05,-0.03]`, `v_com = [0.02,0.01,0]`, `vrn = 0.05, vrt = 0.02`, `w = [[0.3,0.2,0.1],[-0.1,0.4,0.2]]`, `u(t) = 0.2*sin(2*pi*t/0.8)` (`|u| <= 0.2`, `|u_dot| <= 1.5708 <= 8`), `dissipation_enabled = True`, `T = 0.8`, `dt_nom = [0.004, 0.002, 0.001]`. Cauchy-Schwarz + 3D potential sublevel grid envelope: `d_min >= 0.04760`, `|z| <= 0.58`.
8. `drive_near` (cat 7b, legal broadcast near cohesive pair): `q0 = 1.06`, `c = [[0.5,0.8,1.5,2.0],[0.5,0.8,1.5,2.0]]`, `z0 = [0,0]`, `v_com = [0.01,0,0.005]`, `vrn = -0.06, vrt = 0.02`, spins 0, `u(t) = min(0.2, 4.0*t)` (`u_max = 0.2 <= 1`, slew `4.0 <= 8`, kink at `t = 0.05` exactly on all three nominal grids `0.001, 0.0005, 0.00025` at indices 50, 100, 200), `u_kinks = [0.05]`, `dissipation_enabled = True`, `T = 0.4`, `dt_nom = [0.001, 0.0005, 0.00025]`. Cauchy-Schwarz + 3D potential sublevel grid envelope: `d_min >= 0.04840`, `|z| <= 0.38`.

Basis for avoiding core fault and internal saturation (computed BEFORE trajectories, no trajectory integration):
- Undriven symmetric-`z` cases (`cons_ctrl, norm_app, tan_spin, enter, exit`): when `b0 = b1`, `kappa0 = kappa1`, `eta0 = eta1`, `u = 0` and `z0(0) = z1(0)`, the internal response equations are permutation-equivariant in `(z0, z1)` and `z0 = z1` is an invariant manifold of the exact ODE (tangential velocity and spin affect `z` only through scalar separation `d(t)`). On that manifold `E_tot(t) <= E_tot(0)` (energy dissipation theorem), so scanning the 1D potential curve `V(d, z) = v_h*kappa*z^2 + U_pair(d, z, z)` (`n_grid = 4000` over `q` in `[0.55, 3.0]`, `n_z = 300` over `z` in `[-0.85, 0.85]`) bounds `(d, z)` along the trajectory. All five give `d_min_grid >= 0.04575` (core ratio `>= 1.307` above `0.035`) and `|z|_grid <= 0.7197` (well below `0.98` and `1.0`). Label honestly: grid-sampled sublevel scan, not interval-arithmetic proof; the live solver independently aborts on any `d < 0.035` or `|z| >= 1` and we gate `min d >= 0.04` and `|z| <= 0.98`.
- Driven cases: Cauchy-Schwarz bound on cumulative drive work. For continuous flow with `xi = 0` and `D_contact >= 0`, `E(t) <= E(0) + W_drive_tot` and `D_resp_tot = W_drive_tot - (E(t)-E(0)) <= W_drive_tot + E_drop_max` where `E_drop_max = max(0, E(0) + coh)` because `E_tot >= -coh` (`KE, W, A >= 0` and minimum `-coh` at `B = 1` well bottom). With `C = int sum_i p_i(t)^2/(v_h*eta_i) dt = sum_i v_h*chi_i^2*gamma_i^2/eta_i * int u(t)^2 dt`, Cauchy-Schwarz gives `W_drive_tot <= sqrt(C*D_resp_tot)`. Solving `X - sqrt(C*X) - E_drop_max <= 0` yields `X_max = ((sqrt(C)+sqrt(C+4*E_drop_max))/2)^2` and rigorous `W_drive_bound = sqrt(C*X_max)`. Then `U_pot_total(d, z0, z1) <= E_tot(0) + W_drive_bound` along ANY trajectory. Scanning that 3D sublevel on `d` grid `0.030..0.090` step `0.0002`, `z0, z1` grid `-1..1` step `0.02` gives the bounds in items 7 and 8. Full numbers and method stored in each case's `static_enclosure` field and `data/static_case_enclosures.json`.
- Pre-freeze parameter refinement disclosure (ledger E000143, done before any Layer 1 or trajectory output): an initial `drive_far` candidate (`kappa` 1.0/1.2, `b = 0.5`) had an energy sublevel set containing `|z| = 1` (`W(z)` cost at `z=1` smaller than cohesive well depth), so it was replaced by the stiffer `kappa = 2` design above while still pre-freeze. Similarly `limit_specs` scales were fixed by a priori float64 cancellation analysis. Also note pre-freeze `build_cases.py` failed once on `TypeError` (`abs(list)`) before writing `cases.json` and was fixed and rerun with exit 0 (logs `build_cases_v2_*` and `build_cases_v3_*` preserved). An earlier pre-freeze shell one-liner truncated `pre_registration.md` during an ASCII-clean rewrite and it was immediately rewritten in full with pure ASCII before freezing; pre-freeze hashes were not yet recorded at that point.

## 9. Trajectory common gates and reference scales (all runs)

Evaluated by `src/run_trajectories.py` from raw CSV files read back from disk. Exact `gates.trajectory` values in `t006_params.json`:

- `run_completed`: `status == "COMPLETED"`, `n_nominal_completed == n_nominal_planned`, `abs(t_reached - T) <= 1e-11`.
- `newton_scaled_resid_max <= 1e-12` and `newton_iters_max <= 25`.
- `norm_energy_identity_rel <= 1e-10` (defined `max(|R_disc_sum_substeps|, |ledger_identity_gap|)/(1 + total_abs_work)`) AND `manuscript_1e3_energy_check` `norm_e_rel <= 1e-3` reported/gated alongside.
- `max_abs_R_disc_sub <= 1e-14` J.
- `max_pairing_resid_abs <= 1e-16` J (`max(max_dg_work_pair_resid, max_damp_power_resid, max_dw_work_err)`).
- `momentum_drift_rel <= 1e-6` (max over all trajectory nodes `||P(t)-P(0)|| / P_ref_scale`, `P_ref_scale = max(||P(0)||, 2*m*0.05)`).
- `angular_drift_rel <= 1e-6` (max over all trajectory nodes `||L_tot(t)-L_tot(0)|| / L_ref_scale`, `L_ref_scale = max(||L_tot(0)||, 2*I*1.0 + m*0.05*initial_d)`).
- `z_abs_max <= 0.98` (max of node `|z|` and summary stage+endpoint `z_abs_max`).
- `min_d_min >= 0.04` (min over all node `d` and substep `d_pre, d_stage, d_post`), and `core_fault_min_d_guard >= 0.035`.
- Local screens (manuscript line 1191): `k_omega_max <= 0.2`, `k_lambda_max <= 0.2`, `pred_rel_motion_max_m <= 0.0025` m (`= 0.1*h`), `actual_rel_motion_max_m <= 0.0025` m (supporting stricter check, margin huge at pre-freeze screen scan). `local_screens` definition: block-isotropic mechanical tangent Hessian bound `h_norm = max(|U_dd|, |U_d|/d)` giving `omega_loc = sqrt(2*h_norm/m)`, and response row-sum bound of `H_zz/(v_h*eta)` giving `lambda_loc`.
- Nonnegativity and projection: all `D_resp, D_contact_n, D_contact_t >= 0.0` exact and all `P_proj == 0.0` exact.
- Raw CSV ledger and boundary consistency: max of per-substep `|(E_post - E_pre) - (W_drive - D_resp - D_contact_n - D_contact_t)|` and substep/trajectory time boundary gaps `<= 1e-14`.
- `substep_dc_independent_formula_err <= 1e-20` J: recomputing `D_contact_n` and `D_contact_t` independently from logged `k, q_stage, d_stage, wn_stage, wt_norm_stage` with manuscript scalar formula and comparing to CSV columns (recovers `s_stage = d_stage/q_stage`).
- `author_stage_loss_and_node_energy_crosscheck`: for every accepted substep of every `dissipation_enabled=True` run, call read-only `material.internal` at reconstructed stage state `(0.5*(x_pre+x_post), 0.5*(v_pre+v_post), 0.5*(w_pre+w_post), 0.5*(z_pre+z_post))` and compare author `loss` against ledger `(D_contact_n + D_contact_t)/k` with per-substep tolerance `author_stage_loss_abs + author_stage_loss_rel*abs(loss_author)` = `1e-14 + 1e-11*loss_author`, requiring `0` violations and `0` author exceptions; ALSO call `material.internal` at every post node and require `|author_energy - (W_post + U_pair_post)| <= author_node_energy_abs = 1e-15` J. For `cons_ctrl` (`dissipation_enabled=False`) only the node energy cross-check applies (stage `loss` skipped by `if case["dissipation_enabled"]`, while `D_contact == 0` is gated in `case:d_contact_total_zero`).
- For all six `u = 0` undriven runs: `undriven_energy_increase_max = max_t(E_tot(t) - E_tot(0)) <= 1e-14` J.

## 10. Case-specific physical and event gates (frozen `gates.case_specific`)

- `free`: `max_tr |U_pair| <= 1e-15`, `max_sub D_contact_total <= 0.0` (i.e. identically 0), `max_sub |W_drive| <= 0.0` (identically 0); PLUS free exact analytic solution check on ALL fine-grid nominal end-state CSV rows (including `t=0`, 401 rows for `dt = 0.0025`): max abs `x` component error `<= 1e-11`, `v` component error `<= 1e-12`, `omega` component error `<= 1e-12`, `z` error `<= 1e-7` (analytic Cayley estimate of z discretization error `~4e-8`, computed before running).
- `cons_ctrl`: `q_min` (min of node and stage `q`) `< 0.999` (proves compressive contact actually entered despite control flag), max over nodes and particles of `||omega(t) - omega(0)|| < 1e-12` (central conservative force gives no spin torque and `dissipation_enabled=False` removes contact torque, so spin stays constant), `sum D_contact_total == 0.0` exact.
- `norm_app`: `q0 - q_min >= 1e-4` (compression deepens from 0.99), `sum D_contact_n > 1e-10` J (normal damping dissipates positive energy), `sum D_contact_t <= 1e-20` J (pure normal collinear approach has no tangential slip/friction loss), `max_{nodes,i} ||omega_i(t)|| < 1e-8` rad/s (no spin excitation from pure normal force).
- `tan_spin`: `sum D_contact_t > 1e-10` J (friction dissipates), `sum D_contact_n > 1e-12` J (initial normal approach also dissipates), `max_{nodes,i} ||omega_i(t)-omega_i(0)|| > 0.05` rad/s (contact torque changes spin).
- `enter`: `q_min < 0.999`, `n_cross_q1_down >= 1` (at least one localized `q=1` downward bracket with `q_pre >= 1` and `q_post < 1`), `cross_cutoff` events with `direction == "down"` count `>= 1` (crosses `q=1.2` cutoff), every `cross_q1` event satisfies `bracket_width <= (dt_nom/2^10)*1.000001`, and every nominal CSV interval with `contact_pre_nom != contact_post_nom` has at least one recorded `cross_q1` event in that `nominal_index` (`q1_nominal_transitions_all_bracketed`). Also universal Newton failure / core / z abort rule: if any attempted substep fails Newton or domain guards at minimum step, run is `FAILED` and fails `run_completed` (never silently accepted).
- `exit`: `q_max > 1.001` (escapes initial `q=0.99` compression across `q=1`), `n_cross_q1_up >= 1`, number of substeps with `1.0 < q_stage < 1.2` `>= 1` (visits cohesive tail at stage), `sum D_contact_t > 1e-10` J, plus the same `q=1` bracket width and nominal transition coverage checks. Normal contact dissipation `D_contact_n` is NOT required positive on `exit` because initial motion is outward separation (`wn > 0` where normal damping is physically zero); it is reported and verified against exact formula.
- `drive_far`: sum of positive substep `W_drive` values `> 1e-8` J and sum of negative substep `W_drive` values `< -1e-8` J (sinusoidal command both injects and absorbs energy). Whether `U_pair` stays identically zero is NOT assumed (initial `q=1.5` outside cutoff but shell swelling and motion could enter `q<1.2`); `max |U_pair|` recorded as diagnostic only.
- `drive_near`: `sum W_drive > 1e-8` J (net positive broadcast energy injected over ramp-and-hold). Whether `q` enters `<1` is recorded (`n_cross_q1`, `D_contact_*`) and not pre-assumed.

All 24 runs execute in the exact `run_order` list of `t006_params.json` (Layer 1 first as separate script and gated prerequisite, then `free, cons_ctrl, norm_app, tan_spin, enter, exit, drive_far, drive_near` each at dt index 1, 2, 3, then convergence analysis and unit tests). If an individual trajectory run hits a hard fault or Newton non-convergence, `integrate_case` aborts only that run (writing partial CSVs and a `FAILED` core summary) and `run_trajectories.py` continues the remaining pre-registered runs unchanged to reveal step-size dependence, while overall `all_pass = False`. Any unhandled harness exception stops the script immediately and is preserved in stderr log.

## 11. Trajectory self-convergence rule and RMS definitions

Common comparison times are the coarse-grid nominal endpoints `t_n = t0 + n*dt_coarse` for `n = 0 .. N_c` (`N_c = round(T/dt_coarse)`). Because subdivision never crosses nominal interval endpoints, these times are exact nominal interval endpoints (`nom_idx = n*dt_factor`, factors `[1, 2, 4]`) of the medium and fine runs, with NO interpolation. Verification checks `|t_a - t_b| <= 1e-11` and presence of all indices; missing nodes set differences to sentinel `1e9` (fail convergence cleanly).

RMS differences at common times (`n = 0 .. N_c`):
- `D_pos(a, b) = sqrt( sum_{n, i in {0,1}, k in 0..2} (x_{i,k}^{(a)}(t_n) - x_{i,k}^{(b)}(t_n))^2 / (6*(N_c+1)) )` (meters)
- `D_z(a, b) = sqrt( sum_{n, i} (z_i^{(a)}(t_n) - z_i^{(b)}(t_n))^2 / (2*(N_c+1)) )`
- `D_v(a, b)` analogous over 6 velocity components (diagnostic).

Frozen rule per case (`gates.convergence`):
- Mandatory position gate: `D_pos(coarse, medium) <= pos_floor` (`1e-13` m) OR `D_pos(medium, fine) < D_pos(coarse, medium)`.
- Mandatory `z` gate: `D_z(coarse, medium) <= z_floor` (`1e-12`) OR `D_z(medium, fine) < D_z(coarse, medium)`.
- Supporting diagnostic (recorded, not a standalone pass/fail criterion per `t006_params.json` rule): velocity RMS rule with `vel_floor = 1e-12` and estimated orders `p = log2(D_cm/D_mf)` for pos, z and v when above floors and denominator `> 0`.
- `free` exact analytic gates as in section 10 are mandatory for `free` case convergence pass (`conv_case_pass = pos_ok and z_ok and free_ok`).
Case convergence passes iff `pos_ok and z_ok` (and `free_ok` for `free`); overall `all_convergence_pass` requires all 8 cases.

## 12. Failure classification, stop rules and output paths

Failure taxonomy when a discrepancy occurs (code `classify_failure` assigns initial label; `handoff.md` and Chinese report give honest interpretation):
- Nonlinear solver failure (`newton_failure`, residual above `1e-12` or max iterations): solver/convergence failure, never accepted as a valid step.
- Discrete energy/pairing residual failure: format/ledger pairing or Newton residual accumulation issue; compare `R_disc` vs pure pairing residuals `pairing_max` (pairing is Newton-independent) to localize cause.
- State domain guard failure (`d < 0.04` or `< 0.035`, `|z| > 0.98` or `>= 1.0`, undriven energy increase `> 1e-14`): trajectory entered forbidden regime or conservation broken; NOT hidden by clipping.
- Trajectory step convergence failure: discrete energy identity may still pass while trajectory fails step convergence - explicitly distinguished and reported as such.
- Author kernel cross-check failure vs independent-reference failure: author instantaneous kernel was already verified in T005; a mismatch localizes stage reconstruction/cross-check or time-integration discrepancy, never blamed on author code without independent evidence.

Stop rules (verbatim intent frozen in `t006_params.json` `stop_and_failure_rules`):
1. `verify_inputs.py` failure (wrong Python/NumPy/SciPy version, any SHA256 mismatch on frozen files or `code_snapshot` copies, any read-only author/manuscript hash change, pre-existing output files, or `src/__pycache__` present): STOP immediately, do not run Layer 1 or trajectories.
2. Layer 1 gate failure: STOP before any trajectory run (`run_trajectories.py` also refuses if `layer1_summary.json` missing or `all_pass` false). Preserve outputs and record `FAIL` in ledger.
3. Trajectory run fault (Newton non-convergence, non-finite state, core separation `< 0.035`, `|z| >= 1`): abort only that run, preserve partial CSVs and `FAILED` summary JSON; continue other pre-registered runs unchanged for diagnostic comparison; overall `all_pass = False` and exit code 3 at end of `run_trajectories.py`.
4. Never relax tolerances or thresholds after seeing results. Any fix to integration/reference/test code after frozen run starts requires keeping failed files untouched and running a new attempt directory (`runs/T006/a002` etc.). Frozen `src/` files in a failed attempt are never modified after freeze; only immutable new attempt directories receive fixes.

Pre-registered output paths (all inside attempt root):
- `params/t006_params.json`, `params/cases.json`, `params/layer1_states.json`
- `pre_registration.md`, `source_correspondence.md`
- `src/*.py` (`common_paths.py`, `ref_pair.py`, `dg_solver.py`, `static_budget.py`, `build_cases.py`, `build_layer1_states.py`, `verify_inputs.py`, `layer1_checks.py`, `run_trajectories.py`, `test_t006.py`, `build_handoff.py`, `build_manifest.py`)
- `code_snapshot/src/*.py` byte-identical pre-run copies of every executable script, and `data/code_hashes.json` with SHA256 of all `src/*.py`, `params/*.json`, `pre_registration.md` and `source_correspondence.md`
- `data/environment_record.json` (deterministic fields: Python/NumPy/SciPy versions, OS/machine, hash counts, `code_hashes.json` SHA256, errors; no timestamp so byte-identical on reproduction)
- `data/layer1_gates.csv`, `data/layer1_state_details.csv`, `data/layer1_limit_sequence.csv`, `data/layer1_summary.json`
- `data/trajectories/<case>_dt<1..3>_substeps.csv` (every accepted substep with pre/stage/post q, distances, full 9-component energy ledger before/after and signed flux/dissipation terms, residuals, Newton stats, screens, momenta before/after, `sub_index`, `nominal_index`, `depth`, `is_min_bracket`), `<...>_trajectory.csv` (full `x, v, omega, z` at every accepted substep node plus energies, `q`, `d`, `P`, `L`), `<...>_nominal_steps.csv` (per nominal interval substep/split/min-bracket counts, min `k`, max depth used, aggregated residuals/ledger, status), `<...>_nominal_states.csv` (full state and energy/momentum at each completed nominal endpoint), `<...>_summary_core.json` (written immediately after each run for crash resilience) and `<...>_metrics.json` (derived cross-check metrics)
- Aggregates: `data/run_summaries.json`, `data/run_summaries_gates.csv`, `data/convergence_table.csv`, `data/contact_events.csv`, `data/subdivision_summary.csv`, `data/summary.json`, `data/derived_tables.md`
- English `handoff.md` (Question, Source, Method, Expected vs observed, First discrepancy, Reproduce, Evidence, Question for Omar; explicit answers to the six delivery questions), generated from output files by `src/build_handoff.py` with ASCII assertion
- `logs/` stdout/stderr/exit-code files for every executed command, and `SHA256SUMS.txt` generated LAST by `src/build_manifest.py` after all results and `handoff.md` are closed, excluding `SHA256SUMS.txt` itself, `__pycache__` and all `logs/build_manifest*` files so no still-open manifest log is ever hashed.

## 13. Unit tests (`src/test_t006.py`)

Read-only `unittest` suite (8 test methods, writes nothing):
1. Frozen hashes in `data/code_hashes.json` unchanged on disk and `code_snapshot/src` copies identical; no `src/__pycache__`.
2. All 24 expected run keys present in `run_summaries.json` with exact expected case IDs.
3. Layer 1 `all_pass` true and limit ratio within gate; all `layer1_gates.csv` rows `passed == True`.
4. Raw substep telescoping (`fsum(delta_E)` vs node endpoint `E` span `< 1e-13`), substep time continuity, trajectory node `|z| < 1` and `d >= 1.4*h` on every run.
5. `q=1` normal damping hard switch verified from raw CSV (`D_contact_n == 0` whenever `q_stage >= 1` or `wn_stage >= 0`), all contact/response dissipations non-negative, `P_proj == 0`, `cons_ctrl` contact dissipation identically zero.
6. Event brackets in `contact_events.csv` positive width, `t_est` inside bracket, `termination_reason` correct.
7. Every non-custom gate row's `passed` flag in `run_summaries_gates.csv` matches recomputing its comparison from `value` and `limit`; `summary.json` `all_pass` and group flags equal AND of underlying gate/convergence flags.
8. Author `material.py` SHA256 unchanged.
Run command: `python -B -m unittest discover -s src -p "test_t006.py" -v`.
