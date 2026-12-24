# T006 Source and Formula Correspondence (Law D, Two Material Points)

Status labels: SOURCE = literal manuscript or code location read directly; CHOICE = ordinary solver-layer numerical detail fixed by WorkBuddy and frozen in pre_registration.md; INFERENCE = algebraic deduction from the stated equations.

Inputs (read-only, SHA256 verified at creation):
- Manuscript `protocol/Atomic_Robot_Mechanism_Discovery.tex`: `7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14`
- `protocol.json`: `8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf`
- `atomlab/material.py` (Kit copy, byte-identical to `atomicRobotics/atomlab/material.py`): `7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c`
- `atomlab/substrates.py`: `ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b`
- `atomlab/probes.py`: `4d1fcb78eb5ae45c1163dae7c28c1790635bf87708dffd24a954f58138ea90bf`
- Locked interpreter: `runs/T002/a003/.venv/Scripts/python.exe` (Python 3.13.14, NumPy 2.3.5, SciPy 1.17.0). No dependency installed.

Carried review corrections (SOURCE):
1. E000110 / E000113: `material.py` line 41 literally contains `-p["mu"]*k*a/s/np.sqrt(...)*wt`; the `/s` factor IS present. The earlier missing-`/s` claim is withdrawn and is not treated as a defect anywhere in T006.
2. E000110 / E000111: T004's `Spush` residual from stage-clipped RK4 cannot isolate manuscript discrete projection dissipation. T006 main tests avoid `z = +-1` saturation and require zero projection clips, so projection work `xi^T dz` is identically zero in main tests and separately recorded.
3. T005 (E000128, E000133) verified instantaneous two-point contact force, spin moment and loss against an independent reference at fixed state, NOT time integration.
4. E000131: manuscript line 555 explicitly assigns `mu = .65` to internal material contact and the world coefficient to scenery. T006 has no scenery, uses internal `mu = 0.65` for all protocol physical cases, and raises no shared-`mu` question.
5. `q = 1` switch separation (E000131, manuscript lines 549-555): normal damping `c_n[-w_n]_+(-n)` is hard-switched to zero outside compression (`q < 1`), whereas friction load `mu * N_ij` with `N_ij = K h^3 [-A'(q)]/s_ij` tends continuously to zero as `q -> 1+` because `A'(q)` tends to zero (and `B'` is zero at `q=1`). Normal damping and tangential friction are therefore accounted and logged separately.

## 1. Mass, spin inertia, volume, geometry and material parameters

- SOURCE line 489: `v_h = 4*pi*h^3/3` (code `material.py` line 11 `vol = 4*np.pi*h**3/3`), inertial mass `m_i = rho * v_h`, spin inertia `I_i = 2*m_i*h^2/5 = 0.4*m_i*h^2`.
- SOURCE line 489: interaction radius `r_i = h*exp(lambda*z_i)` with `lambda = .12` can change while the inertial core and spin inertia remain fixed. Hence `m_i` and `I_i` are constant in time even while `z_i` changes. No `dm/dz` term exists in kinetic energy.
- SOURCE line 489 numeric values (`h=0.025`, `rho=8` from `protocol.json`): `v_h = 6.544984694978737e-05`, `m_i = 5.235987755982989e-04` (computed `0.0005235987755982989`), `I_i = 1.3089969389957476e-07`.
- SOURCE line 491 and `protocol.json`: `h = 0.025`, `rho = 8.0`, `K = 20000.0`, `Gamma = 0.25`, `delta = 0.2`, `lambda = 0.12`, `mu = 0.65`, `epsilon = 0.005`; legal material coefficients `b_i, chi_i in [0,1]`, `eta_i in [.25,4]`, `kappa_i in [.5,2]`, `c_i = (b_i, chi_i, eta_i, kappa_i)` stored per row of `c` in `material.internal` line 15 (`b, chi, eta, kappa = c.T`).
- SOURCE line 641: world broadcast efficacy `gamma ~ U[.92, 1.02]` (with independent per-point multiplier in `[.99,1.01]` also described at line 641). `gamma = 1.0` is inside the admissible world range and equals the nominal value used in T004.

## 2. Pair potential and continuous conservative derivatives

- SOURCE lines 528-535:
  - `A(q) = 0.5 * max(1/q - 1, 0)^2`
  - `B(q) = 1` for `q <= 1`; `(1 - ((q-1)/delta)^2)^2` for `1 < q < 1+delta`; `0` for `q >= 1+delta`
  - `s_ij = r_i + r_j`, `q = d_ij / s_ij`, `d_ij = |x_j - x_i|`
  - `U_pair(d, z_i, z_j) = K h^3 A(q) - Gamma h^2 b_i b_j B(q)`
  - `W(z) = sum_i v_h kappa_i z_i^2 / 2` (`v_h = vol` in code; `material.py` lines 18-19 and 27-32).
  - Total material potential `U = W + sum_{i<j} U_ij` (`material.py` line 48 returns `energy = W + U_pair`).
- SOURCE line 538: with `n = (x_j - x_i)/d_ij`, conservative force on `i` is `(dU_ij/dd_ij) n` and on `j` is its negative. `substrates.py` line 62-64 sets `du = K h^3 A'(q) - coh B'(q)` (named `du`, actually `dU/dq`) and `radial = du/s`, `force_i = radial*n`. `A'(q) = -max(1/q-1,0)/q^2` (zero at `q>=1`), `B'(q) = -4*t*(1-t^2)/delta` for `0<t<1` and `0` otherwise, `t=(q-1)/delta`.
- SOURCE line 580-581: `dU_ij/dz_i = -lambda * (r_i/s_ij) * q * (K h^3 A'(q) - Gamma h^2 b_i b_j B'(q))`. `substrates.py` line 60 `gradz = -du*q*dr/s` matches.
- SOURCE line 538: `U` and its first derivative are continuous at `q = 1` and `q = 1+delta`, but second derivatives jump (C1, not C2). At `q = 1` the discrete kernel switches normal damping on/off.
- SOURCE line 539: `d_ij < 1.4*h` (numeric `0.035`) is a resolution fault requiring refinement; interpenetrating trajectories rejected. `material.py` line 25 and `substrates.py` line 8 raise via `need(d >= 1.4*h)`. Neighbor lists are acceleration structures only and must be rebuilt before relative motion or swelling consumes buffer; line 1170 forbids freezing a neighbor list across a step that could cross the cutoff.

## 3. Contact force, spin moment, work and normal/tangential split

- SOURCE lines 543-558 (`material.py` lines 35-45):
  - Shared contact point `c_ij = x_i + (r_i/s_ij)(x_j - x_i)`; lever arms from particle centers `a_i = c_ij - x_i` (`ai` in code), `a_j = c_ij - x_j` (`aj = ai - dx`).
  - Surface slip difference `w = v_j + omega_j x a_j - v_i - omega_i x a_i` (velocity of j's surface minus velocity of i's surface at the common point). `wn = w . n`, `wt = w - wn*n` where `n` is unit vector from `x_i` to `x_j`.
  - Normal load `N_ij = K h^3 [-A'(q)]/s_ij` (`>= 0` for `q < 1`, `0` for `q >= 1`). In code `-p["mu"]*k*a/s` equals `+mu*N_ij` because code `a = A'(q) = -comp/q^2` is nonpositive for `q < 1` and zero for `q >= 1`.
  - Force on `i`: `f_d_i = c_n[-wn]_+(-n)*(q<1) + mu*N_ij*wt/sqrt(|wt|^2+epsilon^2)` and force on `j` is `-f_d_i`. `c_n = 0.5*h^2*sqrt(rho*K) = 0.125`. Code line 40 uses `(cn*minimum(wn,0)*(q<1))*normal` which equals `c_n[-wn]_+(-n)` for `q<1` and zero otherwise.
  - Spin moments: `T_i = a_i x f_d_i`, `T_j = a_j x (-f_d_i)`; NO spin moment from the central conservative force (manuscript line 558 sums only `(c_ij-x_i) x f_d_ij`; `material.py` line 44 computes torques only from `damp`). Conservative central force affects translation only.
  - Contact dissipated power `D_c` (code variable `loss`): `D_c = D_c_n + D_c_t` with `D_c_n = c_n[-wn]_+^2 * (q<1)` and `D_c_t = mu*N_ij*|wt|^2/sqrt(|wt|^2+epsilon^2)`. Proposition line 564 gives `-f_d_i . w = -D_c <= 0`; mechanical power input to the pair from `(f_d_i on i, -f_d_i on j, T_i, T_j)` is `-f_d_i . w`. Equivalently `loss` in `material.py` line 45 is `slip . damp = D_c >= 0`.

## 4. Internal response and continuous energy balance

- SOURCE line 573-581: `p_i = v_h * chi_i * gamma_i * u(t)` with `|u| <= 1` and `|du/dt| <= 8`; flow `v_h eta_i dz_i/dt + dU/dz_i + N_{[-1,1]}(z_i) ni p_i`, equivalently unconstrained rate `(p_i - dU/dz_i)/(v_h eta_i)` with outward rate suppressed at saturation. Code `response()` lines 50-52 implements this exact rate; `material.internal` returns `rate` and `power = drive @ rate`, not a time integral.
- SOURCE lines 584-589 (Theorem): for stationary boundaries and no external forces, `dE/dt = sum_i p_i dz_i/dt - sum_i v_h eta_i (dz_i/dt)^2 - D_c`. Note sign: drive power `p^T dz/dt` enters with `+`, internal response damping and contact dissipation subtract.

## 5. Chosen time integration format: pairwise discrete energy gradient (manuscript lines 1156-1188)

Task instructs prioritizing the manuscript's pairwise discrete-gradient format and forbids substituting RK4 or explicit Euler trajectories. The following discrete equations are solved directly.

### 5.1 State and midpoint relations (SOURCE lines 1156, 1165-1175, INFERENCE algebra)

For a step of duration `k` from `t^-` to `t^+ = t^- + k`:
- Positions: `x^+ = x^- + k * v_bar`, `x_bar = (x^- + x^+)/2 = x^- + (k/2) v_bar` where `v_bar` is solved. Hence `dx_i = x_i^+ - x_i^- = k v_bar_i` exactly.
- Spin: unknown `omega_bar`; `omega^+ = 2*omega_bar - omega^-` so `omega^+ - omega^- = 2(omega_bar - omega^-)` and `omega_bar = (omega^- + omega^+)/2`. Spin inertia `I_i` constant.
- Internal state: unknown `z_bar` (two scalars); `z^+ = 2*z_bar - z^-` so `dz_i = z_i^+ - z_i^- = 2(z_bar_i - z_i^-)`, and `z_bar = (z^- + z^+)/2`.
- Drive stage value (CHOICE, linear commands exact average): `u_stage = u((t^- + t^+)/2)`, generalized drive vector `p_bar_i = v_h * chi_i * gamma_i * u_stage` (manuscript symbol `p_bar` in line 1174). Because the discrete response equation below uses this exact `p_bar`, the discrete energy identity holds for this `p_bar` by construction; discrepancy from continuous `integral p(t) dz/dt dt` is reported separately as quadrature/discretization difference.

### 5.2 Discrete gradient of `U_pair` in `(d, z_0, z_1)` and central force direction (SOURCE lines 1158-1170)

Let scalar arguments `y = (d, z_0, z_1)` with `d^- = |x_j^- - x_i^-|`, `d^+ = |x_j^+ - x_i^+|`, midpoint arguments `y_bar = ((d^-+d^+)/2, (z_0^-+z_0^+)/2, (z_1^-+z_1^+)/2)` and increment `delta_y = y^+ - y^- = (d^+ - d^-, z_0^+ - z_0^-, z_1^+ - z_1^-)`.
Physical nondimensionalization (SOURCE line 1163 + CHOICE of constant diagonal metric): measure `d` in units of `h` and `z` in dimensionless units. Equivalent metric matrix on increments is `W_m = diag(1/h^2, 1, 1)` (fixed positive constants independent of step state, so formula is symmetric and time-symmetric).
Define:
`G_y = grad_y U_pair(y_bar) + ((U_pair(y^+) - U_pair(y^-) - grad_y U_pair(y_bar) . delta_y) / (delta_y^T W_m delta_y)) * (W_m delta_y)`,
where `grad_y U_pair = (dU/dd, dU/dz_0, dU/dz_1)` evaluated at `y_bar` with analytic partials (cross-checked against finite differences).
- Exact identity (INFERENCE): `G_y . delta_y = U_pair(y^+) - U_pair(y^-)`, i.e. `G_y . delta_y = Delta U_pair`.
- Continuous limit (INFERENCE): for fixed smooth region, numerator residual is `O(|delta_y|^2)` and denominator `O(|delta_y|^2)`, so `G_y -> grad_y U_pair(y_bar)` as `delta_y -> 0`. At the C1 kinks `q=1, q=1.2` where second derivatives jump, correction remains bounded and `O(|delta_y|)`. CHOICE for machine-tiny denominator: if `delta_y^T W_m delta_y <= 1e-28` (nondimensional squared increment threshold, e.g. `|d^+-d^-| <= 1e-14*h`), use continuous limit `G_y = grad_y U_pair(y_bar)` and verify work identity still holds within preregistered roundoff tolerance.
- `n_bar = (a^+ + a^-)/(d^+ + d^-) = (x_j_bar - x_i_bar) / ((d^+ + d^-)/2)` (SOURCE line 1167). Note `n_bar` is NOT normalized to unit length when `a^+` and `a^-` are not parallel; its exact property is `n_bar . (a^+ - a^-) = d^+ - d^-` (line 1168).
- Conservative force on `i`: `F_c_i = G_y[0] * n_bar`; on `j`: `F_c_j = -F_c_i` (SOURCE line 1170: multiply first entry by `n_bar` for force on `i`, negate for `j`). Parallel to midpoint separation `x_j_bar - x_i_bar` by construction.
- Mechanical work identity (INFERENCE): `F_c_i . dx_i + F_c_j . dx_j = G_y[0] * n_bar . (-(a^+ - a^-)) = -G_y[0]*(d^+-d^-) = -G_y[0]*delta_d`. Together with internal gradient scatter `G_y[1]*dz_0 + G_y[2]*dz_1` and on-site exact midpoint derivative `dW/dz_i(z_bar) = v_h*kappa_i*z_bar_i` (satisfies `v_h*kappa_i*z_bar_i*dz_i = Delta W_i` exactly for quadratic W), total potential change is `Delta(W + U_pair) = -(F_c_i.dx_i + F_c_j.dx_j) + (G_y[1]+dW/dz_0)*dz_0 + (G_y[2]+dW/dz_1)*dz_1`.

### 5.3 Stage contact terms (SOURCE line 1170 "single contact point ... stage velocities ... matching angular updates"; CHOICE of geometric stage point)

Solver-layer interpretation (CHOICE, frozen and disclosed): evaluate dissipative contact geometry at midpoint positions and midpoint internal states:
- `x_bar_i`, `r_bar_i = h exp(lambda*z_bar_i)`, `s_bar = r_bar_0 + r_bar_1`, `d_bar = |x_bar_j - x_bar_i|`, `q_bar = d_bar/s_bar`, `n_stage = (x_bar_j - x_bar_i)/d_bar`.
- Single common contact point `c_stage = x_bar_i + (r_bar_0/s_bar)(x_bar_j - x_bar_i)` and lever arms from stage centers `ab_i = c_stage - x_bar_i`, `ab_j = c_stage - x_bar_j`. Note `ab_i - ab_j = x_bar_j - x_bar_i` exactly.
- Stage velocities are the solved unknowns `v_bar_i` and `omega_bar` (in midpoint rule these are the exact stage velocities AND `(v^-+v^+)/2`, `(omega^-+omega^+)/2`).
- Stage slip `w_stage = v_bar_j + omega_bar_j x ab_j - v_bar_i - omega_bar_i x ab_i`, `wn_s = w_stage . n_stage`, `wt_s = w_stage - wn_s*n_stage`.
- Stage normal load `N_s = K h^3 [-A'(q_bar)]/s_bar` (zero for `q_bar >= 1`).
- Stage dissipative force on particle 0 (`f_d` on i, `-f_d` on j): `f_d = c_n*max(0,-wn_s)*(-n_stage)*(q_bar<1) + mu*N_s*wt_s/sqrt(|wt_s|^2+epsilon^2)` with internal `mu = 0.65` for protocol cases. When solver diagnostic flag `dissipation_enabled` is False (ONLY for the explicitly labeled conservative numerical control, never mixed into protocol physical results), `f_d = 0` and `D_c` terms are zero in the step solve.
- Spin torques: `tau_0 = ab_0 x f_d`, `tau_1 = ab_1 x (-f_d)`.
- Contact dissipated power in the step ledger (INFERENCE from pairing): `f_d_n = c_n*max(0,-wn_s)*(-n_stage)*(q_bar<1)` (force on i). Its normal dot product with `w_stage` is `c_n*max(0,-wn_s)*(-wn_s) = c_n*max(0,-wn_s)^2` because `wn_s = w_stage . n_stage` and `w_stage . n_stage` with `-n_stage` gives `-wn_s`. Therefore `f_d . w_stage = c_n*max(0,-wn_s)^2*(q_bar<1) + mu*N_s*|wt_s|^2/sqrt(|wt_s|^2+epsilon^2) = D_c_power >= 0`. Mechanical power input of `(f_d on i, -f_d on j, torques)` into the mechanical system is `-f_d . w_stage = -D_c_power`. Ledger per substep defines `D_c_n_step = k * c_n * max(0,-wn_s)^2 * (q_bar<1)`, `D_c_t_step = k * mu*N_s*|wt_s|^2/sqrt(|wt_s|^2+eps^2)`, and `D_c_step = D_c_n_step + D_c_t_step = k * (f_d . w_stage)` (all cross-checked numerically and against `material.internal(x_bar, v_bar, omega_bar, z_bar, ...)` `loss` at stage).

### 5.4 Solved discrete equations (SOURCE line 1172-1175 plus spin analog line 1187)

Unknown vector `Y` (14 components) = `(v_bar_0(3), v_bar_1(3), omega_bar_0(3), omega_bar_1(3), z_bar_0, z_bar_1)`:
1. Linear momentum (6 eqs), for each i: `m * (v_i^+ - v_i^-) - k*(F_c_i + f_d_i) = 0`, i.e. `m * 2(v_bar_i - v_i^-) - k*(F_c_i + f_d_i) = 0`, where `F_c_i` is discrete pair force (`F_c_0 = G_y[0]*n_bar`, `F_c_1 = -F_c_0`), `f_d_0 = f_d`, `f_d_1 = -f_d`.
2. Spin (6 eqs), for each i: `I * (omega_i^+ - omega_i^-) - k*tau_i = 0`, i.e. `I * 2(omega_bar_i - omega_i^-) - k*tau_i = 0`.
3. Interior response (2 eqs, valid whenever solution stays strictly inside `(-1,1)` with `xi = 0`): `D_z (z^+ - z^-)/k + grad_z U_pair(y_bar) + v_h*kappa*z_bar - p_bar = 0`, i.e. `v_h*eta_i * 2(z_bar_i - z_i^-)/k + G_y[1+i] + v_h*kappa_i*z_bar_i - p_bar_i = 0`.
   Manuscript form (line 1174): `D_z dz/k + grad_bar_z V + xi = p_bar` with `xi in N_{[-1,1]^2}(z^+)`. In main tests `z^+` is required to satisfy `|z_i^+| < 1` strictly with zero clipping (no projection applied); any main case reaching `|z^+| >= 1` is a pre-registered failure, not silently projected.

### 5.5 Discrete energy, momentum and spin identities (INFERENCE proved by pairing, SOURCE proposition 1171-1188)

Pair momentum eq with `k*v_bar_i` (note `k*v_bar_i = dx_i` and `v_bar_i . m(v_i^+-v_i^-) = m(|v_i^+|^2 - |v_i^-|^2)/2`), pair spin eq with `k*omega_bar_i` (`omega_bar . I(omega^+-omega^-) = I(|omega^+|^2 - |omega^-|^2)/2` because `omega_bar = (omega^-+omega^+)/2`), pair response eq with `dz` and sum. Use mechanical power pairing for stage contact:
`k * sum_i (f_d_i . v_bar_i + tau_i . omega_bar_i) = -k * f_d . w_stage = -D_c_step`.
Also total angular momentum about fixed origin 0:
`Delta L_orb = sum_i (x_i^+ x m v_i^+ - x_i^- x m v_i^-) = k sum_i x_bar_i x (m dv_i) = k sum_i x_bar_i x (F_c_i + f_d_i)` (using exact identity `a^+ x b^+ - a^- x b^- = a_bar x (b^+-b^-) + (a^+-a^-) x b_bar` and `v_bar x m v_bar = 0`), plus `Delta L_spin = k sum_i tau_i`. Pair internal forces cancel (`F_c_1 = -F_c_0`, `f_d_1 = -f_d`) and moments about common point satisfy `x_bar_0 x f_d + ab_0 x f_d + x_bar_1 x (-f_d) + ab_1 x (-f_d) = (x_bar_0 - x_bar_1 + ab_0 - ab_1) x f_d = 0` because `ab_0 - ab_1 = x_bar_1 - x_bar_0`; similarly `(x_bar_0 - x_bar_1) x F_c_0 = 0` because `F_c_0` is parallel to `x_bar_1 - x_bar_0`. Therefore both total linear momentum and total angular momentum (orbital plus spin, about any fixed origin, hence also about COM) are conserved by the discrete equations up to linear-solver/Newton residual.

Per-substep discrete energy ledger (stationary boundary, zero external work, `xi = 0`):
`Delta E_tot = KE_tr^+ + KE_sp^+ + W^+ + U_pair^+ - (KE_tr^- + KE_sp^- + W^- + U_pair^-)`
must equal `W_drive_step - D_resp_step - D_contact_n_step - D_contact_t_step` where:
- `W_drive_step = sum_i p_bar_i * dz_i` (signed drive work; positive when command injects net energy into internal coordinate over the substep, negative when absorbing)
- `D_resp_step = sum_i v_h*eta_i*(dz_i)^2 / k = k * sum_i v_h*eta_i*(dz_i/k)^2` (nonnegative internal response damping dissipation)
- `D_contact_n_step` = normal contact dissipation (nonnegative, zero when `q_bar >= 1` or `wn_s >= 0`)
- `D_contact_t_step` = tangential contact dissipation (nonnegative, zero when `N_s = 0` or `wt_s = 0`)
- projection work term `P_proj = -xi^T dz` recorded separately (identically zero in main tests because no projection is applied).
Discrete residual `R_disc_sub = Delta E_tot - (W_drive_step - D_resp_step - D_contact_n_step - D_contact_t_step)`. Summed over all substeps in a run, telescoping gives `E_tot(T) - E_tot(0) - integral_discrete(W_drive - D_resp - D_contact)`.

Auxiliary (NOT a substitute for discrete identity, task section 5): continuous-node quadrature (composite trapezoid/Simpson on stored nodes of continuous `p(t)*dz/dt`, continuous `v_h eta (dz/dt)^2` and continuous instantaneous `loss` evaluated at nodes via `material.internal`) is recorded to show the difference between exact discrete work/dissipation and continuous integrals. For node continuous `loss` evaluation at `q>=1` vs `q<1`, `material.internal` `loss` is instantaneous at that node.

## 6. Nonlinear solve, event localization, cutoff handling and acceptance numbers

- Nonlinear method (CHOICE): Newton-Raphson on the 14 unknowns `Y` with forward finite-difference Jacobian (column perturbation `h_j = newton_fd_rel * max(|Y_j|, newton_fd_floor)` = `1e-7 * max(|Y_j|, 0.001)`) and Armijo backtracking line search on Euclidean residual norm (accept if `||r_new|| < (1 - 1e-4*alpha)*||r||` or `max|r_new| <= tol`, `alpha` halved up to `newton_max_linesearch = 12` times); initial guess zero-order stage predictor `Y^(0) = (v_0^-, v_1^-, omega_0^-, omega_1^-, z_0^-, z_1^-)`. Scaled residual components are `raw_mom / (m*v_scale)` (impulse units; `v_scale = max(0.05, |v_0^-|, |v_1^-|)` fixed at step start), `raw_spin / (I*w_scale)` (`w_scale = max(1.0, |w_0^-|, |w_1^-|)` fixed at step start), and `raw_response / (2*v_h*eta_i/k)`. Convergence criterion `max_j |r_j| <= newton_tol = 1e-12` within `newton_max_iter = 25` iterations.
- Manuscript solver requirements (SOURCE lines 1190-1191): controller period `.01`, base maximum step `k_0 = .01/32 = 0.0003125`; screens `k*omega_loc <= .20`, `k*lambda_loc <= .20`, predicted relative motion of near pair `< .1*h` (with block row-sum upper bounds on conservative mechanical tangent and response relaxation rate, checked again on accepted step); split at command changes, impacts and detected contact changes; scaled residual below `1e-8`, refining on failure, after 16 extra bisections numerical fault.
- T006 fixed-grid halving study (CHOICE justified by manuscript screens): nominal steps `k_nom` chosen so nominal steps satisfy manuscript local screens on tested regimes (`k*omega_loc <= 0.2`, `k*lambda_loc <= 0.2`, predicted relative motion `k*|v_bar_1 - v_bar_0| < 0.1*h = 0.0025` m). Substeps further bisect ONLY on detected contact/cutoff crossings on dyadic subdivisions of the fixed nominal control clock (never arbitrary non-nested time grids, so coarse nominal nodes always coincide with fine-grid nominal nodes without interpolation). Deviation from manuscript line 1191 full production fault-handling explicitly disclosed: T006 does NOT perform silent halving or 16 extra bisections upon Newton non-convergence. Any Newton non-convergence at an attempted substep immediately aborts that run as `FAILED` (`failure_reason = newton_failure`), preserving partial CSVs, per task section 6 which lists Newton non-convergence as failure evidence and forbids hiding failures.
- Event/crossing checks (CHOICE): for 2 particles pair interaction is ALWAYS evaluated directly from scalar potential/piecewise definition without an age-frozen neighbor list (pair included for all `d`, analytically zero contribution for `q >= 1+delta` exactly per piecewise formula). Within each nominal interval `[t_n, t_n + k_nom]`, an attempted substep is split into two equal halves from the last accepted state if any of these occur:
  - contact state boolean `(q < 1)` at `q_start` (`q(x^-,z^-)`), `q_stage` (`q(x_bar,z_bar)`) and `q_end` (`q(x^+,z^+)`) are not all equal;
  - cutoff state boolean `(q >= 1 + delta)` at those same three points is not all equal;
  - command `u(t)` kink time inside `(t_start, t_end)` (e.g. ramp end time; split exactly at kink tick).
  Splits stop when all switch booleans agree on a converged substep (and kinks are split at exact kink time), or at maximum depth `event_max_depth = 10` (minimum substep `k_min = k_nom / 2^max_depth`). At `depth == event_max_depth` a converged substep whose `(q<1)` or `(q>=1+delta)` flags still disagree is ACCEPTED as the true discrete minimal event bracket and logged with `is_min_bracket = 1` and `termination_reason = bracketed_to_min_substep_accepted` (never interpolated, never rejected into an infinite bisection loop, since a bracket straddling `q=1` always has different endpoint contact flags). If Newton fails at ANY depth (including inside a split) the run immediately aborts `FAILED` with partial CSVs preserved; no unconverged or core-faulted substep is ever accepted. Because every accepted piece is a true discrete step from the previous accepted state (no interpolated states), telescoping discrete energy identity remains exact even across `q=1` hard switches. Event logs record `q_pre, q_stage, q_post`, `t_left, t_right`, `t_est = (t_left+t_right)/2`, `bracket_width`, nominal-interval substep and split counts, `direction` (`down`, `up`, or `stage_excursion_endpoints_same_side`), and termination reason. Core separation guard rejects an attempted substep if `min(d_minus, d_plus, d_mid) < 1.4*h = 0.035` (`core_separation_fault`, also `z_saturation_or_out_of_bounds` if `max(|z_end|, |z_bar|) >= 1.0`, `nonfinite_state` on non-finite numbers).

## 7. Paper acceptance lines vs task-level preregistered gates (exact citations)

- SOURCE line 1193 exact wording: "Predefine relative tolerances of `10^{-6}` on free momentum drift against the reference momentum scales, `10^{-3}` on integrated energy residual relative to `1+` total absolute work, and `10^{-3}` on unaccounted projection loss as a fraction of `1+` supplied energy. At rest, no command and no external driving permit no increase of total energy beyond the numerical tolerance."
- Paper `1e-3` applies to "integrated energy residual relative to `1+` total absolute work" (and `1e-6` free momentum drift relative to reference momentum scales; `1e-3` unaccounted projection loss fraction; all under full manuscript acceptance tests at line 1193 including walls, saturation, fixtures). T006 does not run full paper acceptance; we quote these lines and evaluate:
  1. Nonlinear equation accuracy: max scaled Newton residual `< tol_newton` (task prereg gate, set stricter than manuscript `1e-8`).
  2. Discrete energy identity: normalized total residual `|R_disc_total| / (1 + total_abs_work)` and max substep residual against task prereg gates, AND also report pass/fail against manuscript `1e-3` normalization explicitly cited above. `total_abs_work` definition is frozen in preregistration.
  3. Trajectory self-convergence across 3 halved steps (`dt`, `dt/2`, `dt/4`) on common coarse-grid times for position RMS and `z` RMS (mandatory gates per `t006_params.json` rule; velocity RMS difference and estimated convergence orders are supporting diagnostics with floor `1e-12`, not standalone pass/fail proof, while free exact analytic error gates are separately enforced). Energy residual small alone is NEVER used to declare trajectory accuracy.
  4. Free momentum drift relative to reference momentum scales `< 1e-6` (paper line 1193 scale definition frozen in prereg) and angular momentum drift gate; no-energy-increase at rest without command gate.

## 8. Author code capabilities and non-use of existing stepper

- `atomlab` contains NO coupled implicit midpoint or production discrete-gradient solver (directory listing and grep: `material.py` header explicitly "Local force and response kernel only. No ... time integration"; `probes.py` `pulse` is an explicit Euler diagnostic stepper with `z` clipped each step and fixed `c`, used only for paired sensitivity probes; `protocol.json` lists `independent_midpoint`, `independent_discrete_gradient` and `substrate_force_and_state_integrators` under `required_adapters` not yet delivered).
- Therefore all T006 integration code is newly written inside `runs/T006/a00N/src`, clearly labeled "two-particle time integration diagnostic program (not a production solver)" and never written into author directories.
- Cross-checks against author code permitted by read-only import: `atomlab.substrates.potential` and `atomlab.substrates.conservative` for continuous pair potential/force/grad_z; `atomlab.material.internal` at stage/node states for contact force/moment/loss and total energy cross-check. Expected values for Layer 1 discrete-gradient identities come from independent scalar endpoint potential differences and independent algebra, never from calling author contact code for expected values.
