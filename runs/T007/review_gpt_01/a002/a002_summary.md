# T007 a002 Summary: Independent drive_far Negative Drive Work (PASS)

## Execution and integrity

- Frozen pre-registration `pre_registration.md` and params/code hashes logged in ledger E000201 before running any a002 code.
- `src/drive_far_analytic.py` exited 0 (`all_diagnostic_checks_pass = True`, all 8 pre-registered check groups True; full numbers in `data/part4_drive_far_analytic.json`).
- `unittest` exited 0 (2/2 tests OK: AST independence + T006 input hashes + a001 26-file manifest verification + Part 4 pre-registered tolerances).
- Non-retroactivity: T006 frozen gate `w_drive_neg_sum < -1e-8` J remains FAILED on all three grids (`frozen_gate_kept_failed=True` for all three). No T006 parameter or result was altered.

## 1. Geometric non-interaction proof (MATHEMATICAL DERIVATION, not fitted to solver output)

1. Pair forces and pair z-gradient vanish identically for `q >= 1+delta = 1.2` (for `q>=1` normal damping indicator `q<1` is 0 and `N_ij` proportional to `-A'(q)` is 0, killing all contact damping including tangential friction; for `q>=1.2` cohesive `B(q)=B'(q)=0`, killing conservative force and pair z-gradient).
2. Each uncoupled scalar ODE `eta_i z_i' + kappa_i z_i = chi_i gamma_i A sin(omega t)` keeps `|z_i(t)|` inside invariant interval `[-Z_i*, Z_i*]` with `Z_i* = max(|z_i(0)|, chi_i gamma_i A / kappa_i)`. Values: `Z_0* = 0.08` (`|z0(0)|=0.05`), `Z_1* = 0.06` (`|z1(0)|=0.03`).
3. Therefore `s(t) = r_0(t) + r_1(t) <= s_max = h(exp(0.12*0.08) + exp(0.12*0.06)) = 0.05042180525 m`, and maximum possible cutoff separation `d_cut_max = 1.2 * s_max = 0.06050616630 m`.
4. While `q >= 1.2`, mechanical forces are zero, so particles move on exact straight lines. Relative position `a + t w_rel` has `a . w_rel = +0.003754545953 m^2/s > 0`, so `d_lin(t) >= d_0 = 0.07509091906 m` for all `t >= 0`. Margin `d_0 - d_cut_max = +0.01458475276 m` (`d_0 / d_cut_max = 1.24105`), and analytic `q` lower bound is `d_0 / s_max = 1.48925487 > 1.2`. By the no-first-crossing bootstrap argument, the pair NEVER enters `q < 1.2` for ANY `t >= 0` (in particular all `t in [0, 0.8]`).
5. Observed T006 confirmation (consistent with, not part of, proof): in all three T006 `drive_far` runs, node `q_min = 1.4999999999999998`, `d_min = 0.07509091906 m` (minimum at initial node `t=0`), `U_pair = 0.0` exactly on every node, `D_contact_total = 0.0` exactly on every substep.

## 2. Closed-form solution and cross-checks

With `alpha_i = kappa_i/eta_i` (`alpha_0 = 1.0`, `alpha_1 = 0.8` s^-1), `omega = 2*pi/0.8 = 7.853981634` rad/s:
- `z_i(t) = C_i sin(wt) + D_i cos(wt) + E_i exp(-alpha_i t)` with `C, D, E` in JSON (formula in pre-registration Section 2.3).
- Independent `solve_ivp` DOP853 cross-check: max `|z_ivp - z_exact|` = `5.96e-15` and `3.29e-15` (tolerance `1e-12`). ODE residual max `7e-17`.
- Exact antiderivative of power verified against `scipy.integrate.quad` to max error `1.39e-22` J.

## 3. Signed drive power, sign-change times and three negative-work definitions

Generalized drive `p_i(t) = v_h chi_i gamma_i u(t)` with `u(t) = 0.2 sin(omega t)`; instantaneous drive power `P_i(t) = p_i(t) z_i'(t)`; total `P_tot = P_0 + P_1`.

Interior sign changes of `P_tot(t)` on `(0, 0.8)` (found by `brentq` to `xtol=1e-14`):
- `t = 0.0347785308146` s (`P_tot` goes negative -> positive)
- `t = 0.3496550679955` s (`P_tot` goes positive -> negative)
- `t = 0.4` s (`P_tot` goes negative -> positive as command `u(t)` crosses zero at half period)

Negative-power intervals of SUMMED power and exact work:
- `[0, 0.034778530815]`: `-5.19095054e-10` J
- `[0.349655067996, 0.4]`: `-1.483041854e-9` J

Continuous positive and negative work under three definitions:
- **M1 (sum power first, then integrate negative part — continuous counterpart of T006 convention)**: `W_pos = 4.4660418122e-7` J, `W_neg = -2.0021369079e-9` J, signed total `4.4460204431e-7` J.
- **M2 (integrate each particle's negative power separately, then sum)**: `W_pos = 4.5437304785e-7` J, `W_neg = -9.7710035366e-9` J (particle 0 `-9.4627207617e-9` J, particle 1 `-3.0828277489e-10` J).
  - Ratio `|M2_neg / M1_neg| = 4.8802874` — the "about five times" factor!
  - Physical reason: particles 0 and 1 have different relaxation rates and initial z, so their power phases differ. During intervals where particle 1 absorbs net positive power while particle 0 releases power, their powers partially cancel in `P_0 + P_1` BEFORE taking the negative part under M1, whereas M2 credits both negative terms without cross-offset. T006's substep ledger sums `p_0 dz_0 + p_1 dz_1` per discrete substep (analog of M1), not per-particle negative sums.
- **M3 (T006 discrete convention: sum `p_bar*dz` over all particles per substep, then accumulate substeps with negative total)** — observed and independent reference:
  - T006 raw CSV recomputed `W_neg`: `-2.0038319012e-9` (`k=0.004`), `-2.0031836875e-9` (`k=0.002`), `-2.0023793929e-9` (`k=0.001`). Recomputed values match T006 `*_metrics.json` to `< 1e-20` J (exact float sums). `W_pos` at `k=0.004` = `4.46605034e-7` J.
  - Independent exact-z discrete reference (analytic `z` differences, midpoint `u`): `W_neg` = `-2.0039709785e-9`, `-2.0032142165e-9`, `-2.0023870614e-9` (in JSON).
  - Relative difference of T006 `W_neg` vs exact-z discrete: `6.94e-5`, `1.52e-5`, `3.83e-6` (0.0069%, 0.0015%, 0.00038%). Relative difference vs continuous exact M1: `8.47e-4` (0.085%), `5.23e-4` (0.052%), `1.21e-4` (0.012%), steadily shrinking with `dt`. T006 node `z` vs analytic `z` max error halves squared cleanly (`7.11e-7 -> 1.78e-7 -> 4.44e-8`, 2nd-order convergence).

## 4. Answers to the four diagnostic questions (Part 4)

1. Was the original `-1e-8` threshold mis-set? YES. Exact continuous M1 negative drive work is `-2.00214e-9` J; `-1e-8` is `4.995x` its magnitude. Even under the alternative M2 convention the exact value is `-9.771e-9` J, which is STILL shy of `< -1e-8` by `2.3%`. So `-1e-8` was a hand-set round-number expectation roughly 5x too large for the T006 (M1-like) convention, not a derived physical bound.
2. Are the three negative-work definitions different? YES, M1 and M2 differ by a factor `4.88` due to cross-particle power cancellation (`M2 = -9.771e-9` vs `M1 = -2.002e-9`). T006 uses M3 (substep-summed negative part), whose continuous limit is M1, NOT M2. Discrete M3 differs from continuous M1 by only `0.01%-0.085%`, nowhere near a factor of 5.
3. Is there a numerical bug in T006's `W_drive` calculation? NO. T006's substeps have exact pairwise energy work identity, zero contact interaction (`U_pair=0`, `D_contact=0`), node `z` matching analytic solution to `7e-7 -> 4.4e-8` at second order, and T006 `W_neg` matching both exact-z discrete `M3_exact` and continuous `int min(P_tot,0)` within tiny discretization error. Independent antiderivative and `quad` integrals plus exact continuous energy identity (`gap = -5.29e-23` J) confirm this.
4. Is evidence insufficient? NO for this scope — geometric proof and exact closed-form integrals settle the continuous trajectory and convention question. (T006's frozen `-1e-8` verdict nonetheless remains FAILED per rules.)

## 5. Prior-attempt hygiene note

In a002 setup, before any a002 run or code freeze, two pre-freeze file-generation snippets failed on string escaping / non-ASCII middle dot in pre-registration text; these produced no scientific outputs and were fixed before `code_hashes.json` was created and frozen. Logged transparently for audit completeness.
