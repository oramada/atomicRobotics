# T005 pre-registration: instantaneous contact force, moment and loss check

Frozen BEFORE any numeric contact test of `atomlab.material.internal`. No `material.internal` call with nonzero velocity or spin (and no baseline batch call) has been made by WorkBuddy in T005 up to this file's creation. Reference self-checks above were arithmetic checks of our own formulas only and called no author code.

## 1. Scope and non-goals

- Question: for legal states and parameters of law D (`dilation`), does author `atomlab.material.internal()` produce contact forces, contact spin moments, and contact dissipation `loss` on two material points consistent with the long-manuscript formulas?
- Only two material points, fixed positions `x`, fixed spin `omega` per call, fixed internal state `z` per call, no external scene contacts, no boundary motion, no robot task, no morphology search, no production midpoint or discrete-gradient solver, no time integration.
- `material.internal` returns instantaneous arrays and a local-state derivative rate `dz`. Its `rate` and `power` fields may be nonzero even at `u=0` (gradient of potential); we require only that `rate` is finite and never treat nonzero `rate` as a failure. Our mechanical power check (`sum(dF.v + dT.omega) = -loss`) is an instantaneous contact-power identity, NOT a full drive-energy audit.
- Mandatory corrections carried:
  - `material.py` line 41 contains `/s` (`-p["mu"]*k*a/s/np.sqrt(...)*wt`); the earlier T004 missing-`/s` allegation is withdrawn (E000110, E000113). We do not assume any contact defect exists.
  - T004 `Spush` residual did not isolate the manuscript discrete projection term `-xi^T delta z`, and nothing here measures projection dissipation.

## 2. Frozen inputs and SHA256

- Manuscript `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/protocol/Atomic_Robot_Mechanism_Discovery.tex`: sha256 `7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14` (contact formulas lines 543-570; conservative state lines 526-539; parameter ranges lines 489-490; discrete solver line 1173 and projection lines 1188-1193 are out of scope for kernel validation).
- Protocol `.../protocol.json`: sha256 `8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf`. Physics `p` passed to `internal` is `protocol.json["physics"]`.
- Kernel `.../atomlab/material.py`: sha256 `7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c` (byte-identical to `atomicRobotics/atomlab/material.py`; import only from `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit`).
- Source correspondence: `source_correspondence.md` sha256 `70971d8a7585e01327fa12146e5ee50e7495043c8d269558c0e1804ee431948a`.
- Parameter lock: `params/t005_params.json` sha256 `161cc14050b4a40a5fb0ecc289ad4aab1e16262f5e37508d824d38115015bc76`.
- Frozen test matrix: `params/cases.json` sha256 `fbe421fbaaab1c977b9a673474e651e8cd698c5244b6d37f080a019ffa8eda61` (34 two-particle states + 9 symmetry specs), generated deterministically by `src/build_cases.py` sha256 `5dd94fa65fda201585b2bfbde39998a19231fb2e601004a754b970218dbf874f`.
- Independent reference: `src/ref_contact.py` sha256 `1a353a2539d376d2d62c4a773cfcd1dd24bf1313b7a2128ca44be10aca36aba2`. Uses Python stdlib `math` and 3-tuples only; imports neither `numpy` nor `atomlab`, nor calls any author function for expected values. Constructed via explicit manuscript contact point `c = x0 + (r0/s)*(x1-x0)`, lever arms `arm = c - x_center`, surface velocities `v + omega x arm`, `N_ij = K h^3 [-A'(q)]/s`, `c_n = 0.5 h^2 sqrt(rho K)`.
- Reference self-check script `src/ref_selfcheck.py` sha256 `4c56e35ab3b8acc1a532f2ef5529efe7b88dfa3d828c95fec69d638b88a94750` and result `data/ref_selfcheck.json` sha256 `0893bb8139be8033419b9bafe18e5f4d91e764f87317cc484a52c58f14a54c71` (`pass: true`, legality errors 0, max reference power residual `1.4100939698068353e-14`, minimum non-fault `d/h = 1.56` vs limit `1.4`, fault case `d/h = 1.2`).
- Locked interpreter: `runs/T002/a003/.venv/Scripts/python.exe` reused read-only with `-B`. Python 3.13.14, NumPy 2.3.5, SciPy 1.17.0. No package installs. Never run scripts located in old attempt directories; all scripts and outputs live in `runs/T005/a001`.

## 3. Reference formulas (implemented in `src/ref_contact.py`)

For a state `(x0, x1, v0, v1, om0, om1, z0, z1, b0, b1)` with material coefficients `c` columns `[b, chi, eta, kappa]`:

1. `r0 = h*exp(lambda*z0)`, `r1 = h*exp(lambda*z1)`, `s = r0+r1`, `dx = x1-x0`, `d = |dx|`, `q = d/s`, `n = dx/d`.
2. `c = x0 + (r0/s)*dx`; lever arms `arm0 = c - x0`, `arm1 = c - x1`.
3. Surface slip `w = (v1 + om1 x arm1) - (v0 + om0 x arm0)`; `wn = n.w`, `wt = w - wn*n`.
4. Normal load `N_ij = K h^3 [-A'(q)]/s` with `[-A'(q)] = max(1/q - 1, 0)/q^2` (zero for `q >= 1`).
5. Dissipative force on particle 0 (`i`):
   - if `q < 1`: `f_d = c_n*max(-wn, 0)*(-n) + mu*N_ij*wt/sqrt(|wt|^2 + eps^2)`;
   - if `q >= 1`: `f_d = (0,0,0)`.
   Dissipative force on particle 1 is `-f_d`.
6. Reference spin moments from dissipation: `T0_ref = arm0 x f_d`, `T1_ref = arm1 x (-f_d)`. Independent reference dissipative pair forces `dF0_ref = f_d`, `dF1_ref = -f_d`.
7. Conservative radial derivative `dU/dd = (K h^3 A'(q) - Gamma h^2 b0 b1 B'(q))/s` from `A` and `B` of manuscript lines 528-532; conservative force on 0 `f_c = (dU/dd)*n`, on 1 `-f_c`. Full reference `F = f_c + f_d` on 0 and `-F` on 1.
8. Reference positive contact dissipation rate (loss): for `q < 1`, `loss_ref = c_n*max(-wn,0)^2 + mu*N_ij*|wt|^2/sqrt(|wt|^2+eps^2)`; for `q >= 1`, `loss_ref = 0`.
9. Reference energy `E_ref = W + U_pair` with `W = sum v_h*kappa_i*z_i^2/2` and `U_pair = K h^3 A(q) - Gamma h^2 b0 b1 B(q)` (`v_h = 4 pi h^3/3`). Velocity/spin do not enter `E_ref`.

Author baseline convention (task section 6): for each non-fault state `st`, compute:

- `out_m = material.internal(x, v, spin, z, c, u, gamma, p)`
- `out_b = material.internal(x, zeros(2,3), zeros(2,3), z, c, u, gamma, p)`

Baseline-subtracted dissipative arrays from author:

- `dF_a = out_m["force"] - out_b["force"]` (shape (2,3))
- `dT_a = out_m["moment"] - out_b["moment"]` (shape (2,3))

## 4. Tolerances and numeric justification (fixed before seeing results)

Machine precision of float64 is `eps_m = 2.22e-16`. At `q=0.8, z=0`, `k = K h^3 = 0.3125`, `comp = 0.25`, conservative force magnitude is about `k*comp/(q^2*s) = 2.44`. Spin lever arms are about `0.025` (`<= r`), so torque magnitudes are about `0.06` or smaller times force. Comparing author vectorized sums with scalar reference and subtracting baselines accumulates at most tens of ulps: expected roundoff around `1e-14` to `1e-15` on forces, `1e-16` on moments, and around `1e-14` on power sums of O(1) terms. Reference-only power residual measured `1.41e-14` on these 34 states.

Fixed tolerances (never loosened after results):

- Force arrays (`F`, `dF`): pass iff `max(abs(A - R)) <= 1e-11 + 1e-11 * max(abs(R))` (`force_abs = force_rel = 1e-11`).
- Torque arrays (`T`, `dT`): pass iff `max(abs(A - R)) <= 1e-12 + 1e-11 * max(abs(R))` (`torque_abs = 1e-12, torque_rel = 1e-11`).
- Scalar `loss` vs `loss_ref`: pass iff `abs(L_a - L_r) <= 1e-12 + 1e-11*abs(L_r)`.
- Energy `out_m["energy"]` vs `E_ref`: pass iff `abs(E_a - E_r) <= 1e-12 + 1e-11*abs(E_r)`.
- `loss` nonnegative gate: `L_a >= -1e-12` (roundoff allowance only; active loss cases separately require positive thresholds below).

## 5. Per-case gates

`B_core_fault` is handled separately by gate `G_guard` below. For every other case (all 33 non-fault cases), ALL general gates G1-G12 must pass AND all applicable tag gates must pass:

General gates:

- `G1_finite`: every entry of author `force`, `moment`, `rate`, `grad`, `energy`, and scalar `loss` is finite.
- `G2_baseline_zero_loss`: `abs(out_b["loss"]) <= 1e-12`.
- `G3_full_force_ref`: `out_m["force"]` matches `F_ref` with force tolerance.
- `G4_full_moment_ref`: `out_m["moment"]` matches `T_ref` with torque tolerance.
- `G5_dissip_force_ref`: `dF_a` matches `dF_ref` with force tolerance.
- `G6_dissip_moment_ref`: `dT_a` matches `dT_ref` with torque tolerance.
- `G7_loss_ref`: `out_m["loss"]` matches `loss_ref` with loss tolerance.
- `G8_loss_nonneg`: `out_m["loss"] >= -1e-12`.
- `G9_force_sum_zero`: `max(abs(dF_a[0] + dF_a[1])) <= 1e-11 + 1e-11 * (maxabs(dF_a[0]) + maxabs(dF_a[1]))`.
- `G10_total_moment_about_origin`: for each fixed origin `O` in `[[0,0,0], [0.031,-0.017,0.023]]`, compute `M_res = sum_{i=0,1} ((x_i - O) x dF_a[i] + dT_a[i])` and `M_scale = sum_{i} (|x_i - O|_2 * |dF_a[i]|_2 + |dT_a[i]|_2)`. Require `max_j |M_res[j]| <= 1e-13 + 1e-11 * M_scale`.
- `G11_mechanical_power`: `P_mech = sum_{i=0,1} (dF_a[i].v_i + dT_a[i].omega_i)` and `P_scale = out_m["loss"] + sum_i (abs(dF_a[i].v_i) + abs(dT_a[i].omega_i))`. Require `abs(P_mech + out_m["loss"]) <= 1e-12 + 1e-11 * P_scale`.
- `G12_energy_independent_of_motion`: `out_m["energy"]` matches `E_ref` with energy tolerance.

Tag gates (using `n_u` = unit vector `(x1-x0)/|x1-x0|` computed in pure Python):

- `loss_zero`: `abs(out_m["loss"]) <= 1e-12`.
- `dissip_zero`: `max(abs(dF_a)) <= 1e-11` and `max(abs(dT_a)) <= 1e-12`.
- `torque_zero`: `max(abs(out_m["moment"])) <= 1e-12` and `max(abs(dT_a)) <= 1e-12`.
- `separation_zero_dissip` (implies `loss_zero`, `dissip_zero`, `torque_zero` thresholds, plus nonzero conservative force still present): `abs(loss) <= 1e-12`, `max(abs(dF_a)) <= 1e-11`, `max(abs(dT_a)) <= 1e-12`, and `max(abs(out_m["force"])) > 1e-3`.
- `approach_active` (for normal-approach cases; reference `wn < 0` also required): `out_m["loss"] > 1e-9` and `dot(dF_a[0], -n_u) > 0` (dissipative force on particle 0 points away from particle 1 along `-n`).
- `normal_only` (in addition to `approach_active`): transverse component of `dF_a[0]` vanishes: `|dF_a[0] - dot(dF_a[0], n_u)*n_u|_2 <= 1e-11`, and `max(abs(dT_a)) <= 1e-12`.
- `tangential_only`: `abs(r["wn"]) <= 1e-12`; normal component of dissipative force on 0 is zero: `abs(dot(dF_a[0], n_u)) <= 1e-11 + 1e-11*norm(dF_a[0])`; cosine alignment with reference `wt` is positive: `dot(dF_a[0], wt)/(|dF_a[0]|*|wt|) >= 0.999999999999` (checked with `|wt| > 0` and `|dF_a[0]| > 0`).
- `friction_positive_loss`: `out_m["loss"] > 1e-9` and `|dF_a[0]|_2 > 1e-4`.
- `spin_only`: input `max(abs(v)) == 0` (construction check), and `friction_positive_loss` as above.
- `no_slip_despite_motion`: state inputs are moving (`max(abs(v)) > 0` or `max(abs(spin)) > 0`), yet `abs(loss) <= 1e-12`, `max(abs(dF_a)) <= 1e-11`, and `max(abs(dT_a)) <= 1e-12`.
- `regularization_sweep` group (cases `Z_reg_0`..`Z_reg_5` with `lam = 0, 1e-5, 1e-3, 0.01, 0.1, 1.0`):
  - all individual general gates pass;
  - at `lam = 0` (`Z_reg_0`): `abs(loss) <= 1e-12`, `max(abs(dF_a)) <= 1e-11`, `max(abs(dT_a)) <= 1e-12`;
  - non-decreasing regularized friction magnitude and loss across ordered `lam`: for consecutive `k`, `norm(dF_a[0])_{k+1} + 1e-11 >= norm(dF_a[0])_k` and `loss_{k+1} + 1e-12 >= loss_k`;
  - small-slip linear regime at `lam = 1e-5` (`Z_reg_1`): ratio `rho_lin = |dF_a[0]|_2 / (mu*Nij_ref*1e-5/eps)` must lie in `[0.999, 1.001]` (exact regularized value is `(1+(lam/eps)^2)^(-1/2) = 0.9999980000...`).
- `boundary_below_active` (`B_below_one`, `q = 1-1e-6`): `out_m["loss"] > 1e-9` and `|dF_a[0]|_2 > 1e-4`.
- `at_q1_zero_dissip` (`B_exact_one`, exact float `q = 1.0`): `abs(loss) <= 1e-12`, `max(abs(dF_a)) <= 1e-11`, `max(abs(dT_a)) <= 1e-12`, and `max(abs(out_m["force"])) <= 1e-12` (conservative force also zero at exact rest separation; energy remains nonzero binding energy and is checked by G12).
- `above_q1_cohesive_no_dissip` (`B_above_one_cohesive`, `B_mid_cohesive`): `abs(loss) <= 1e-12`, `max(abs(dF_a)) <= 1e-11`, `max(abs(dT_a)) <= 1e-12`, AND cohesive attraction present on particle 0 toward particle 1: `dot(out_m["force"][0], n_u) > 1e-9` (matches `F_ref` via G3).
- `boundary_cutoff_no_dissip` (`B_q120_cutoff`, `q = 1.2`): `abs(loss) <= 1e-12`, `max(abs(dF_a)) <= 1e-11`, `max(abs(dT_a)) <= 1e-12`, and `max(abs(out_m["force"])) <= 1e-11`.
- `far_noncontact` (`q = 1.25` and `q = 1.3`): `abs(loss) <= 1e-12`, `max(abs(dF_a)) <= 1e-11`, `max(abs(dT_a)) <= 1e-12`, and `max(abs(out_m["force"])) <= 1e-11`.
- `G_guard` (`B_core_fault`, `expect_core_fault = true`, `d/h = 1.2 < 1.4`): calling `material.internal` must raise `ValueError` with `"core separation"` in `str(exception)`. Passing means the guard triggered as specified; no baseline call is needed for this case.
- `u_pair_compare` (`C_mix_1` at `u=0` vs `C_mix_1_u065` at `u=0.65`, identical everything else): author `force` arrays match with force tolerance, `moment` arrays with torque tolerance, and `abs(loss_1 - loss_2) <= 1e-12 + 1e-11*abs(loss_1)`. `rate` is expected to differ and is not compared.

## 6. Symmetry gates (9 frozen specs over 3 base states)

Base states: `C_mix_2_unequal_z_b_u`, `Spin_both_3d`, `T_pure_oblique`. Each symmetry run is compared to the original author output AND independently checked by G1, G3-G8 and G12 against `ref_contact.evaluate_state` on the transformed state. Every symmetry spec must pass both its transform gate and those reference gates.

1. `label_swap`: transform `(x, v, spin, z, c)` by reversing the two rows of each. Require:
   - `out_s["force"]` matches `out_orig["force"][::-1]` with force tolerance;
   - `out_s["moment"]` matches `out_orig["moment"][::-1]` with torque tolerance;
   - `abs(out_s["loss"] - out_orig["loss"]) <= 1e-12 + 1e-11*abs(out_orig["loss"])`.
2. `rigid_rotation`: quaternion `(2,3,5,7)` normalized matrix `R` (precomputed in `params/cases.json` `meta.rotation_matrix`, det = +1) and origin `Or = (0.02, -0.01, 0.03)` from `meta.rotation_origin`:
   - `x'_i = Or + R (x_i - Or)`, `v'_i = R v_i`, `omega'_i = R omega_i`, `z, c, u, gamma` unchanged.
   - Require `out_s["force"]` matches `R @ out_orig["force"]` (row-wise matrix multiply) with force tolerance; `out_s["moment"]` matches `R @ out_orig["moment"]` with torque tolerance; `abs(out_s["loss"] - out_orig["loss"]) <= 1e-12 + 1e-11*abs(out_orig["loss"])`.
3. `velocity_boost`: add `V_add = (0.37, -0.23, 0.41)` to both `v` rows, all else unchanged. Require `out_s["force"]` matches `out_orig["force"]` with force tolerance, `out_s["moment"]` matches `out_orig["moment"]` with torque tolerance, and `abs(out_s["loss"] - out_orig["loss"]) <= 1e-12 + 1e-11*abs(out_orig["loss"])`.

## 7. Exact test case inventory (34 cases, 9 symmetry specs)

Frozen case IDs and categories in `params/cases.json`:

- `static_contact` (2): `S_rest_q090` (q=0.9), `S_rest_q097` (q=0.97). v=0, spin=0.
- `normal_approach` (3): `N_app_sym_q090` (q=0.9, vn approach 0.8), `N_app_asym_q085` (q=0.85, approach 0.6), `N_app_offcenter_z` (q=0.88, z=[0.25,-0.1], b=[0.7,0.4]).
- `normal_separation` (2): `N_sep_q090` (q=0.9, wn=+0.8), `N_sep_q085` (q=0.85, wn=+0.8).
- `pure_tangential` (3): `T_pure_t1` (q=0.92, wt=0.5*t1), `T_pure_oblique` (q=0.88, oblique tangential), `T_pure_qhigh` (q=0.99, oblique tangential). All wn=0 by construction.
- `spin_slip` (3): `Spin_pure_i` (q=0.9, spin0=(0,0,2)), `Spin_both_3d` (q=0.93, 3D spins), `Spin_unequal_r` (q=0.87, z=[0.3,-0.2], unequal radii). All v=0.
- `combined_motion` (4): `C_mix_1` (q=0.88), `C_mix_2_unequal_z_b_u` (q=0.94, z=[0.4,0.15], b=[0.5,0.9], u=0.4), `C_mix_3_lowcomp` (q=0.78, d/h=1.56), `C_mix_1_u065` (same as C_mix_1 but u=0.65).
- `zero_and_small_slip` (9): zero-slip kinematics `Z_common_translation` (q=0.9, equal translation velocities), `Z_rigid_body_rotation` (q=0.92, rigid body V + Omega cross (x-O) and spin=Omega), `Z_spin_about_normal` (q=0.9, equal spins parallel to n); regularization sweep `Z_reg_0`..`Z_reg_5` (q=0.9, tangential slip amplitudes 0, 1e-5, 1e-3, 0.01, 0.1, 1.0 along unit tangent `(0.6*t1 - 0.8*t2)`).
- `boundary_and_noncontact` (8): `B_below_one` (q=1-1e-6, active), `B_exact_one` (exact float q=1.0 along x axis), `B_above_one_cohesive` (q=1+1e-6, cohesive attraction but zero dissipation), `B_mid_cohesive` (q=1.08, strong cohesive attraction but zero dissipation), `B_q120_cutoff` (q=1.2, support boundary), `B_far_noncontact_q125` (q=1.25, outside neighbor radius), `B_far_noncontact_q130` (q=1.3, outside), `B_core_fault` (q=0.6 -> d=1.2h, expects ValueError core separation).

Geometry common values: `n = (0.6, 0.8, 0.0)`, `t1 = (-0.8, 0.6, 0.0)`, `t2 = (0,0,1)`, pair center `(0.011, -0.007, 0.013)` (so total moment about origin O=(0,0,0) is nontrivial). Material columns `c = [b, chi, eta, kappa]` default `[1,1,1,1]` except explicit b variants above; `chi=1, eta=1, kappa=1` in all cases; `gamma = 1.0` everywhere. All legal ranges of manuscript line 490 and `|z|<=1, |u|<=1` were verified in `data/ref_selfcheck.json`.

## 8. Execution, failure handling and stop rules

Execution order:

1. Run `src/verify_inputs.py` from `runs/T005/a001` with locked Python `-B`: verify Python/NumPy/SciPy versions, source file SHA256s and frozen T005 SHA256s listed above (pre_registration.md hash checked against ledger event). Exit nonzero and STOP before any author contact call on mismatch.
2. Run `src/run_contact_checks.py` from `runs/T005/a001` with locked Python `-B`. It imports author `atomlab.material` only for tested outputs, and `ref_contact` for reference values. For unexpected exceptions on non-fault cases it catches and records traceback and marks the case failed while continuing to collect other raw states; `B_core_fault` expects its specified `ValueError`. Writes all raw arrays, per-case rows, per-gate rows, symmetry rows and summary even when failures occur. Exit code 0 iff every prereg gate passes (all cases and all symmetries); else exit code 1.
3. Generate `handoff.md` via `src/build_handoff.py` strictly from `data/summary.json` and result CSVs (no hand-written result numbers). Build `SHA256SUMS.txt` excluding itself and `.venv`/`__pycache__` (and excluding the manifest builder's own live stdout/stderr redirection files); verify with `sha256sum -c`.
4. Record ledger OBS/FAIL and final `READY_FOR_REVIEW` (or `BLOCKED` if environment/ledger unavailable). Stop and await review; do not enter next task.

Failure rules:

- On any gate failure: preserve inputs, author outputs, independent expected values, absolute/relative errors and minimal case spec (`id` in `params/cases.json` suffices to reconstruct the exact 2-particle state). Record the full batch in ledger as FAIL/OBS with counts and first failing gate. Classify each failure as one of: `Reference Bug` (error traceable to our reference formula/sign mistake), `Test Harness Bug` (error in test/baseline/symmetry wiring or matrix application), `Author Implementation Discrepancy` (author output departs from manuscript formula after coordinate/sign/arm/label/reference review), or `Undetermined`.
- Review coordinates, sign conventions (`n` from i to j, `w = u_j - u_i`, force on i vs j, spin cross order), lever arms (`arm0 = c - x0`, `arm1 = c - x1`), label order and reference arithmetic before attributing an error to author code.
- If reference or test harness code must be corrected, preserve failed versions and logs under the attempt, never overwrite raw failed logs, append a ledger explanation and create the corrected version in a NEW attempt directory (`runs/T005/a002` etc.). Never relax pre-registered tolerances or edit author physics to pass.
- If failure remains unexplained after that review, stop further expansion and submit for review (`READY_FOR_REVIEW` with honest failed gates, or `BLOCKED` if required deliverables cannot be produced). Do not claim full simulator, production solver, or robot capability verification even if 100% of gates pass.

## 9. Output paths

Under `runs/T005/a001`:

- `pre_registration.md`, `source_correspondence.md`, `params/t005_params.json`, `params/cases.json`
- `src/ref_contact.py`, `src/build_cases.py`, `src/ref_selfcheck.py`, `src/verify_inputs.py`, `src/run_contact_checks.py`, `src/test_contact_prereg.py` (unittest regression of frozen local-contact properties in this attempt dir only), `src/build_handoff.py`
- `data/ref_selfcheck.json`, `data/input_verification.json`, `data/raw_outputs.json` (full per-case author and reference arrays and baseline arrays), `data/case_results.csv` (per-case pass/fail and key values), `data/gate_results.csv` (every single gate evaluation with value, threshold, pass flag and error), `data/symmetry_results.csv`, `data/summary.json`
- `logs/` with environment, exact commands, stdout, stderr and exit codes for every run, including preserved failed attempts if any occur
- `handoff.md` (English, sections Question / Source / Method / Expected vs observed / First discrepancy / Reproduce / Evidence / Question for Omar), `SHA256SUMS.txt`.
