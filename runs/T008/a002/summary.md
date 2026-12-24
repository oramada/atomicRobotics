# T008 a002 Summary - Layer 1 First Execution (FAILED attempt, retained)

## Status

FAILED attempt. layer1_checks.py exited with code 1 after completing all A/B/C/D numerical
computations and writing six CSV tables. The failure occurred at the final JSON summary write:
`TypeError: Object of type bool is not JSON serializable` in `write_json_x("data/layer1_summary.json", results)`
because some values inside `results` were numpy scalars (np.float64 / np.bool_) rather than Python
native types. Raw stderr is in `logs/layer1_stderr.txt`; stdout is empty. Per pre-registration this
attempt is NOT counted as a Layer 1 PASS. No frozen file was edited. A fresh attempt (a003) repeats
the identical gates with an explicit numpy-to-native conversion fix.

## Frozen inputs (see data/code_hashes.json, sha256 b473b2da1efa9b19840382f1c502a22c12b8990971c62cc5e1c471febd8e828a)

- params/layer1_params.json (3 registered states: multi_contact_3d, cohesive_3pair, mixed_three_regimes)
- src/physics3.py (21-unknown three-particle implicit midpoint + pairwise discrete-gradient core, sha256 3565b92a...)
- src/ref3.py (independent pure-Python reference)
- src/layer1_checks.py, src/common_t008.py, src/test_layer1.py
- byte-identical code_snapshot/
- pre_registration.md

## What completed before the crash

All numerical sections ran to completion and wrote these tables (excluded from PASS until a clean
rerun, but recorded here as observed evidence):

1. author_crosscheck.csv (section A): all 3 states passed. Reference vs author atomlab.material.internal:
   - multi_contact_3d: pot_err 0.0, force_rel 2.14e-16, torque_rel 3.47e-18, grad_rel 4.34e-19,
     rate_rel 5.98e-17, loss_rel 8.33e-17, net_force_norm 2.48e-16, net_torque_norm 3.98e-18,
     dissipative power + contact loss residual 8.33e-17. Coverage True (all q<1).
   - cohesive_3pair: pot_err 6.78e-21, force_rel 0.0, grad_rel 3.39e-21, rate_rel 5.55e-17,
     net_force_norm 6.51e-19, net_torque_norm 0.0. Coverage True (all 1<q<1.2).
   - mixed_three_regimes: pot_err 0.0, force_rel 2.08e-17, rate_rel 1.83e-16,
     net_force_norm 2.46e-17. Coverage True (one compressed, one cohesive, one beyond cutoff).
2. fd_gradient.csv (section B1): both smooth states passed. multi_contact_3d rel_force 2.67e-10,
   rel_zgrad 7.72e-11, margin 0.06398; cohesive_3pair rel_force 8.48e-10, rel_zgrad 4.73e-11,
   margin 0.05038.
3. boundary_one_sided.csv (section B2): all 4 one-sided labels passed. max_err q1_left 6.00e-9,
   q1_right 1.00e-7, q12_left 3.00e-6, q12_right 0.0.
4. discrete_grad_work.csv (section B3): 6 state-pair cases all passed; |work_err| <= 1.36e-20.
5. single_step_conservation.csv (section C): 4 steps all passed (multi_contact_3d and
   mixed_three_regimes at k=1e-4 and 5e-5): newton_scaled_resid <= 1.92e-13,
   net_force_rel <= 3.88e-17, net_torque_rel <= 3.33e-17, pair_res_max <= 5.65e-18,
   |R_disc| <= 6.04e-18, normalized energy residual <= 6.04e-18, dP_norm <= 3.70e-20,
   dL_norm <= 1.67e-21.
6. bounds_matrix_check.csv (section D): 203 rows (3 registered states + 200 deterministic random
   legal states), all pass. max ratio_mech 1.0000000000000009, max ratio_resp 1.0,
   max bound formula relative difference <= 1.65e-16.

Important formatting side effect: because write_csv_x also fell through to str() for numpy scalars,
some CSV cells contain the literal prefix `np.float64(...)`. Numeric values in the frozen CSV
tables are still parseable after stripping that prefix; the a003 rerun will write plain floats.
The tolerance used in code for the section D ratio gate is 1+1e-9 while pre_registration text says
1+1e-10; observed maxima satisfy the stricter 1+1e-10, and a003 aligns the documentation/code.

## Missing outputs

- data/layer1_summary.json (not written; serialization crash)
- logs/unittest_stdout.txt, logs/unittest_stderr.txt (unittest not run because summary absent)
- attempt-level summary artifact and SHA256SUMS.txt (manifest generated when sealing this attempt)

## Disposition

Sealed as a failed attempt; all frozen files preserved unchanged. No physics parameter, state or
gate was modified. Proceed to a003 with the same physics and gates, adding a recursive conversion of
numpy scalars/arrays to Python native types in common_t008.py JSON/CSV writers and in the summary
dict construction.
