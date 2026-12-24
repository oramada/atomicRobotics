# Errata for Sealed T006 Attempt a001 (Layer 1 Harness Only)

## Status and scope

- Attempt `runs/T006/a001` is SEALED and immutable. No file inside `a001` was modified, deleted, or re-run after its Layer 1 failure.
- Classification: TEST HARNESS reference-computation bug in `a001/src/layer1_checks.py` only. The paired discrete gradient solver (`src/dg_solver.py`), physical parameters, pre-registration gates, and author code were NOT defective in the Layer 1 check and were NOT changed.
- Ledger trail: `E000147` OBS (verify_inputs exit 0; Layer 1 exit 2, 110/159 gates passed), `E000148` FAIL (a001 sealed), `E000149` OBS (exact SHA256 of six a001 artifacts recorded for non-modification audit), `E000150` PLAN (create `runs/T006/a002`, fix only the two harness typos and attempt labels, re-freeze hashes before running).

## a001 observed failure summary

- `verify_inputs.py` exited 0 (all 22 frozen/author hashes matched).
- `layer1_checks.py` exited 2 with 110/159 gates passing; 49 gates failed:
  - `central_force_parallel_midpoint_sep`: 14 failures
  - `cartesian_plus_z_work_equals_neg_dU`: 12 failures
  - `substrates_u_match`: 11 failures
  - `dg_inner_work_identity`: 11 failures
  - `zero_increment_exact_limit_branch`: 1 failure
- Continuous-limit monotonicity and last/first error ratio gates PASSED in a001 (errors 6.49300487211707e-05, 6.498857433121646e-07, 6.4989160129813595e-09, 6.498338672722426e-11; ratio 1.0008214687514344e-06, ~2nd-order convergence).
- All stage contact force, torque, loss and power consistency checks against the pure-Python reference and `atomlab.material.internal` PASSED (author force discrepancy down to ~1.3e-18 N, loss discrepancy ~5.4e-20 W).
- No Layer 2 trajectories were run in `a001` (Layer 1 precondition gate correctly blocked them). No `src/__pycache__` was created.

## Root cause 1: wrong minus-end z0 argument in du_ref

Original `a001/src/layer1_checks.py` line 125:
`du_ref = ref_pair.u_pair(d_plus, z0p, z1p, b0, b1, p) - ref_pair.u_pair(d_minus, z0m, z0p, b0, b1, p)`

The minus-end `u_pair` call passed `z0p` (plus-end internal state of particle 0) instead of `z1m` (minus-end internal state of particle 1). Because minus-end energy was evaluated at mixed endpoint coordinates, `du_ref` was wrong whenever `z0` and `z1` changed by different amounts. This single typo caused the 11 `substrates_u_match` failures, 11 `dg_inner_work_identity` failures, 12 `cartesian_plus_z_work_equals_neg_dU` failures (through `-du_ref`), and the single `L1_zero_increment` failure. In `L1_zero_increment` (`z0m=z0p=0.04`, `z1m=z1p=-0.06`, zero position and z increments), the buggy minus-end call evaluated `u_pair(d, z0m, z0p)` = `u_pair(d, 0.04, 0.04)` instead of `u_pair(d, 0.04, -0.06)`, producing a deterministic nonzero `du_ref = 2.8400102817421324e-06` instead of exact `0.0`.

Fix in `a002/src/layer1_checks.py`:
- `u_minus_ref_std = ref_pair.u_pair(d_minus, z0m, z1m, b0, b1, p)`
- `u_plus_ref_std = ref_pair.u_pair(d_plus, z0p, z1p, b0, b1, p)`
- `du_ref = u_plus_ref_std - u_minus_ref_std`

Independent diagnostic before editing confirmed that on `L1_d_pos` the solver discrete-gradient inner product work error against the correctly evaluated endpoint potential difference is `0.0` (both equal `1.1400000000000087e-05`), while the buggy `du_ref` differed by `4.190906202770808e-07`.

## Root cause 2: wrong midpoint separation vector in central_force_parallel_midpoint_sep

Original `a001/src/layer1_checks.py` line 161:
`mid_sep = [0.5 * (float(x1p[i] + x0p[i]) - float(x1m[i] + x0m[i])) for i in range(3)]`

That expression computes `0.5 * ((x1p + x0p) - (x1m + x0m))` (sum of the two particles' positions, i.e. twice the midpoint displacement of the center of mass sum) instead of the midpoint pair separation `x1_bar - x0_bar = 0.5 * ((x1m + x1p) - (x0m + x0p))`. Because `n_bar = (a^+ + a^-)/(d^+ + d^-) = (x1_bar - x0_bar) / ((d^+ + d^-)/2)` is parallel to the true midpoint separation `x1_bar - x0_bar`, all 14 `central_force_parallel_midpoint_sep` gates failed due to the test vector definition, not the force direction.

Fix in `a002/src/layer1_checks.py`:
`mid_sep = [0.5 * ((float(x1m[i]) + float(x1p[i])) - (float(x0m[i]) + float(x0p[i]))) for i in range(3)]`

## Other changes in a002 (non-physics, non-threshold)

- `src/build_handoff.py`: replaced hardcoded `runs/T006/a001` labels and `in a001` text with dynamic `root.name`-based attempt label/path (`att_rel`); included `errata_a001_harness.md` in Evidence and in the fresh-directory Reproduce copy block so `verify_inputs.py` can check every entry of `code_hashes.json`.
- `src/test_t006.py`: kept exactly 8 test methods (as stated in `pre_registration.md` section 13); extended `test_08_author_material_hash_unchanged` to also assert the six sealed `a001` SHA256 hashes read-only when `runs/T006/a001` exists.

## Byte-identical files carried over from a001 (verified SHA256)

- `pre_registration.md`: `9a2d7911209ecde754f0b8e7e3a08502a45f74be11c1f6b81d81d571dc61883a` (zero threshold, case, tolerance, or stopping-rule changes)
- `source_correspondence.md`: `bdd15d245cfa2e09296b15038ead0e7c90b188435b294b2aadb4dd0c345573b7`
- `params/t006_params.json`: `cfb36c17a61c574ab5e4b331a5f0bd614ce758896f836fa27aa568c748300935`
- `params/cases.json`: `2172fb2ba0671d87f3c8b80b6a8ded0844bb7f7f588882822eef3b9a9f4fbddc`
- `params/layer1_states.json`: `191af14c0007c5bc1a08fe9fc26d3fda39e83ecf1e8f8c754e0791590071db98`
- `src/dg_solver.py`: `206eb9ecc051de9b5e62fc7540f958be6fe49364331f258aa418aa1659b0ef5f`
- `src/ref_pair.py`: `bf3b02622f3958f5c7da7a9e01e2ca37febfdcde9e0e6c27472abed27083faed`
- `src/run_trajectories.py`: `5cbe4b4088afd7d5a72a91fcdd6ced158280a38cb312cacbe1c039daff02810a`
- `src/verify_inputs.py`: `352ba5418055bb531c873c62bd6987b813d04ba7dc3c351733a149e6fea38771`
- `src/common_paths.py`: `85c0f45d85b1b52747a33f78977ae15dbfa0ecc516e14d60d96796cda5b20dd6`
- `src/build_cases.py`: `9851c2ac544d09905d04e93fbd873bc72aeb4eb127906866c17e7909c5722f91`
- `src/build_layer1_states.py`: `cfb26c816c9b52394c41a477908a28752a12335b5c9cf1d66a0fb953cb757129`
- `src/static_budget.py`: `b8f8b84d3f6ae9410e51fa70ae8af1158a6e1b6bcf9575b77ce967a91232e0d9`
- `src/build_manifest.py`: `815c9ada0146267c6e00c626839957298c0dcecee30c71a60545f6a2244e5f63`

Only 4 files differ from `a001` among the original frozen set: `src/layer1_checks.py` (two typos above), `src/build_handoff.py`, `src/test_t006.py` (attempt labels / audit check). `errata_a001_harness.md` is newly added in `a002`.

## Sealed a001 non-modification hashes (from ledger E000149)

- `data/layer1_summary.json`: `b5e2db41e74a154beb15c67e744bec37494fb3bd5282ee252e1b2110ea8146f6`
- `data/layer1_gates.csv`: `b689c6f97df479cd848ca5853215c3b953ec0bb9b700cf7454d13eae78e7dae9`
- `data/layer1_state_details.csv`: `3a339a542fda70ac134bc13941949f4a25e55b28e408d7debf27ab0f65d71558`
- `data/layer1_limit_sequence.csv`: `3ba032469248426e21202022f4a903faf46af76e210eac1af24021f432cb8a7e`
- `logs/layer1_exit.txt`: `53c234e5e8472b6ac51c1ae1cab3fe06fad053beb8ebfd8977b010655bfdd3c3`
- `src/layer1_checks.py`: `e3a7f36daa0a796e1518cd3f59aa7b4fa4454f10846c661ee01c42703b1713d6`
