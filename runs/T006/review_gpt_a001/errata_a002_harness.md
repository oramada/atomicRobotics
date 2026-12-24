# Errata for Sealed T006 Attempt a002 (Layer 1 Harness Sign Consistency Only)

## Status and scope

- Attempt `runs/T006/a001` and attempt `runs/T006/a002` are BOTH SEALED and immutable. Neither was modified, deleted, or re-run after its failure.
- Classification: TEST HARNESS formula sign inconsistency in `a002/src/layer1_checks.py` (gate `cartesian_plus_z_work_equals_neg_dU`) only. Solver `src/dg_solver.py`, physical parameters, all pre-registered gate limits, cases, and author code were NOT changed.
- Ledger trail: `E000152` PLAN (run verify_inputs and Layer 1 in a002), `E000153` OBS (verify_inputs exit 0 with 23 hashes checked; layer1_checks exit 2 with 151/159 gates passed), `E000154` FAIL (a002 sealed with root-cause diagnosis), `E000155` OBS (exact SHA256 of eight a002 artifacts recorded for non-modification audit), `E000156` PLAN (create a003 and fix only this formula plus audit labels).
- For the earlier `a001` -> `a002` two harness typos (endpoint `z1m` argument and midpoint separation vector), see `errata_a001_harness.md` (kept byte-identical in `a003`, SHA256 `8b1350098b61c86e17e1edae8b414fbfd80434930b7b88a53778c00cc3b6f6cb`).

## a002 observed result (before Layer 2, no trajectories run)

- `verify_inputs.py` exit 0 (all 23 frozen and author hashes matched).
- `layer1_checks.py` exit 2, `151/159` gates passed, `all_pass=False`.
- The two `a001` typos were fixed and PASSED 14/14:
  - `dg_inner_work_identity` (`max_work_inner_err = 5.421010862427522e-20`), `substrates_u_match` 14/14, `zero_increment_exact_limit_branch` PASS.
  - `central_force_parallel_midpoint_sep` 14/14 (`max_central_dir_err = 1.8474235453995741e-16`), `action_reaction` (`max_action_reaction_err = 0.0`), `n_bar_inner_identity` (`max_nbar_err = 8.67e-18`).
- Continuous limit sequence PASSED: errors `[6.49300487211707e-05, 6.498857433121646e-07, 6.4989160129813595e-09, 6.498338672722426e-11]`, ratio `1.0008214687514344e-06`, monotone.
- All stage contact force, moment, loss, energy and power checks passed (`max_stage_power_err = 1.7347e-18`, `max_author_force_err = 1.3986e-17`, `max_author_loss_err = 1.3010e-18`).
- The 8 failures were ALL one gate, `cartesian_plus_z_work_equals_neg_dU` (limit `2e-17`, from pre-registered `params/t006_params.json` unchanged):
  - `L1_all_dz` (`0.0002206305492117692`, first failed gate)
  - `L1_pure_z_fixed_x` (`1.762491665473946e-06`)
  - `L1_pure_z0_fixed_x` (`6.9962850605701724e-06`)
  - `L1_cross_q1_down` (`3.8277923446356545e-05`)
  - `L1_cross_q1_up` (`5.241843795679935e-05`)
  - `L1_cutoff_down` (`6.080087744153949e-07`)
  - `L1_cutoff_up` (`8.28511150908684e-07`)
  - `L1_oblique_nbar` (`1.7612778231497216e-06`)
- Layer 2 trajectories were correctly NOT run (`data/trajectories` absent; `src/__pycache__` absent).

## Root cause: mixing force work (-dU) with potential derivative work (+dU) on z

Original `a002/src/layer1_checks.py` lines 155-157:
```
        w_cart = vdot(fc0_ref, [float(v) for v in dx0]) + vdot(fc1_ref, [float(v) for v in dx1])
        w_z = float(G[1]) * (z0p - z0m) + float(G[2]) * (z1p - z1m)
        cart_err = abs((w_cart + w_z) + du_ref)
```

Here `G = (G_d, G_z0, G_z1)` is the discrete gradient with respect to coordinates `(d, z0, z1)` satisfying `G.dot([delta_d, dz0, dz1]) = du_ref` (verified independently to `5.42e-20`).
- Physical Cartesian force on particle 0 is `F0 = -dU/dx0 = +G_d * n_bar` (`fc0_ref = G[0]*n_bar_ref` in code), and on particle 1 `F1 = -F0`. Therefore `w_cart = F0.dx0 + F1.dx1 = G_d*(n_bar.(dx0-dx1)) = -G_d*delta_d` is mechanical work BY pair forces (equal to `-dU` from translation).
- The internal force conjugate to coordinate `z_i` is `-dU/dz_i = -G[i+1]`, so mechanical work by internal forces is `-G[1]*dz0 - G[2]*dz1 = -dU_z`. The old line omitted the minus signs and computed `+dU_z` instead.
- Hence `w_cart + w_z` evaluated `-G_d*delta_d + dU_z` instead of `-(G_d*delta_d + dU_z) = -du_ref`. Comparing that sum against `(-du_ref)` produced an error equal to `2*dU_z = 2*(G[1]*dz0 + G[2]*dz1)`. On `L1_all_dz`, `G[1]*dz0 + G[2]*dz1 = 1.1031527e-4`, twice which matches the observed `0.0002206305492` to rounding of printed values.

Fix in `a003/src/layer1_checks.py` (only two minus signs added on `w_z`; threshold and comparator untouched):
```
        w_cart = vdot(fc0_ref, [float(v) for v in dx0]) + vdot(fc1_ref, [float(v) for v in dx1])
        w_z = -float(G[1]) * (z0p - z0m) - float(G[2]) * (z1p - z1m)
        cart_err = abs((w_cart + w_z) + du_ref)
```
So `w_cart + w_z` is now pure mechanical work by all forces (Cartesian plus internal conjugate forces), which must equal `-du_ref`. Read-only verification on all 14 frozen Layer 1 states before freezing `a003` gave max residual `2.168404344971009e-19` against limit `2e-17`.

## Other changes in a003 (non-physics, non-threshold)

- `errata_a001_harness.md` copied byte-identical; new `errata_a002_harness.md` added (and included in `data/code_hashes.json` and `code_snapshot` rules for files).
- `src/build_handoff.py`: dynamic copy block and Evidence list now include every existing `errata_*.md` file (so fresh reviewer reproductions also pass `verify_inputs.py`); directory note states all prior attempts are sealed unmodified. Attempt label `att_rel` remains dynamic.
- `src/test_t006.py`: still exactly 8 test methods; `test_08_author_material_hash_unchanged` additionally verifies the eight sealed `a002` hashes (read-only, if directory exists).

## Sealed a002 non-modification hashes (from ledger E000155)

- `data/layer1_summary.json`: `21b2da0f5c5d3efb58d87304429a60dea0695cd19cec47677b3b2906c9989bce`
- `data/layer1_gates.csv`: `be8e9547e6d2048c4b8c38bbad3e04ca0ad13f39d3698179e664937ce0c2105f`
- `data/layer1_state_details.csv`: `3b57dadb82d5f64a6e0f02943e319972cf25d3d99c52b118664666410102fae4`
- `data/layer1_limit_sequence.csv`: `3ba032469248426e21202022f4a903faf46af76e210eac1af24021f432cb8a7e`
- `logs/layer1_exit.txt`: `53c234e5e8472b6ac51c1ae1cab3fe06fad053beb8ebfd8977b010655bfdd3c3`
- `src/layer1_checks.py`: `aba398359c2236046ef7ade52d9570d9fab908fac74f4b8797cfdf79a6c6c9bc`
- `data/code_hashes.json`: `77bec0b39b55d40a4756f1ea7298e8bed2389f294915416ee1e77ba125296d3c`
- `data/environment_record.json`: `22151b164e12fcf88cd0e226d682b7246241dc7ccf7cf128f5c585c4c8de5868`
