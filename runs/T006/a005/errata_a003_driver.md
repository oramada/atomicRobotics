# Errata for Sealed T006 Attempt a003 (Layer 2 Driver Ledger Accumulator Crash)

## Status and scope

- Attempts `runs/T006/a001`, `runs/T006/a002` and `runs/T006/a003` are ALL SEALED and immutable. None was modified, deleted, or re-run after its recorded failure.
- Classification: INTEGRATION DRIVER bookkeeping initialization bug (post-solve summary accumulator dict key missing), NOT a Newton residual, discrete-gradient, contact force, or physical parameter defect. The failed Layer 2 run completed its first Newton substep solve and wrote its substep CSV row before crashing during summary dictionary accumulation.
- Ledger trail: `E000157` OBS (a003 freeze before runs), `E000158` PLAN, `E000159` OBS (a003 verify_inputs exit 0 with 24 hashes and Layer 1 159/159 PASS, max inner work error 5.42e-20, max Cartesian+z mechanical work error 2.17e-19), `E000160` PLAN (run Layer 2 and unittest in a003), `E000161` OBS (run_trajectories exit 1 on first run), `E000162` FAIL (a003 sealed), `E000163` OBS (sealed a003 hashes), `E000164` PLAN (create a004 with only ledger_tot R_disc init fix, smoke test in system temp dir, refreeze).
- Prior harness errata `errata_a001_harness.md` (Layer 1 endpoint z argument and midpoint separation vector) and `errata_a002_harness.md` (Layer 1 internal force work sign) are kept byte-identical.

## a003 Layer 2 crash observed facts

- Command run from `cwd=runs/T006/a003` with locked interpreter `-B`: `src/run_trajectories.py > logs/trajectories_stdout.txt 2> logs/trajectories_stderr.txt`, exit code 1 in ~1 second.
- stdout content: single line `START trajectory_free_dt_1 dt_nom=0.01` (first of 24 runs, coarsest grid of `free`).
- stderr traceback chain:
  - `src/run_trajectories.py` line 142 `integrate_case(rcase, dt_nom, p, settings, out_prefix)`
  - `src/dg_solver.py` line 754 `outcome = run_interval(cur, t_nom0, dt_nom, 0)`
  - `src/dg_solver.py` line 751 `st_next = accept_sub(res, state_start, t_start, duration, depth, 0)`
  - `src/dg_solver.py` line 696 `ledger_tot[k_acc] += val` -> `KeyError: 'R_disc'`
- Only partial CSVs for `free_dt1` exist in `a003/data/trajectories/` (`free_dt1_substeps.csv`, `free_dt1_trajectory.csv`, `free_dt1_nominal_steps.csv`); no `_summary_core.json`, no other case data, no convergence tables. No `src/__pycache__` created.

## Root cause and exact fix

`integrate_case` initialized `ledger_tot` at `src/dg_solver.py` line 610 as:
```
    ledger_tot = dict(W_drive=0.0, D_resp=0.0, D_contact_n=0.0, D_contact_t=0.0,
                      delta_E_sum=0.0, abs_work_terms=0.0)
```
Inside `accept_sub` (lines 692-696), the accumulation loop iterates over five keys including `("R_disc", "R_disc")` and executes `ledger_tot[k_acc] += val`. `R_disc` was absent from `ledger_tot` (while `acc_nom` per-nominal dict at line 639 correctly contained `R_disc=0.0`), raising `KeyError` on the first accepted substep.

Exact fix in `a004/src/dg_solver.py` (adds `R_disc=0.0` to `ledger_tot` only):
```
    ledger_tot = dict(R_disc=0.0, W_drive=0.0, D_resp=0.0, D_contact_n=0.0, D_contact_t=0.0,
                      delta_E_sum=0.0, abs_work_terms=0.0)
```

### Additional pre-freeze summary-serialization bug caught by smoke round 1 (ledger PLAN addendum E000165)

Before `a004` was frozen (no `code_hashes.json` written yet, no formal Layer 1 or Layer 2 run in `a004`), disclosed smoke round 1 in an auto-deleted OS temp directory hit a second post-solve summary bug at `src/dg_solver.py` line 847: `failure_detail=_json_safe(failure_detail)` raised `NameError: name '_json_safe' is not defined` (`_json_safe` was never defined anywhere in `dg_solver.py`, so EVERY summary return would have crashed). Round 1 failed logs are preserved untouched in `a004/logs/freeze_stdout.txt`, `freeze_stderr.txt` and `freeze_exit.txt` (exit 1). Ledger `PLAN` addendum `E000165` was recorded before fixing. An AST static audit of all `a004` scripts confirmed `_json_safe` was the only undefined global symbol.

Fix (line 847 only, summary serialization): `failure_detail=failure_detail` (the dict is built exclusively from plain `str`/`float`/`None` at lines 712-715 and 725-727, directly serializable by `json.dumps`). Zero change to solver residuals or state updates. Smoke v2 results are recorded in `a004/logs/freeze_v2_stdout.txt`.

What is NOT changed:
- `residual_raw`, `scaled_residual`, `solve_newton`, `discrete_grad_pair`, `stage_contact`, `local_screens`, `attempt_substep` state/row formulas: zero bytes changed.
- Accepted substep state transitions `x^+ = x^- + k*v_bar`, `v^+ = 2*v_bar - v^-`, `omega^+ = 2*omega_bar - omega^-`, `z^+ = 2*z_bar - z^-`, dyadic event subdivision logic and failure abort rules: zero bytes changed.
- `ledger_tot` summary usage at lines 850-855: `R_disc` accumulated in `ledger_tot` is an extra diagnostic sum; `R_disc_sum_substeps` and `ledger_identity_gap` in the summary already use `delta_E_sum - (W_drive - D_resp - D_contact_n - D_contact_t)` and endpoint difference directly, so adding `R_disc` to `ledger_tot` does not even alter any reported energy identity metric.
- All pre-registered thresholds in `params/t006_params.json`, cases in `params/cases.json`, Layer 1 states, `pre_registration.md` and `source_correspondence.md` are byte-identical to `a001`/`a002`/`a003`.

## Pre-freeze engineering smoke test (disclosed, non-scientific, outside attempt dirs)

Before writing `a004/data/code_hashes.json` and before any `a004` verify_inputs/Layer 1/full Layer 2 run, a disclosed engineering smoke test was run (per PLAN `E000164`):
- Candidate `src/dg_solver.py` text was loaded via in-memory `exec` (not imported from an attempt `src/` dir).
- `integrate_case` was called for all 8 frozen cases with case duration `T` shortened to exactly `3 * dt_nom` (coarsest `dt_nom` of each case) writing CSVs only inside a Python `tempfile.TemporaryDirectory()` in the OS temp folder (outside `runs/`), which auto-deletes on exit. These 3-interval runs are purely to verify driver completion, CSV streaming closure and summary dictionary schema; none of their numbers are used or reported as scientific results.
- Checked each returned summary has all keys consumed by `src/run_trajectories.py` (`status`, `n_nominal_completed`, `ledger_totals`, `metrics` inputs, `cross_q1_events`, `cross_cutoff_events`, `nom_end_states`, etc.).
- Real scientific verification in `a004` runs ONLY after `data/code_hashes.json` freeze, ledger freeze OBS, `verify_inputs.py` and `layer1_checks.py` pass.

## Other changes in a004 (non-physics, non-threshold)

- `src/test_t006.py`: still exactly 8 test methods; `test_08_author_material_hash_unchanged` adds read-only SHA256 verification of the 8 sealed `a003` files listed below (in addition to `a001`, `a002` and `material.py` checks).
- `src/build_handoff.py` unchanged from `a003` (already discovers and copies all `errata_*.md` dynamically in the reviewer Reproduce block, and lists all in Evidence).

## Sealed a003 non-modification hashes (from ledger E000163)

- `data/layer1_summary.json`: `ea1659ec58fea40f9fda867a97a10763167b47580fe1f4bdf5937d989426e249`
- `data/code_hashes.json`: `a4bce85e8b6285e56d205268ba0cc0ce95e5d9e474b10de36543df9d15980075`
- `data/environment_record.json`: `136e389979e297a1cb2a38a00350f8182d9907bf94ac63fd9c76790303d6e3eb`
- `logs/trajectories_stdout.txt`: `9bb0cead1afcb150927007bad59a7ae9595c9435b7928184cab24dd6b0888f91`
- `logs/trajectories_stderr.txt`: `97745d8d192b3ea574480354238535e10eef4245ad2f243ee1f9bb2f460940cf`
- `logs/trajectories_exit.txt`: `4355a46b19d348dc2f57c046f8ef63d4538ebb936000f3c9ee954a27460dd865`
- `data/trajectories/free_dt1_substeps.csv`: `3444c8cceda8342a6b849bc6ee4f01969b3d9bce1115025f8f0d3f741deff446`
- `src/dg_solver.py` (original unmodified solver): `206eb9ecc051de9b5e62fc7540f958be6fe49364331f258aa418aa1659b0ef5f`
