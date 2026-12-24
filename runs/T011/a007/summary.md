# T011 a007 Summary (SEALED FAILED preflight attempt -- zero simulations executed)

## Outcome

Status: FAILED at harness preflight (exit code 1, logs/run_exit.txt = 1; CORRECTION E000472 to initial E000471 text).
No solver child process was ever launched, zero runs were copied, data/runs/ and data/figures/ contain no files, and no simulation data exist in this attempt.

## Frozen provenance and failure cause

- Frozen at ledger OBS E000469 (freeze manifest data/code_hashes.json sha256 5fe22966384a3870fd9a165b5d00591b46d6bf3516a3b385464d5e3cf77c0dc6; pre_registration.md sha256 efa4a6b4781445e7140dbc62b3270e29cb3d280e291de1e50bb24add862c6cad). Execution PLAN E000470.
- run_a007.py passed initial checks (ASCII decode of pre_registration.md, engineN_ext sha256 match, engineN/physicsN byte-identity with sealed a006 manifest, grid/X0/pos_const equality with a006, and data/code_hashes.json sha256 self-check over 15 files).
- It then entered slot-spec validation and crashed on the FIRST fresh slot (b0_2S2D_off_g1):
  KeyError 'k_cell' in src/wall_runner.py validate_slot_spec (line 89: k = float(spec['k_cell'])), because slot dicts carry k_cell in spec['grid_row']['k_max'] and do not define a top-level 'k_cell' key.
- logs/run_stderr.txt preserves the full Python traceback. Frozen files were NOT edited after E000469; per discipline failed frozen attempts are sealed unchanged.

## Scientific content and disposition

None of the planned 23 fresh R1/R2 and staged-horizon slots or 6 Group 0 provenance copies was executed. a007 contributes zero mechanical or numerical results and is not used as evidence for any R1/R2, Section 8 horizon, or Section 9/10 claim.

Follow-up: fresh attempt a008 will use the corrected validate_slot_spec (reading spec['grid_row']['k_max']) and MUST pass a pre-freeze end-to-end child-process smoke test of wall_runner.execute_slot (one real short off trajectory and one forced-timeout sleep child verifying WALL_TIMEOUT_ABORT and taskkill /F /T cleanup) before code_snapshot and code_hashes.json are written. All scientific specifications of a007 (signals, grids, horizons, wall caps, Section 9/10 formulas, hard reserve formula) were valid and carry over to a008.

## Reproduce / verification of seal

- Relative SHA256SUMS.txt in this directory lists all sealed files except itself; verify with:
  (cd runs/T011/a007 && sha256sum -c SHA256SUMS.txt)
- Do NOT run frozen src/run_a007.py (it would repeat the same preflight KeyError; scripts are preserved as frozen evidence).
