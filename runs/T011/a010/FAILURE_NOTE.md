# T011 a010 FAILURE_NOTE (preserved sealed FAILED attempt)

- Frozen under ledger OBS E000528 (code_hashes.json sha256 421b5ce0d08ae9cc92f324ed1ace60df531a16fc758f3c98863e383964fee9e4, 9 entries, 15... no: 9/9 verified unchanged at seal).
- Post-freeze strict build PLAN E000529:
  - Invocation 1 failed immediately with shell path typo (`../../runs/...` too shallow from `runs/T011/a010`), exit code 127 (`logs/replay_stderr_attempt1_rc127.txt`).
  - Invocation 2 with absolute locked venv python exited 1 after ~7 s (`logs/replay_stderr.txt`, `logs/replay_exit.txt`), FAIL logged in ledger E000531.
- Cause: `src/build_replay.py` line 272 asserted that cumulative `D_resp` at the LAST NOMINAL OUTPUT NODE (`d["t"][-1]`) equals `summary_core["ledger_totals"]["D_resp"]` for partial FAILED runs. For partial FAILED runs `ledger_totals` sums ALL substeps in `substeps.csv` through failure time `t_last = 0.3872948908060789 s` (full-substep sum `3.471764163800034e-07` matches `lt` bit-exactly), which includes tail substeps after the last nominal output node. The difference `7.745974607210451e-12` is physical tail dissipation after the last nominal node, not a ledger inconsistency. All COMPLETED cross-checks were exact and passed.
- Resolution per WORKBUDDY.md: frozen `a010` is sealed unchanged as FAILED. The corrected final synthesis runs in fresh `runs/T011/a011/` (lineage: `a010` -> `a011`, script cross-check fix only, zero physics changes). Downstream deliverables `handoff.md`, `summary.md`, `manifest_index.md`, and `replay.html` live in `a011`.
