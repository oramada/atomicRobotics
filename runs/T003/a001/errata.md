# T003 errata: T002 a003 Stage 1 summary attempt label

Task T003, WB, attempt `runs/T003/a001`. T002 files were not edited.

## Checks

- `runs/T002/a003/SHA256SUMS.txt` sha256 `e68cfb1ef21a5754e7cc703de365d05de1bce2d5ca82575009be5edc61ebedad` equals E000048; 42/42 entries verify.
- Source hashes match E000048: tex `7ecdd895...`, protocol.json `8ff111ff...`, substrates.py `ff93ec80...`, material.py `7b70013d...`.
- T002 prereg sha256 `6b4c03cf580c03bb739d4ccdbabda3ff5fe92adfa26cbb046658ff3923e2fa56` and params sha256 `69ac133d44df2e57f0c7e8f6f974e4e01afb6fe5630d281decb8808a11b9d9c7` match E000036.
- Locked venv `runs/T002/a003/.venv/Scripts/python.exe`: Python 3.13.14, numpy 2.3.5, scipy 1.17.0. Author `atomlab` resolves to `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/atomlab/`. Paths in `data/input_verification.json`.

## Erratum: Stage 1 summary attempt label

- File: `runs/T002/a003/data/stage1_summary.json` (and identical `logs/stage1_stdout.txt`), field `attempt`.
- Recorded: `"a001"`. Correct: `"a003"`.
- Evidence of actual a003 execution: `logs/stage1_exit.txt` is `EXIT=0`; `stage1_summary.json` environment executable is `...\runs\T002\a003\.venv\Scripts\python.exe`; `stage1_stdout.txt` has the same executable and same write time 2026-12-24 03:52:20 +0800.
- Cause: `runs/T002/a003/src/stage1_compare.py` line 128 hard-codes `attempt="a001"` in the summary dict; copied from earlier attempts and not updated.
- a001 data has no Stage 1 summary/CSV (Stage 1 exited 2 with IndexError; traceback in `runs/T002/a001/logs/stage1_exception.txt`). a002 summary also says `a001` while its executable points to a002, same copying defect.
- Impact: metadata only. Stage 1 numbers and gates came from the a003 run; `release_summary.json` records `attempt: a003`. No numeric, pass/fail or conclusion change.
- Related: E000032 (same mislabel in T001 a002), E000048 (T002 handoff), E000049 (Reviewer review requesting an appended erratum).
- Handling: T002 untouched; this erratum plus a T003 ledger CORRECTION referencing E000048 and E000049.
