# T008 a006 - corrected Layer 2 analysis of frozen a005 runs (FAILED attempt at startup)

## Status

- Frozen analyzer (`src/analyze_layer2.py`, sha256 `314468111dea...`) failed at
  startup with FileNotFoundError: it tried to open `data/run_index.csv` under
  the a006 attempt root, but the run index lives in the read-only a005 attempt
  (`runs/T008/a005/data/run_index.csv`).
- No analysis output files were produced and no diagnostic trajectory was run.
- Before the failed analyzer start, a005 manifest integrity was rechecked
  read-only from a006: `sha256sum -c SHA256SUMS.txt` exit 0, 377/377 OK
  (`logs/a005_integrity_check.txt`).
- `logs/analyze_stdout.txt` is empty; `logs/analyze_stderr.txt` contains the
  traceback; `logs/analyze_exit.txt` records exit code 1.
- Code freeze and params: `data/code_hashes.json` sha256
  `3f19da3009dffa45aca4164450b54c95f87f55647a24e241717c4330497544f4`;
  `params/experiment_params.json` and `params/gates_layer2.json` are byte-identical
  copies of a005 frozen params (same hashes as recorded in pre_registration.md).

## Disposition

- This attempt is preserved as a failed attempt. No frozen file is modified.
- Next attempt will copy the same corrected analyzer with the single fix that
  `run_index.csv` is read from the a005 raw-data directory, then run the
  corrected analysis and the post-hoc exp5 grid4 diagnostic.
- Ledger references: E000261 (PLAN), E000262 (freeze OBS).
