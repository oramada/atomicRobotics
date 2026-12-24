# T008 a007 - corrected Layer 2 analysis of frozen a005 runs (FAILED at startup, path bug)

## Status

- Frozen analyzer (`src/analyze_layer2.py` sha256 `95905f6004a99208...`) failed
  at startup with FileNotFoundError for
  `runs/T008/a005/data/runs/run_index.csv`. The intended file is
  `runs/T008/a005/data/run_index.csv` (RAW_ROOT was set to `a005/data/runs`,
  so the index is in its parent directory).
- No analysis outputs and no diagnostic outputs were produced.
- Read-only integrity check of a005 passed 377/377
  (`logs/a005_integrity_check.txt`, rc 0).
- Code freeze: `data/code_hashes.json` sha256
  `ee6163c7b28a39efda2a2d7936a9272151c7917c942515dffe6d7226bd61b600`.
- Logs: `logs/analyze_stdout.txt` empty, `logs/analyze_stderr.txt` traceback.

## Disposition

- Preserve a007 as failed attempt; no frozen file modified.
- Next attempt will use the same corrected analyzer with the single fix
  `run_index.csv = RAW_ROOT.parent / "run_index.csv"`, after a pre-freeze path
  and import check. Gates unchanged.
