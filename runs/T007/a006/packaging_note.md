# T007 a006 Packaging Note

Scope: Final deliverable packaging directory only. This directory contains **NO new physics experiments, NO solver runs, and NO new numerical experiments of any kind**. Its creation was planned in ledger PLAN E000223 after `runs/T007/a005` was permanently sealed (ledger OBS E000222).

Contents:
- `handoff.md`: English final handoff with the exact 8 required sections (`Question`, `Source`, `Method`, `Expected vs observed`, `First discrepancy`, `Reproduce`, `Evidence`, `Question for Omar`).
- `manifest_verification.json`: in-memory read-only verification record of all sealed manifests (`runs/T007/a001`, `a002`, `a003`, `a004`, `a005`, and `runs/T006/a005`), unchanged sha256 hashes of manuscript `Atomic_Robot_Mechanism_Discovery.tex`, author `material.py`, T006 `dg_solver.py`, `cases.json`, `t006_params.json`, and provenance sha256 of every copied table below.
- `tables/`: 22 byte-identical copies (`shutil.copyfile`, sha256 equality asserted against source files in sealed directories) of the key result tables and frozen parameter/pre-registration files from `a001`, `a002`, `a004` and `a005`. The sealed originals were only read; none were modified.
- `SHA256SUMS.txt`: generated LAST (excluding itself), verified in memory by Python `hashlib` exact file-set match and `sha256sum -c` via `subprocess.run(..., capture_output=True)` with zero writes afterwards.

Note on T006 `runs/T006/a005` manifest verification: all 209 files listed in T006's `SHA256SUMS.txt` match their hashes and `sha256sum -c` passes 209/209 (manifest sha256 `0857e25e79a78763290e8265a6052f25b310088da66a492db0bae00a8f36ebcd`). Disk also contains 3 unlisted T006-era build self-log files (`logs/build_manifest_exit.txt`, `logs/build_manifest_stderr.txt`, `logs/build_manifest_stdout.txt`, mtime `2026-12-24T09:13:03-09:13:04Z`, from T006's own manifest build). They were left untouched by T007.

Governance (ledger E000190): Philip and GPT are the first-author decision makers. Omar is an advisor/reviewer only; the section `Question for Omar` contains advisory technical questions, not approval requests. All T007 deliverables and ledger bodies are in English ASCII (workspace root referred to as `<REPO_ROOT>` to keep ASCII purity because its filesystem path contains non-ASCII characters). Communication with Philip in chat is in plain Chinese.
