# T004 a002 language-compliance errata

Status: READY_FOR_REVIEW (unchanged from E000099). This attempt adds documentation errata only. No experiment was rerun, no parameter or gate was changed, and no numeric result or conclusion was altered.

## What was found

An audit of `runs/T004/a001` for compliance with the English-attachment rule found:

- `runs/T004/a001/pre_registration.md`: 5057 non-ASCII bytes; content authored in Chinese. sha256 `6e43876c82b5b9acd3a528e553007f64f2f49dfb8a988abd4b684d8a36c6eb2e`.
- `runs/T004/a001/data/source_audit.md`: 8509 non-ASCII bytes; content authored in Chinese. sha256 `19bcd9a7a430d99e9d04a64037ecc46a8b887d25dec4300a5c42d0e5a6a7d8ca`.
- `runs/T004/a001/handoff.md`: 0 non-ASCII bytes; already English. sha256 `59c86a0c4e22ac3725a58eb22e6218907d3d43007235be41620b31391fda29b1`.
- `LEDGER.md` T004 events E000088-E000099: no non-ASCII characters; English as required.
- Source files under `runs/T004/a001/src/`: ASCII only.
- Raw log files `runs/T004/a001/logs/test_local_drive_stderr.txt` and `logs/test_local_drive_v1_failed_stderr.txt` contain 27 non-ASCII bytes each. These bytes are the Windows workspace path with a non-ASCII directory segment `E:\...\<non-ASCII>\...` inside the Python traceback of the preserved failed test run; they are raw captured output, not authored research prose, and the failed run is intentionally preserved unmodified.

## What was done

- Old attempt `runs/T004/a001` was not modified; both Chinese attachments and the manifest remain byte-identical.
- Added faithful English translations only, as new files in this attempt:
  - `attachments/pre_registration_en.md` sha256 `6b66dee8c865ce31a5727d72db89fb83177a4502c4744519973e26dc81f2024b`
  - `attachments/source_audit_en.md` sha256 `7d338311f2c1df0a0478d1f55a196bc6081929ff568dc39a96ffcc5211adcde7`
- No code, data, parameters, gates, trajectory files, summary values, or handoff conclusions were changed. The preregistered thresholds and all passes reported in E000092/E000093/E000096/E000098/E000099 stand unchanged.

## Reproduction check

Run from `runs/T004`:

`sha256sum a001/pre_registration.md a001/data/source_audit.md a002/attachments/pre_registration_en.md a002/attachments/source_audit_en.md`

The first two hashes must equal the original values listed above; the latter two must equal the translation hashes listed above.

## Scope limit

This attempt does not reopen T004's scientific scope, does not repair raw log paths, and does not enter a new task. For future tasks, authored research attachments should be written in English from the start; Chinese remains for communication with Philip.
