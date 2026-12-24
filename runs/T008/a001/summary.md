# T008 a001 Summary - T007 Errata Appendix

This directory contains only the English errata appendix `errata_t007.md` citing ledger E000232. No numerical experiment was run. No T006 or T007 file was modified.

Corrections recorded:
1. T007 B/C completed drive_near grids have 9 contact entries, 9 exits, 18 total crossings (not 18 entries).
2. T007 `max_nf_depth_attempted` was initialized but never updated; corrected values for those runs are max attempted depth 1, max accepted depth 1, failed parent candidates at depth 0, Newton bisection splits 6 (B) and 5 (C). T008 engine updates the counter on every interval entry and adds a regression test.
3. "No self-consistent solution exists at the original step" is corrected to "no self-consistent solution was found within executed fixed-branch solves and finite initial-guess searches"; nonexistence is not claimed without proof.
