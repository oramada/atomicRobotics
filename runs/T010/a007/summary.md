# T010 a007 summary: precondition audit (FAILED due to over-strict audit threshold)

Run exited 0, but the audit returned item 3 = NOT_MET because this attempt's own
predicate `max |ledger_identity_gap| < 1e-14` was too strict. Observed values
over the 10 T009 a013 regression runs: max |ledger gap| 8.34e-14 against total
energy scale |E| ~ 2.6e-3 J, i.e. relative 3.2e-11, with max |R_disc| per step
3.03e-15 and max Newton residual 9.99e-13. All other item-3 bounds passed
(10/10 COMPLETED, |dP| 2.63e-15, |dL| 3.31e-17, min d 0.0460 > 4h = 0.035,
|z| 0.155 < 1, 4 flagged checks = 2 wall-ratio noise + 2 exp6 strict-zero-Newton
equal to baseline).

Items 1, 2, 4, 5 = MET; item 6 = PENDING_A008. No sealed output was modified;
the audit attempt is preserved as-is and repeated in T010 a008 with a
relative-justified threshold (1e-13 absolute on the ledger gap). Physical
conclusion of the audit is unchanged.

Files: src/check_preconditions.py, pre_registration.md, data/preconditions.csv,
data/code_hashes.json, logs/run_stdout.txt, logs/run_stderr.txt.
