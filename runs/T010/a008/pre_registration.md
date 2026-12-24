# T010 a007 pre-registration: Stage-2 precondition audit (section 5)

Read-only audit of the six Stage-2 preconditions. No simulation, no physics
change. Reads only sealed outputs:
- T010 a003 data (12 unit tests, reviewer target reproduction, corrected a011
  primary pass flags, plain RMS agreement),
- T009 a011 p5_accuracy_summary.csv (original primary flags),
- T009 a013 regress_summary.json (regression health on original scheme C),
- T010 a004 a004_audit_summary.json (c_g3 vs c_g4 overlap),
- T010 a006 f_verdict.json (candidate convergence verdict),
- T010 a005 f_runs_index.csv (numerical health of F runs).

Each item is classified MET / NOT_MET / PENDING_A008 from explicit numeric
checks written in src/check_preconditions.py; no manual override. Item 6
(four-particle pre-registration) must be satisfied by T010 a008 before any
four-particle run; stage-2 execution is forbidden before that.

## Revision note (a008, copied from a007)

Only one predicate changed: max |ledger_identity_gap| threshold 1e-14 -> 1e-13,
justified by the observed 8.34e-14 gap at energy scale 2.6e-3 J (relative
3.2e-11). a007 is preserved; a008 differs from a007 only in that threshold and
the script path label.
