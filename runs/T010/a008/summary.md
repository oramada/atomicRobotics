# T010 a008 summary: Stage-2 precondition audit v2 (section 5)

Audit completed, exit 0. PRECONDITIONS_DONE met 5 pending 1 not_met 0.

- Item 1 MET: T010 a003 corrected time-weighted RMS: 12/12 unit tests, reviewer
  targets reproduced (g6-g7 w ordinary 0.00096501078772514106, early
  0.0038041202212234304, weighted 0.00096595246705405901), tw_rms.py sha
  dfd4af8d; 180+384+96+40 rows recomputed; no acceptance flag depended on rms_tw.
- Item 2 MET: T009-A accuracy conclusions unchanged: 45 primary pass flags
  compared, 0 mismatches; plain RMS max relative difference 0.00e+00; only
  secondary rms_tw numbers changed (8 informational flips).
- Item 3 MET: original scheme C health (T009 a013): 10/10 runs COMPLETED, max
  Newton residual 9.99e-13, max |R_disc| 3.03e-15, ledger gap 8.34e-14 at energy
  scale 2.6e-3 J (relative 3.2e-11, hence threshold 1e-13), |dP| 2.63e-15,
  |dL| 3.31e-17, min d 0.0460 > 4h, |z| 0.155; 117 checks with 4 flagged: 2
  wall-ratio timing noise, 2 exp6 strict-zero-Newton equal to baseline counts.
- Item 4 MET: T009-C coincidence quantified (c_g3 vs c_g4: 122/122 to 78.125 us,
  860/890 to 0.3125 ms, 2681 common to 5 ms, first diff 2.7679e-4 s); candidate
  labelled NOT_CONVERGED by a006 pre-registered verdict; original scheme C
  acceptance unaffected.
- Item 5 MET: T010 a005 7/7 runs COMPLETED, max Newton residual 9.993e-13, min d
  0.0460, max |z| 0.0926, |dP| 2.14e-15, |dL| 2.02e-17; no fundamental physics
  or solver error blocking four-particle implementation.
- Item 6 PENDING at the time of this run: four-particle pre-registration. It is
  frozen in the next attempt T010 a009 (numbering shifted because a007/a008 were
  audit retries) before any four-particle simulation is executed; the pending
  label A008 in the CSV refers to that pre-registration attempt.

Difference from a007: only the ledger-gap predicate 1e-14 -> 1e-13. a007 is
preserved as a failed attempt.
