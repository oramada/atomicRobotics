# T008 Errata Appendix for Sealed T007 Results

Reference: ledger event E000232 (GPT T007 review, 2026-12-24). This appendix is created in a fresh T008 directory. No file in runs/T007/a001..a006, runs/T006/a005, the manuscript or author code is modified.

## 1. Contact event counting in T007 B/C drive_near runs

Correction to the T007 handoff wording that described "18 crossings" without separating directions. For all six completed Scheme B and Scheme C drive_near runs (grids g1, g2, g3 for each scheme), the accepted-trajectory q=1 contact event counts are:

- entries: 9 (crossing from q >= 1 into q < 1),
- exits: 9 (crossing from q < 1 into q >= 1),
- total crossings: 18.

An earlier phrase "18 entries" is wrong; the correct statement is 9 entries plus 9 exits, 18 total crossings. T008 event records store pair id, direction and separate entry/exit/total counts.

## 2. max_nf_depth_attempted reporting defect in T007

In runs/T007/a004/src/engine_abc.py, stats["max_nf_depth_attempted"] is initialized to 0 and is never updated. The value 0 stored in T007 summaries therefore does not mean zero attempted Newton-bisection depth.

Corrected T007 reporting from the sealed T007 accepted substep tables (runs/T007/a005 analyses and review E000232) and from the T007 bisection logic:

- Newton-failure candidates occurred at nf_depth = 0 (failed parent candidates).
- Each Newton failure was resolved by one bisection, so every accepted child substep after recovery has nf_depth = 1.
- Max attempted Newton-bisection depth in T007 B/C drive_near runs is therefore 1 (not 0); max accepted depth is 1; maximum depth of a failed candidate is 0.
- Actual Newton-failure bisection splits: 6 in Scheme B (2,3,1 per grid) and 5 in Scheme C (1,1,3 per grid); the 16-extra-bisection cap was never reached.

The T008 three-particle engine updates max_nf_depth_attempted at every interval entry and stores max attempted depth, max accepted depth, max failed-candidate depth, and the number of Newton bisection splits separately. A regression test checks these counters on a controlled synthetic failure. T007 historical summaries are not edited; their stored 0 for this field must be read with this erratum.

## 3. Wording correction on root existence

Statements in T007 (sealed a001 and a006 handoff) that at the original step length k "no self-consistent discrete solution exists" are corrected to:

"Within the executed fixed-branch solves and finite initial-guess searches, no self-consistent discrete solution was found. This finite search does not rule out the existence of another root; a mathematical non-existence statement would require a rigorous proof that was not supplied."

The T007 observed evidence is unchanged: the unmodified solver stalled with linesearch_failed at all three drive_near cases; fixed-branch diagnostics found no self-consistent root at k for dt1 and dt3 and one reachable valid ON root at the dt2 failing candidate with non-default seeds; one local halving converged in all three cases. T006 and T007 verdicts are unchanged: drive_near Scheme A still FAILED, Scheme B and C still complete 12/12, drive_far -1e-8 gate still FAILED, and T006 all_pass remains False.
