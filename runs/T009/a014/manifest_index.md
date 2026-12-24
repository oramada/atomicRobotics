# T009 attempt manifest index

All paths are runs/T009/<attempt>/SHA256SUMS.txt. Each manifest was generated
over all files in the attempt except the manifest itself and verified with
sha256sum -c. Attempts are read-only after sealing.

| attempt | manifest sha256 | files | status / content |
|---|---|---|---|
| a001 | 29cf28ee14655d387d3d9a2b92ec86c921df8ed2dfe0671b8d5e0ce0b1fececd | 2 | sealed: T008 exp6 signed-work errata |
| a002 | 60e75abd5ab7ea061e1dae6b169884954daf41812447ff27608e743a8dca5ed3 | 72 | sealed: Part 1 g3-g7 reference PASS |
| a003 | 1f422873a56765a41f0ebaf974e6459db4756ed8a19568a483e60296de2b3760 | 40 | sealed: Part 2 early-phase analysis |
| a004 | 423b073b15362c9d810267b11819eeed48208333b2d0c58eae0753be87dc4eae | 360 | sealed: Part 3 controls (analysis run1 FAIL preserved) |
| a005 | def59224b5d9254d53f69bb58ed12d7cd6023e8bdf3be51ce6a6ee0593b54b29 | 77 | sealed: S1F2 runs, analysis run1 FAIL preserved |
| a006 | 7f61c72e321a2e83b81ed5181528a101e1bac5bddc9b5139aefc8292b11e8e5a | 74 | sealed: S1F2 analysis retry FAIL preserved |
| a007 | fb7afc9075963b06db1ef1b3831439beae87f9b3fc47222d65d4bc0a0e149e9e | 78 | sealed: S1F2 cross analysis PASS |
| a008 | c72ac2bd34b1ab378b34245cfb1bea7a95c77a3d7fb2285de239afea8b75befd | 22 | sealed: Part 4 control-formula audit |
| a009 | 74d9b42225a57604acc66b5e90518902f9182ee8c090df3972390210436ef5ee | 19 | sealed: Part 5 code freeze, run1 FAIL preserved |
| a010 | ff10f8354a0e6c277d78a7f3b5d57f2d8561843f2e9d3b5489d5849a0c2cd1b4 | 70 | sealed: Part 5 B/C harness all COMPLETED |
| a011 | 02d27e24aa52fac22c31db1d1d630d6e5366cc66c636be7a960175cf583807aa | 26 | sealed: Part 5/9 accuracy and cost analysis |
| a012 | 4bdac96b8a97ac840d342221f58b2735afa4f390d5d36cd9ba80d8189bb999c7 | 113 | sealed: Part 10 regression harness (10 runs COMPLETED) |
| a013 | 2fdefc60c8f5af16828a151963d199aae12cae1f9b3bd8f5b3087c8dc0be27e9 | 27 | sealed: Part 10 regression analysis (117 checks, 4 flagged) |
| a014 | see ledger OBS after generation | 3 | final handoff: handoff.md, summary.md, manifest_index.md |

Flagged regression checks in a013: strict zero Newton failures on exp6
candidate g2 (10) and g3 (6) equal to baseline (pre-existing); wall ratio
3.224 on exp4 and 3.065 on exp1 exceed the pre-registered 3.0 flag, while
substep ratios (1.749 and 1.454) stay below 2.0.
