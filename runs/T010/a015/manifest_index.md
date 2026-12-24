# T010 attempt manifest index

All paths are runs/T010/<attempt>/SHA256SUMS.txt. Each manifest was generated
over all files in the attempt except the manifest itself and verified with
sha256sum -c. Attempts are read-only after sealing.

| attempt | manifest sha256 | files | status / content |
|---|---|---|---|
| a001 | 830a413bcfd8772e197abba078abe85233e8d7ad7f49368bc37f1cf38feef465 | 16 | sealed FAIL: corrected TW RMS run1 unit-test expectation wrong |
| a002 | 5b30011b2b6a3e05784f1c4b2bac58f4c0f8716e4cfe4e0b193a8d0c44c0d3f2 | 31 | sealed FAIL: same analysis run1 NameError at summary JSON |
| a003 | ba258483e6d2d5df1d57696c67935c7dc71b55c2be4eb25cd5acf1f8388e5301 | 33 | sealed PASS: corrected TW RMS analysis COMPLETED |
| a004 | c19d4f17e28c23cdab7a8b42c3dde54862436f7fbb2acb268a1be97fc75ed72b | 23 | sealed PASS: actual accepted time-grid audit |
| a005 | ec2c10c692a51d132de8fee703bbdeeb13cb4c23a7d38926788d6a9f8d4441f1 | 85 | sealed PASS: friction-limit runs 7/7 COMPLETED |
| a006 | b541fa10e502676804d7e6be8052383e24d71aa52646c518c32a18d187b020c0 | 33 | sealed PASS: F-family analysis, verdict NOT_CONVERGED |
| a007 | 2a768fff54c21abaa30ed89a54839c91f389710bc8376b5e3949a276f89cd533 | 11 | sealed FAIL: precondition audit v1 predicate too strict |
| a008 | a5cae763330b8ae628ebe07a449370df57de311969e27d58879f3e2fff0722bb | 11 | sealed PASS: precondition audit v2, met 5 pending 1 |
| a009 | 7618792d5d2c2c56730aca7f9eea19f4ff6ecae481e9d6a7b7a96fabb3408772 | 50 | sealed FAIL: Stage-2 pre-registration frozen; Layer-1 harness 4/300 test typos |
| a010 | 7ccda1386c253889cf99dbe660c6023c21b01f02c20c8713995dce8cc9fec4b0 | 50 | sealed PASS: Layer-1 v2 300/300 checks |
| a011 | 50a577d2ddb5960a618a75c9caba4d709ea039e661b8d4742dbfc88b956f44b0 | 312 | sealed PASS: Layer-2 production 31/31 runs COMPLETED |
| a012 | 5042e6d93b500349f53370aa74c77a1dc18e1bfe73856092cc20af8815ad04d7 | 31 | sealed FAIL: gate evaluation harness KeyError and mirror transform bug |
| a013 | bf2402dec4e59095131920ca9cb8c4cc4f711fb5d07109a80fd5674b162e7866 | 42 | sealed PASS: gate evaluation v2, 264 PASS / 22 FAIL / 14 INSUFFICIENT / 3 INFO |
| a014 | f4d1347682c48e1bafaf501fec890c72891ce5c737f7d2f02c5801c4256a7c4b | 286 | sealed PASS runs: Q4F + G4 extension 20/20 COMPLETED, analysis, 20 figures; A7 75 PASS / 6 FAIL retained |
| a015 | see ledger OBS after generation | 3 | final handoff: handoff.md, summary.md, manifest_index.md |

Flagged results retained in sealed attempts:
- a006 verdict NOT_CONVERGED for T009-C under true refinement (R_trend false).
- a013: A2 COST_N2 normalized gap 1.317e-10 vs 1e-10 (absolute 2.66e-15);
  A3 22 FAIL from false design premises (Q3/S1 W_drive < 0; S0/D0 not static
  at q=0.96); A5 8 rows / 14 entries INSUFFICIENT (Q2/Q5 early w, Q2 v G1-G2,
  Q5 v G1-G2, Q4_D0/D1 z G1-G2).
- a014: A5' 2 rows INSUFFICIENT (Q2 early w 2.293e-2, Q5 early w 2.487e-2 vs
  1e-2 at G3-G4); A7 6 FAIL from wrong signed prediction zS_minus_zD and
  rS_minus_rD (actual D > S at 5 ms for isolated particles).
- T008 all_layer2_pass remains False; original scheme C remains the formal
  method; no historical attempt or manuscript was modified.
