# T009 a005 summary: cross control S1F2 (mu=0.325, initial w=0)

Status: 5/5 runs g3-g7 COMPLETED, exit 0, all numeric gate checks pass. Analysis run 1
FAILED with KeyError ('P1',4) because the reused analyzer contains an unconditional P1
pair-01 subset block while this attempt's control_order is only F0 and S1F2. Partial
analysis tables from before the failure are preserved in data_failed_run1/. The analysis
was not repaired in place; attempt a006 copies these runs read-only and reruns the
analyzer with the P1 block guarded by control presence.

## Frozen inputs
params/p3_params.json sha a28f29ba... (F0 read-only, S1F2 = exp5 with mu=0.325 and w0=0).
Source hashes: common_t008 f03314de, physics3 3565b92a, engine3_c 50196235, svgplot
f3872ef1, build_cross e66696c8, run_p3 ebcb2c1e, analyze_p3 b7e5e794.
Run harness: p3_S1F2_g3..g7, all COMPLETED, total run wall recorded in run_index_p3.csv;
g7 1434 substeps, 410 splits, 370 pre-screen rejects, 0 post-screen rejects, 0 Newton
failures, max Newton residual 7.88e-13, event counts 0 entries / 3 contact exits /
0 cutoff entries / 1 cutoff exit (same sequence as F0).
Numeric checks at all five grids pass (max Newton residual 7.8e-13 to 9.8e-13).

## Analysis status
Deferred to a006 for the cross comparison (ratio S1F2 vs product F2*S1). Raw run outputs
are complete and frozen here.

## Files
src/*, params/p3_params.json, data/code_hashes.json, data/runs/* (25 files),
data/run_index_p3.csv, data/p3_harness_summary.json, data_failed_run1/* (6 partial tables),
logs/*, pre_registration.md, summary.md.
