# T009 a006 pre-registration: cross-control analysis retry (copies a005 runs read-only)

Task T009, attempt a006. Purpose: rerun the a005 cross-control analysis without the
KeyError on the P1-only subset block. No new numerical trajectory is run here. The five
S1F2 runs g3-g7 and run_index_p3.csv are copied byte-identically from sealed a005
(manifest def59224...) into data/runs and data/; input_hashes.json records each copied
file hash. Only analyze_p3.py changed: the P1 pair-01 subset block is guarded by
"if 'P1' in order:". All other code, params and tolerances are identical to a005/a004.

Inputs: a005 data/runs/p3_S1F2_g3..g7 (9 files each), a005 params p3_params.json
(a28f29ba...), a002 F0 g3-g7 read-only, T008 gates_layer2.json read-only.
Outputs: same tables as a004 analyzer plus summary.json and two SVG figures.
