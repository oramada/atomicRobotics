# T009 a007 pre-registration: cross-control analysis retry (analysis-only)

Task T009 attempt a007. Same as a006 except two guards in analyze_p3.py: the P1 pair-01
subset computation runs only if P1 is in control_order, and its CSV write uses a fixed
field list instead of indexing sub_rows[0]. No numerical run. 45 S1F2 run files are copied
byte-identically from a005 (manifest def59224...) with input_hashes.json. All other code,
params, tolerances identical to a005/a006.
