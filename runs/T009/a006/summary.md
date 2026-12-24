# T009 a006 summary: cross analysis retry attempt 1 (FAILED analysis)

Task T009 attempt a006: analysis-only retry of a005 S1F2 cross using copied a005 runs.
All 45 input run files verified byte-identical to a005 (input_hashes.json).
Analysis run 1 failed with IndexError at write_csv_x for the P1 pair-01 subset table:
after guarding the subset computation with "if 'P1' in order", the write still indexed
sub_rows[0]. Partial tables written before the failure are preserved in
data_failed_run1/ (run_checks, coverage, coverage_meta, convergence_long,
convergence_summary, early_compare). Frozen files unchanged. A new attempt a007 copies
runs read-only and guards both computation and CSV write.
Files: pre_registration.md, src/*, params/*, code_snapshot/*, data/code_hashes.json,
data/input_hashes.json, data/runs/* (45), data/run_index_p3.csv, data_failed_run1/*,
logs/analyze_run1_*.txt, summary.md.
