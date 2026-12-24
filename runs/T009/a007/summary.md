# T009 a007 summary: cross control S1F2 analysis (COMPLETED)

Status: analysis exit 0, stderr empty; P3_DONE runs_completed True numeric_pass True;
F0 dense D67 reproduced w 9.650108e-4 v 9.476168e-6; 45 input run files byte-identical
to sealed a005. Scheme C/gates/params unchanged from a004/a005.

## S1F2 (mu=0.325, w0=0) early S1 RMS and ratios vs F0
grid pair  field  early S1 RMS   dense RMS       S1 ratio   dense ratio
34         v      9.2377e-4      2.6162e-4       0.3056     0.2773
34         w      8.4876e-2      2.3896e-2       0.2724     0.2442
45         v      2.0365e-4      5.4707e-5       0.1837     0.1865
45         w      1.7126e-2      4.5258e-3       0.1539     0.1538
56         v      3.8363e-5      9.9783e-6       0.2354     0.2379
56         w      3.4636e-3      8.9184e-4       0.2149     0.2151
67         v      7.2119e-6      1.8988e-6       0.1938     0.2004
67         w      6.4529e-4      1.6432e-4       0.1696     0.1703
All four fields pass the convergence rule for both dense and 17-point tables.
Coverage: speed 1.811, max spin 8.695, D_contact_t 3.269e-6 J, D_contact_n 4.210e-7 J,
same event counts as F0 (3 contact exits, 1 cutoff exit).

## Interaction test (pre-declared)
ratio(S1F2/F0) vs product ratio(F2/F0)*ratio(S1/F0) for early S1 RMS:
45 v 0.1837 vs 0.0918 (factor 2.00); 45 w 0.1539 vs 0.0857 (1.80)
56 v 0.2354 vs 0.2623 (0.90); 56 w 0.2149 vs 0.2352 (0.91)
67 v 0.1938 vs 0.1878 (1.03); 67 w 0.1696 vs 0.1573 (1.08)
The effects are not strictly multiplicative: at the coarsest adjacent pair the observed
error is about 1.8-2.0x the product, at 56 it is 0.90-0.91x and at 67 within 3-8 percent.
This indicates a nonlinear friction-spin coupling through the slip vector; no factorized
"friction effect times spin effect" model is supported across grids.

## Files
src/*, params/p3_params.json, data/code_hashes.json, data/input_hashes.json,
data/runs/* (45), data/run_index_p3.csv, data/p3_run_checks.csv, data/p3_coverage.csv,
data/p3_coverage_meta.csv, data/p3_convergence_long.csv, data/p3_convergence_summary.csv,
data/p3_early_compare.csv, data/p3_p1_pair01_subset.csv (header only, no P1),
data/p3_summary.json, data/figures/*.svg, logs/*, pre_registration.md, summary.md.
