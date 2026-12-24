# T009 a002 - Part 1 high-precision reference (exp5 grids 3-7)

## Status

- Part 1 PASS: T008 exp5 g3/g4 reproduced exactly, g5-g7 completed, all numeric gates
  passed, and grid 7 accepted as provisional numerical reference by the preregistered
  rule applied to BOTH historical 17-point and dense natural-common-time tables.
- Frozen code hash `data/code_hashes.json` sha256
  `89d3b77b69bfb75d8bea49767e8d91bc48301e81579dad9f223179487a0eda3c`.
- Scheme-C engine, physics, case, T008 numeric gates and all thresholds unchanged.
- Ledger: E000300 PLAN, E000301 freeze OBS, E000302 run PLAN, E000303 run OBS,
  E000304 analysis OBS.

## Runs (nominal cells 64/128/256/512/1024; substeps and splits below)

| run | grid | k_max | cells | substeps | splits | wall s |
|---|---:|---:|---:|---:|---:|---:|
| p1_exp5_g3 | 3 | 7.8125e-5 | 64 | 125 | 61 | 2.276 |
| p1_exp5_g4 | 4 | 3.90625e-5 | 128 | 213 | 85 | 4.163 |
| p1_exp5_g5 | 5 | 1.953125e-5 | 256 | 388 | 132 | 7.880 |
| p1_exp5_g6 | 6 | 9.765625e-6 | 512 | 737 | 225 | 10.094 |
| p1_exp5_g7 | 7 | 4.8828125e-6 | 1024 | 1434 | 410 | 19.476 |

All COMPLETED; 0 Newton failures; events identical across grids (0 contact entries,
3 contact exits, 0 cutoff entries, 1 cutoff exit). Numeric gates: max Newton residual
9.99e-13 (<=1e-12), per-step normalized energy residual <=4.95e-15, cumulative
<=1.44e-13 (<=1e-10), max k*omega 0.0475 at g3 down to 0.00297 at g7 (limits 0.05 to
0.003125), max k*lambda 0.00423 down to 0.000265, |z|max 0.0926, min pair distance
0.045991 (core fault 0.035), momentum/angular relative drift <=5.7e-12/2.4e-12
(limit 1e-6).

## Reproduction of T008

- g3 vs T008 a005 and g4 vs T008 a008 diagnostic g4: x/v/w/z max difference 0.0,
  identical n_substeps, n_splits and event counts.
- Historical 17-point D12 and D23 for all four fields match T008 a008
  `convergence.csv` with abs difference 0.0.

## Convergence (adjacent RMS; historical 17-point table)

| pair | x | v | w | z | w ratio | w order |
|---|---:|---:|---:|---:|---:|---:|
| 12 | 4.029e-6 | 5.104e-3 | 4.881e-1 | 6.616e-5 | - | - |
| 23 | 8.347e-7 | 4.006e-3 | 3.685e-1 | 6.944e-6 | 0.755 | 0.41 |
| 34 | 1.400e-7 | 6.331e-4 | 6.629e-2 | 1.306e-6 | 0.180 | 2.47 |
| 45 | 5.389e-8 | 3.565e-5 | 3.201e-3 | 6.908e-7 | 0.0483 | 4.37 |
| 56 | 8.218e-9 | 1.737e-6 | 6.742e-5 | 8.666e-8 | 0.0211 | 5.57 |
| 67 | 3.457e-9 | 8.736e-7 | 1.820e-5 | 6.648e-8 | 0.270 | 1.89 |

Dense natural-common-time table (sample counts 17/33/65/129/257/513):

| pair | x | v | w | z | w ratio |
|---|---:|---:|---:|---:|---:|
| 12 | 4.029e-6 | 5.104e-3 | 4.881e-1 | 6.616e-5 | - |
| 23 | 8.316e-7 | 4.377e-3 | 4.009e-1 | 7.000e-6 | 0.821 |
| 34 | 1.421e-7 | 9.433e-4 | 9.784e-2 | 1.324e-6 | 0.244 |
| 45 | 5.454e-8 | 2.934e-4 | 2.942e-2 | 6.986e-7 | 0.301 |
| 56 | 8.343e-9 | 4.194e-5 | 4.147e-3 | 8.816e-8 | 0.141 |
| 67 | 3.502e-9 | 9.476e-6 | 9.650e-4 | 6.721e-8 | 0.233 |

Acceptance rule: for each field D56 and D67 <= original tolerance (x 1e-5, v 1e-3,
w 1e-2, z 1e-5) and decreasing trend from D45; both tables pass. Provisional reference:
g7 (k=4.8828125e-6). Final w difference D67 is ~1.8e-5 (historical) / 9.65e-4 (dense),
far below 1e-2; v D67 8.7e-7 / 9.5e-6 below 1e-3.

## Key observations

- Convergence is non-monotone in observed order: w order is 0.41 (23), 2.47 (34),
  4.37 (45), 5.57 (56), 1.89 (67). The slow stage is g1-g3, then very fast decay, then
  slower again at g6-g7.
- With dense natural sampling, the worst differences move to very early times: D34 max
  |dw| 1.085 at t=7.8125e-5, D45 max |dw| 0.462 at 3.90625e-5, D56 max 0.133 at
  3.90625e-5, D67 max 0.038 at 2.9296875e-5. All are before the first original T008
  sample t=3.125e-4.
- At g7 grid the absolute residuals of the numerical gates remain at roundoff level,
  i.e. energy ledger success does not by itself explain trajectory convergence.

## Files

`data/runs/p1_exp5_g{3..7}_*`, `data/run_index_p1.csv`, `data/p1_harness_summary.json`,
`data/reproduction_check.csv`, `data/convergence_historical.csv`,
`data/convergence_dense.csv`, `data/series_diffs.csv`,
`data/historical_d12_d23_reproduction.csv`, `data/run_checks_p1.csv`,
`data/p1_summary.json`, `logs/`, `code_snapshot/`.
