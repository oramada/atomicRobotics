# T010 a011 summary: Layer-2 production runs (31/31 COMPLETED)

Pre-registration: sha256 3b8f11bd2bf9aa309b9234f8f5fb80b1b696139c75237afd05d9d1a0bdeb9279.
Harness: src/run_layer2.py sha256 7475e4dfc31426ad816d5f85aca8c4db07910cc6512483dcf94008b84e25d98c.
Solver: physicsN f25932a6..., engineN 51a020ec..., params4p 01e57338... (same as a010).
Result: L2_PRECHECK_OK; L2_DONE runs 31 completed 31 harness_wall 122.3 s; EXIT 0.
Q5 initial slip |wt| p0-01 0.27523, p0-02 0.08831, p0-03 0.26195 m/s
(all > 1e-3); Q1 and Q4_S0 initial pair q = 0.96 for all six pairs.

Global extrema over the 31 runs: max Newton scaled residual 9.68e-13;
min pair distance 0.04699 m (> 1.4h = 0.035); max |z| 0.05265 (< 1);
max |ledger identity gap| 1.05e-14; all statuses COMPLETED; no terminal
faults; max simultaneous contact pairs = 6 in every N=4 run (1 for N=2,
3 for N=3); every N=4 run shows 6 contact exits and 0 cutoff crossings.

Run table (run_id | N | grid | substeps | solve calls | Newton iters all |
max simultaneous contacts | wall s):
| l2_Q1_g1 | 4 | 1 | 39 | 49 | 95 | 6 | 1.66 |
| l2_Q1_g2 | 4 | 2 | 66 | 76 | 159 | 6 | 2.68 |
| l2_Q1_g3 | 4 | 3 | 121 | 131 | 263 | 6 | 4.58 |
| l2_Q2_g1 | 4 | 1 | 51 | 71 | 202 | 6 | 3.94 |
| l2_Q2_g2 | 4 | 2 | 80 | 100 | 261 | 6 | 5.49 |
| l2_Q2_g3 | 4 | 3 | 139 | 159 | 392 | 6 | 7.42 |
| l2_Q3_g1 | 4 | 1 | 37 | 47 | 95 | 6 | 1.81 |
| l2_Q3_g2 | 4 | 2 | 64 | 74 | 160 | 6 | 3.14 |
| l2_Q3_g3 | 4 | 3 | 118 | 128 | 257 | 6 | 5.44 |
| l2_Q4_S0_g1 | 4 | 1 | 37 | 47 | 90 | 6 | 1.76 |
| l2_Q4_S0_g2 | 4 | 2 | 64 | 74 | 151 | 6 | 3.04 |
| l2_Q4_S0_g3 | 4 | 3 | 118 | 128 | 258 | 6 | 5.11 |
| l2_Q4_S1_g1 | 4 | 1 | 37 | 47 | 95 | 6 | 1.83 |
| l2_Q4_S1_g2 | 4 | 2 | 64 | 74 | 160 | 6 | 2.95 |
| l2_Q4_S1_g3 | 4 | 3 | 118 | 128 | 257 | 6 | 4.88 |
| l2_Q4_D0_g1 | 4 | 1 | 54 | 81 | 158 | 6 | 2.90 |
| l2_Q4_D0_g2 | 4 | 2 | 83 | 112 | 225 | 6 | 4.35 |
| l2_Q4_D0_g3 | 4 | 3 | 137 | 167 | 348 | 6 | 6.62 |
| l2_Q4_D1_g1 | 4 | 1 | 54 | 81 | 154 | 6 | 3.25 |
| l2_Q4_D1_g2 | 4 | 2 | 83 | 112 | 228 | 6 | 4.81 |
| l2_Q4_D1_g3 | 4 | 3 | 137 | 167 | 353 | 6 | 7.58 |
| l2_Q5_g1 | 4 | 1 | 73 | 119 | 319 | 6 | 6.97 |
| l2_Q5_g2 | 4 | 2 | 105 | 156 | 361 | 6 | 7.28 |
| l2_Q5_g3 | 4 | 3 | 163 | 218 | 440 | 6 | 7.65 |
| l2_Q1_translate_g2 | 4 | 2 | 66 | 76 | 166 | 6 | 2.83 |
| l2_Q1_rotate_g2 | 4 | 2 | 66 | 76 | 157 | 6 | 2.56 |
| l2_Q1_mirror_g2 | 4 | 2 | 66 | 76 | 159 | 6 | 2.67 |
| l2_Q1_perm_fwd_g2 | 4 | 2 | 66 | 76 | 158 | 6 | 2.63 |
| l2_Q1_perm_rev_g2 | 4 | 2 | 66 | 76 | 157 | 6 | 2.54 |
| l2_COST_N2_g2 | 2 | 2 | 57 | 67 | 107 | 1 | 0.24 |
| l2_COST_N3_g2 | 3 | 2 | 54 | 64 | 122 | 3 | 0.84 |

Outputs: 279 engine files in data/runs/ (9 per run), data/l2_runs_index.csv,
data/l2_prechecks.csv. Gates and metrics are evaluated read-only in a012.
