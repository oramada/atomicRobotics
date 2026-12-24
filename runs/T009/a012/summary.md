# T009 a012 Part 10 regression harness summary

Pre-registered in pre_registration.md; frozen code/params in
data/code_hashes.json. Ten runs, all COMPLETED, REGRESS_HARNESS_DONE rows 10,
exit 0, stderr empty, total wall about 8 min 45 s. Analysis is in a013.

| run | engine | case | grid | substeps | solve calls | wall s | max k*Lambda | Newton fail | max Newton resid |
|---|---|---|---|---|---|---|---|---|---|
| reg_exp2_fric_g3 | fric | exp2 | 3 | 1768 | 1791 | 31.30 | 0.9973 | 0 | 9.79e-13 |
| reg_exp4_fric_g3 | fric | exp4 | 3 | 2027 | 2084 | 60.86 | 0.9991 | 0 | 9.92e-13 |
| reg_exp6_fric_g2 | fric | exp6 | 2 | 1609 | 1759 | 46.09 | 0.5961 | 10 | 9.79e-13 |
| reg_exp6_fric_g3 | fric | exp6 | 3 | 3065 | 3211 | 79.24 | 0.2980 | 6 | 9.97e-13 |
| reg_exp1_fric_g2 | fric | exp1_enter | 2 | 872 | 906 | 28.38 | 0.9957 | 0 | 9.68e-13 |
| reg_exp1_fric_g3 | fric | exp1_enter | 3 | 1236 | 1269 | 42.73 | 0.9956 | 0 | 9.99e-13 |
| reg_r1_base_g3 | scheme C | R1 | 3 | 120 | 150 | 8.58 | 0 | 0 | 7.28e-13 |
| reg_r1_base_g4 | scheme C | R1 | 4 | 210 | 240 | 10.38 | 0 | 0 | 9.68e-13 |
| reg_r1_fric_g3 | fric | R1 | 3 | 2427 | 2461 | 98.46 | 0.9993 | 0 | 9.76e-13 |
| reg_r1_fric_g4 | fric | R1 | 4 | 2466 | 2500 | 118.53 | 0.9993 | 0 | 9.76e-13 |

All ledger identity gaps are between -2.4e-20 and 2.3e-16; min d >= 0.0460;
|z| <= 0.155; no state/energy anomalies. exp6 Newton failed candidates (10 at
g2, 6 at g3) equal the read-only T008 baseline counts at the same grids.
Read-only T008 a005 baselines at g2/g3 are used for comparison in a013:
exp2 g3 1120 substeps 14.16 s; exp4 g3 1159 / 18.87 s; exp6 g2 1609 / 42.21 s,
g3 3065 / 55.07 s; exp1_enter g2 440 / 7.99 s, g3 850 / 13.94 s.
