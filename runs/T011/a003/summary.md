# T011 a003 summary: FAILED analysis script (simulations all COMPLETED, preserved)

Status: FAILED at post-run analysis step (`analyze_refinement.py` exit 1).
Simulation script `run_refinement.py` exited 0 with 8/8 runs COMPLETED.

## Simulation results (valid raw data, retained read-only)

- Runs l3_Q2_g4, l3_Q5_g4, l3_Q2_g5, l3_Q5_g5, l3_Q2_g6, l3_Q5_g6, l3_Q2_g7,
  l3_Q5_g7: all COMPLETED, 0 budget skips, cumulative harness wall 263.69 s.
- Substeps: Q2 256 / 490 / 960 / 1900 at G4/G5/G6/G7; Q5 272 / 488 / 915 / 1768.
- Fresh G4 prefix check vs sealed T010 a014 G4 nominal states:
  `data/g4_prefix_check.csv` shows max_time_diff = 0.0 and max_state_diff = 0.0
  for both Q2 and Q5 (129 nominal nodes each). Bit-identical reproduction.

## Analysis failure cause

`analyze_refinement.py` line 114 tried to read column `w0_0` from
`*_substeps.csv` during the review_gpt_02 substep comparison. Substeps CSV
columns (SUB_FIELDS) do not include post-step state columns; state columns
live in `*_trajectory.csv` (TRAJ_FIELDS). No analysis CSV/JSON/SVG outputs were
written before the exception (`logs/analysis_stderr.txt`).

Correction path: seal a003 unchanged as FAILED, then create a new attempt that
copies these raw run files read-only from sealed a003 and fixes only the
analysis script (compare `t_start, t_end, k` and ledger columns on substeps plus
state columns on `trajectory.csv`).
