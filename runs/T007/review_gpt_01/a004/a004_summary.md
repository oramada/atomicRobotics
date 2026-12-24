# T007 a004 Summary: All 36 Trajectories Executed; Sealed for Read-Only Analysis in a005

Program label: Specialized two-particle time-integration diagnostic program for manuscript Time grids controls and Newton-failure bisection. NOT full production solver acceptance.

## Status of this attempt

- All **36 formal Scheme A/B/C trajectories** (`src/run_schemes.py`, one sequential process, locked interpreter `-B`, `PYTHONDONTWRITEBYTECODE=1`) executed and finished with harness **exit code 0** in **2 min 59 s** (`logs/run_schemes_stdout.txt`, `logs/run_schemes_stderr.txt` empty). Each run wrote its own `_substeps.csv`, `_trajectory.csv`, `_nominal_steps.csv`, `_nominal_states.csv`, `_cells.csv`, `_rejected.csv`, `_node_crossings.csv`, `_newton_failures.json` and `_summary_core.json` under `data/runs/`, plus `data/summary_core.json` and `data/run_index_36.csv`.
- `src/preflight_bounds.py` ran before trajectories and exited **0** (`all_preflight_pass=True`, `data/preflight_bounds.json`).
- Subsequent analysis script `src/analyze_a004.py` exited **1** on a pure Python type bug (`TypeError: unsupported operand type(s) for -: 'str' and 'str'` in `match_crossings_by_dir` line 91 `abs(a["t_mid"] - b["t_mid"])` on CSV string fields; log `logs/analyze_stderr.txt`). It crashed BEFORE writing any derived CSV/JSON, so **all 36 trajectory outputs and `data/summary_core.json` are untouched and complete**. Derived gate/convergence tables and unit tests were NOT run in a004.
- Per frozen rule (`stop_and_preservation_rules.script_bug` and `WORKBUDDY.md`), no frozen code in a004 is edited. a004 is sealed with `SHA256SUMS.txt` covering all trajectories, logs and failure evidence. Fixed analysis and unit tests run in fresh `runs/T007/a005/` reading sealed a004 read-only (no trajectory re-run, no tolerance or gate change).

## Observed trajectory-completion results (pre-analysis summary fields, NOT yet gate-verdict tables)

| Scheme | drive_near grid 1 (dt=0.001 / C k_max=0.0003125) | drive_near grid 2 | drive_near grid 3 | enter / norm_app / tan_spin |
|---|---|---|---|---|
| A (T006 control, immediate abort on Newton failure) | FAILED, 17 substeps, t_reached ~0.017, 1 Newton fail | FAILED, 588 substeps (486/800 cells), 1 Newton fail | FAILED, 471 substeps (431/1600 cells), 1 Newton fail | All 9 runs COMPLETED |
| B (A + Newton-failure bisection only) | COMPLETED, 582 substeps, 2 Newton-failure candidates, 2 cells recovered | COMPLETED, 983 substeps, 3 Newton-failure candidates, 3 cells recovered | COMPLETED, 1781 substeps, 1 Newton-failure candidate, 1 cell recovered | All 9 runs COMPLETED |
| C (manuscript Time grids two-particle specialization + B) | COMPLETED, 1581 substeps, 1 Newton-failure candidate, 1 cell recovered | COMPLETED, 2981 substeps, 1 Newton-failure candidate, 1 cell recovered | COMPLETED, 5784 substeps, 3 Newton-failure candidates, 3 cells recovered | All 9 runs COMPLETED |

Run wall times are recorded in each `_summary_core.json` and `data/run_index_36.csv` (single sequential process). Full completion and physics, energy, momentum, convergence and cross-scheme verdicts are computed independently from raw CSVs in `a005` with frozen gates; running to `t = T` alone is NOT claimed as correctness.

## Frozen code integrity

Frozen a004 `data/code_hashes.json` (sha256 `049d80dde2ce84288d324704fa4cbd6627e6f0dcad964bd206cdf93dc9579643`) covers `pre_registration.md` (`d2d0096722e2a47f0d21c90457531f99a9b42f134131c67ab58991b1351a8e0d`), `params/a004_params.json` (`7e53cff32673b53b9aa4145bf6c9cca8fdc9c716e40c94d7ebcf10f5dda0c3a3`) and all 8 `src/*.py`. These hashes were verified intact after the analysis crash; `a004` is now permanently sealed and read-only.
