# T007 a005 Pre-registration: Frozen Analysis and Unit-Test Verification of Sealed a004 Trajectories

Status: FROZEN before running `analyze_a005.py` or `test_a005.py` in a005. This is an **analysis-only verification attempt**: it runs **ZERO new physics trajectories** and never calls `attempt_substep` or `integrate_case`.

Program label: Two-particle time-integration diagnostic program for specialized verification of manuscript Time grids controls and Newton-failure bisection. NOT full production solver acceptance.

## 1. Why a005 exists (disclosure of history, not blind prediction)

- `runs/T007/a004` executed all **36 formal Scheme A/B/C trajectories** in one sequential process with frozen, smoke-tested `engine_abc.py` (`run_schemes.py` exit **0**, duration 2m 59s; ledger E000216 and E000217). Preflight passed exit 0. All 36 run summaries and raw CSVs are complete.
- `a004/src/analyze_a004.py` crashed with exit 1 on a pure Python type bug before writing any derived output: `match_crossings_by_dir` computed `abs(a["t_mid"] - b["t_mid"])` on strings returned by `csv.DictReader` (and sorted by `t_mid` string). Per `a004` frozen `script_bug` rule, `a004` was NOT edited; it was sealed (`SHA256SUMS.txt` sha256 `72477e589344d15a1bbd6279050b05050d06d64ecfb21b408ab257f51983f196`, 359 files, ledger E000218).
- Because all 36 trajectories in sealed a004 are valid outputs of frozen physics/solver code and are protected by a verified 359-file SHA256 manifest, a005 reads them **strictly read-only** after re-verifying the entire a004 manifest in memory, instead of re-running trajectories. Re-running trajectories is unnecessary and would only introduce new timing noise.
- Scientific knowledge boundary: before freezing a005 we know from `run_schemes_stdout.txt` and per-run `status` fields (already reported in E000217) which runs reached `COMPLETED` vs `FAILED` and substep/cost counts. We have **NOT** run `analyze` or seen any gate-pass/fail table, energy/momentum residual table, convergence ratio, contact-time comparison, or Scheme A bitwise comparison result. All gate thresholds, convergence rules and pass criteria below are copied unchanged from a004 frozen `pre_registration.md` (sha256 `d2d0096722e2a47f0d21c90457531f99a9b42f134131c67ab58991b1351a8e0d`), which itself froze them before any trajectory run.

## 2. Exact frozen inputs

- Trajectory input root: `runs/T007/a004` (read-only). `a005_params.json` stores `a004_manifest_sha256 = 72477e589344d15a1bbd6279050b05050d06d64ecfb21b408ab257f51983f196` and `a004_manifest_file_count = 359`. `verify_a004_seal()` checks manifest sha256, exact 359-file set, and sha256 of every listed file before any analysis or test assertion uses trajectory data.
- Physics/solver parameters and gates: read-only `runs/T006/a005/params/t006_params.json` (`cfb36c17a61c574ab5e4b331a5f0bd614ce758896f836fa27aa568c748300935`), `runs/T006/a005/params/cases.json` (`2172fb2ba0671d87f3c8b80b6a8ded0844bb7f7f588882822eef3b9a9f4fbddc`), T006 `dg_solver.py` (`f0da37883fb7089908ff7533a138d7247751d9bc24adaf88307d1e4e46afd34f`) for reference checks, and `a005_params.json` (value-identical gate/grid/convergence/cost settings to a004 params, with `attempt` changed to `a005` and the 4 metadata fields above added).
- Author cross-check: read-only `atomlab.material.internal` (`material.py` sha256 `7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c`), applied with exact T006 `run_trajectories.py` lines 264-299 procedure and tolerances.

## 3. Only code differences vs a004 scripts (harness/path/string-type fixes, zero criterion changes)

`analyze_a005.py` vs `a004/src/analyze_a004.py`:
1. `match_crossings_by_dir`: sort key changed from `r["t_mid"]` to `float(r["t_mid"])` and time difference from `abs(a["t_mid"] - b["t_mid"])` to `abs(float(a["t_mid"]) - float(b["t_mid"]))`. Numerical values and formulas unchanged.
2. Input paths for trajectory CSVs and `summary_core.json` point to `EXP_A004_ROOT` (sealed a004) instead of `root`; all `write_csv_x` / `write_json_x` derived outputs use `common_a005.attempt_root()` = `a005` exclusively with `'x'` creation mode.
3. Integrity block verifies a005's own `data/code_hashes.json` for a005 scripts/params/pre-reg and calls `verify_a004_seal(a005p)` for sealed a004 inputs. Local variable renamed `a003p` -> `a005p`.

`test_a005.py` vs `a004/src/test_a004.py`:
1. Trajectory CSVs, preflight JSON and `summary_core.json` read from `EXP_A004_ROOT` (sealed a004); derived tables (`scheme_a_vs_t006.csv`, `run_summaries_gates.csv`, `cross_scheme_comparison.csv`) and `code_hashes.json` read from `root` (a005).
2. Adds `test_10_a004_sealed_input_manifest_intact` verifying `verify_a004_seal` returns 359 files. Test methods `test_01` through `test_09` assertions are unchanged from a004 (thresholds: A vs T006 state/ledger `<= 1e-20`; chain gaps `<= 1e-12`, telescoping `<= 1e-15`, Newton residual `<= 1e-12`; rejected intervals not committed and Scheme A `nf_depth == 0` and `n_newton_bisect_splits == 0`; `nf_depth = 16` rejection only as single final terminal rejection in B/C; C committed leaves analytic screens and completed C T006 reference screen gates pass; cross-scheme exact cell time match `<= 1e-13` s; snapshot byte identity; Scheme A Newton failure single-candidate immediate abort in data).

## 4. Gates and pass definitions applied by analyze_a005.py (unchanged from a004 pre-reg Section 6)

- Newton `max_newton_scaled_resid <= 1e-12` (T007 strict) and manuscript `<= 1e-8` also reported; `max_newton_iters <= 25`.
- Energy: `norm_e_rel = max(|R_disc_sum_substeps|, |ledger_identity_gap|)/(1 + total_abs_work) <= 1e-10` (T006 strict) and `<= 1e-3` (manuscript); `max_abs_R_disc_sub <= 1e-14`; pairing residuals `<= 1e-16`.
- Momentum/angular drift `<= 1e-6` each using T006 initial reference scales. Guards: `z_abs_max <= 0.98`, `min_d_all >= 0.04`, core guard `>= 0.035`, dissipation nonneg and `P_proj == 0`, CSV ledger/boundary consistency `<= 1e-14`, independent `D_cn`/`D_ct` formula error `<= 1e-20`, author cross-check tolerances (`1e-14 + 1e-11*|loss|`, node energy `1e-15`, 0 failures), undriven energy increase `<= 1e-14` for `enter/norm_app/tan_spin`.
- Case-specific gates from T006 (`drive_near` `W_drive_total > 1e-8` on completed runs; `norm_app`, `tan_spin`, `enter` exact T006 thresholds; for `enter` Scheme C `q1_cell_transitions_all_bracketed` on grid-cell endpoints and bracket limit `k_max_grid/2^10*(1+1e-6)` per pre-registered justification).
- Aggregate flags per run: `completed_and_physics_pass` (all gates except the 4 T006 local screen reference gates), `all_t006_style_gates_pass` (includes the 4 screen reference gates `k_omega<=0.2, k_lambda<=0.2, pred_rel_motion<=0.0025, actual_rel_motion<=0.0025`), `scheme_primary_run_pass` (`completed_and_physics_pass` for A/B, `all_t006_style_gates_pass` for C).
- Convergence: per case/scheme requires all 3 grids COMPLETED and full exact common cell-time set (multiples of grid-1 base step up to T, match tolerance `1e-13` s). Position RMS over `6*N_t` components (`pos_floor=1e-13`) and z RMS over `2*N_t` (`z_floor=1e-12`): pass if `D12 <= floor` OR `D23 < D12`. Velocity/spin RMS and orders reported as supporting metrics.
- Scheme `scheme_overall_pass` = all 12 runs of that scheme have `scheme_primary_run_pass` AND all 4 cases have `case_convergence_pass`.
- Original T006 verdicts are never changed: T006 `drive_near` remains FAILED in T006, T006 `drive_far` `-1e-8` gate remains FAILED, T006 `all_pass=False` remains unchanged.

## 5. Execution commands, expected exit codes and sealing plan

Inside `runs/T007/a005` with locked interpreter `runs/T002/a003/.venv/Scripts/python.exe -B` and `PYTHONDONTWRITEBYTECODE=1`:
1. `src/analyze_a005.py` -> expected exit **0** (harness computes and writes all gate, metrics, convergence, cross-scheme exact/aux, fine-ratio, contact-time, cost, Scheme A vs T006 and 10-item CSV/JSON tables plus `data/summary.json`). Individual scheme/case pass or fail is data in these tables and does NOT change harness exit code. Any uncaught exception -> record FAIL and seal a005 as failed analysis attempt without editing frozen files.
2. `python -B -m unittest discover -s src -p test_a005.py -v` -> expected exit **0** with 10 tests `OK` (tests check pipeline integrity, T006 reproduction, physical ledger/residual invariants, rejection rules and screen consistency; they do NOT assume Scheme B or C scientific gate pass).

After both commands: write English `a005_summary.md` and `source_correspondence.md` (mapping manuscript Time grids/Acceptance tests line 1196/1199 and physics equations to T006 and T007 code lines, with exact citations), verify `code_snapshot/` matches `src/`, generate `SHA256SUMS.txt` LAST excluding only itself, verify in memory (`sha256sum -c` via subprocess capture and Python hashlib exact file-set match, zero files written afterwards), log ledger OBS/FAIL and manifest sha256, and seal `a005` permanently. Final T007 `handoff.md` (8 sections) and packaging attachments will be created in a fresh `runs/T007/a006/` directory referencing sealed `a001`-`a005` manifests and hashes.
