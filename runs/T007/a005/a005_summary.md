# T007 a005 Summary: Frozen Analysis and Unit-Test Verification of Sealed a004 Trajectories

Scope label: Specialized verification of manuscript Time grids controls and Newton-failure bisection on two-particle law D (known historical failure case plus regression cases). **NOT full production solver acceptance.**
Governance (ledger E000190): Philip and GPT are first-author decision makers; Omar is an advisor/reviewer only.

## 1. What a005 did and did not do

- a005 is an **analysis-only** verification attempt. It ran **0 new physics trajectories** and never called `attempt_substep` or `integrate_case`.
- Frozen inputs: pre-registration `pre_registration.md` sha256 `28149120c66521dd740235b1708968b5aa7d12e4070cb7cfe0379345d8bff976`; params `params/a005_params.json` sha256 `c546425791eb5bbb45995fbf49a85c8b146535678e3fb6168d64129ba694e63c`; code hashes `data/code_hashes.json` sha256 `86aa5e76b49c4af1ae985c3b243fc816a7900e558115d4494398de7cc2986f15` (3 scripts snapshotted byte-identically in `code_snapshot/`). Frozen recorded in ledger E000219 before running analysis or tests (PLAN E000220).
- Trajectory source: sealed `runs/T007/a004` (read-only), whose 359-file `SHA256SUMS.txt` sha256 `72477e589344d15a1bbd6279050b05050d06d64ecfb21b408ab257f51983f196` and every listed file hash were re-verified in memory before analysis (`verify_a004_seal`) and again inside unit test `test_10`.

## 2. Executed commands and results (ledger OBS E000221)

Inside `runs/T007/a005` (under workspace root `<REPO_ROOT>`, the directory containing `ledger.py`) with locked interpreter `<REPO_ROOT>/runs/T002/a003/.venv/Scripts/python.exe -B` and `PYTHONDONTWRITEBYTECODE=1`:

1. `python -B src/analyze_a005.py` (stdout `logs/analyze_stdout.txt`, stderr `logs/analyze_stderr.txt` = 0 bytes):
   - Exit code **0**.
   - Stdout: `n_completed= 33`, `A_vs_T006_exact= True`. Scheme summary: A `scheme_overall_pass=False` (12 runs: 9 completed, 9 primary pass, `all_cases_convergence_pass=False`); B `scheme_overall_pass=True` (12 completed, 12 `completed_and_physics_pass`, 10 `all_t006_style_gates_pass`, 12 `scheme_primary_run_pass`, 4/4 cases convergence pass); C `scheme_overall_pass=True` (12 completed, 12 physics pass, 12 `all_t006_style_gates_pass`, 12 primary pass, 4/4 cases convergence pass).
2. `python -B -m unittest discover -s src -p "test_a005.py" -v` (unittest writes to stderr: `logs/unittest_stderr.txt` 1190 bytes; `logs/unittest_stdout.txt` 0 bytes):
   - Exit code **0**: `Ran 10 tests in 2.207s OK`, all `test_01` through `test_10` `ok`.

## 3. Main quantitative findings (all recomputed from CSVs independently of solver memory state)

### 3.1 Scheme A fidelity and original T006 verdicts

- All 12 Scheme A runs reproduce T006 **bit-for-bit**: `scheme_a_vs_t006_rows` reports `max_final_state_abs_diff = 0.0`, `t_reached_abs_diff = 0.0`, `max_ledger_totals_abs_diff = 0.0`, `max_numeric_csv_cell_diff = 0.0` across all 12 runs, and `n_substeps` / `n_cells_completed` identical (`scheme_a_vs_t006.csv`, `summary.json`, unit test `test_03` and `test_09`).
- Scheme A `drive_near` stops at `t = 0.017` (17 accepted substeps), `t = 0.243046875` (588 substeps) and `t = 0.10775` (471 substeps) on its single Newton failure candidate with **0** Newton bisections.
- Original T006 verdicts are untouched: T006 `drive_near` FAILED, T006 `drive_far` `-1e-8` gate FAILED, T006 `all_pass=False` (verified by frozen hash checks and `t006_original_verdicts_preserved`).

### 3.2 Completion, Newton failure recovery, and depth limits

- B and C complete **12/12** runs each (`enter`, `norm_app`, `tan_spin` 3 grids each and `drive_near` 3 grids each to `T = 0.4`).
- Newton failure candidates on `drive_near` (full trajectories):
  - B: **2 / 3 / 1** for g1 (`dt_nom=0.001`) / g2 (`0.0005`) / g3 (`0.00025`). Outer grid-1 cells affected and recovered: **2 / 3 / 1**. All were `linesearch_failed` at `q_pre` slightly above 1 (`1.0022614, 1.0003016` for g1; `1.00000307, 1.00001526, 1.00000015` for g2; `1.00021372` for g3). Note that for B g2 the failing candidate was already inside a switch-bisected subinterval (`ev_depth` 5, 2, 8 with candidate `k` `1.5625e-5, 1.25e-4, 1.953125e-6`).
  - C: **1 / 1 / 3** candidates on `drive_near`, **1 / 1 / 3** outer clock cells recovered.
  - Every single Newton failure in B and C was resolved by **one halving** (`nf_depth = 1` for the accepted child leaves; failed parent candidates sat at `nf_depth = 0`). The 16-extra-bisection terminal numerical fault limit (`engine_abc.py` lines 430-437) was **never approached**. Maximum Newton iterations per converged candidate: B `7`, C `8` (limit 25).
  - Switch-bracket bisection depth (`ev_depth`) reached the T006 cap **10** in A, B and C on contact cases (expected T006 bracket localization mechanism; minimum accepted `k` is dominated by these `ev_depth=10` brackets, not by Newton bisections). Local-screen pre-check bisection depth in C reached `scr_depth = 1` on accepted leaves (`max_scr_depth_attempted = 1`).

### 3.3 Energy, momentum, dissipation and author cross-checks

- All 12 B runs and all 12 C runs pass `completed_and_physics_pass` (all physics/ledger/behavior gates; for C, the 4 T006 screen reference gates too).
- Worst values over completed runs:
  - Normalized energy ledger identity residual `max(|R_disc_sum|, |ledger_gap|)/(1+total_abs_work)`: B `6.3029e-16`, C `1.8482e-16` (T007 gate `<= 1e-10`; manuscript line 1199 `<= 1e-3`).
  - `max_abs_R_disc_sub` (pairing substep residual): B `9.9281e-17`, C `1.0059e-16` (gate `<= 1e-14`).
  - Max pairing residual: B `1.0693e-18`, C `8.3326e-19` (gate `<= 1e-16`).
  - Linear momentum relative drift: B `7.5642e-12`, C `4.6898e-12` (gate `<= 1e-6`); angular momentum relative drift: B `8.2806e-12`, C `1.2630e-11` (gate `<= 1e-6`).
  - Dissipation non-negative and `P_proj == 0` on every accepted substep; undriven energy increase `<= 6.78e-21 J` (gate `<= 1e-14`).
  - Independent recomputation of `D_contact_n` and `D_contact_t` from stage variables matches CSV to `<= 4.24e-22 J`; author `atomlab.material.internal` cross-check max stage loss error `3.8858e-16` (B) and `2.2551e-16` (C), node energy error `<= 6.78e-21` (B) and `2.71e-20` (C), 0 call failures.
  - Newton scaled residual on every accepted substep: B max `9.9452e-13`, C max `9.9619e-13` (strict T007/T006 gate `<= 1e-12`, and also below manuscript `1e-8`).
- `drive_near` total drive work (`case:w_drive_total > 1e-8` gate): B `6.60124e-7, 6.58702e-7, 6.58291e-7` for g1/g2/g3; C `6.58188e-7, 6.58140e-7, 6.58126e-7`. Both converge, with C closer to the fine-grid value already at g1.

### 3.4 The two non-primary T006 reference screen exceedances in Scheme B (explicit disclosure)

- `first_failed_gates_sample` in `data/summary.json` lists exactly **9** failed gate rows over all 36 runs:
  - Scheme A `drive_near` g1/g2/g3: `run_completed=False` and `case:w_drive_total` (partial work below `1e-8`) on all three, plus `k_omega_max = 0.34980752661814934 > 0.2` on A g2 (inherited bit-exactly from T006 `trajectory_drive_near_dt_2`, which itself failed that same reference gate in `runs/T006/a005/data/run_summaries_gates.csv`).
  - Scheme B: **only** `k_omega_max` on `B_drive_near_g1` (`0.6994143201708374`) and `B_drive_near_g2` (`0.34980752661814934`), limit `0.2`. All other screen gates (`k_lambda_max`, `pred_rel_motion_max_m`, `actual_rel_motion_max_m`) pass for all B runs (`k_lambda_max` B max `0.02453`).
- Source of B's `k_omega_max` exceedance: accepted substeps at `ev_depth=0, nf_depth=0` with full outer step `k = k_cell` around `t_start = 0.018-0.020 s` (immediately after first contact onset), where T006's finite-difference `local_screens` computes `k_omega = 0.6994` (g1) or `0.3498` (g2). By frozen design B only bisects on switch flags or Newton failure and never applies local frequency screens, so those steps are not halved. This is a known, pre-registered property of B (why A/B use `scheme_primary_run_pass = completed_and_physics_pass`, while C must pass all four screen gates). Scheme C's pre/post local screens halve exactly these regions (`k_omega_max <= 0.11182` over all 12 C runs).

### 3.5 Grid convergence, contact times, and cross-scheme agreement (not equating "runs to end" with "correct")

- Convergence (`convergence_table.csv`): all 3 completed grids share the full exact common cell-time set for B and C on every case; position and `z` RMS differences satisfy `D23 < D12` on all 4 cases for both B and C. Observed position orders `order_pos`: B `drive_near` `1.64` (D12 `7.72e-6`, D23 `2.48e-6`), B regressions `1.97-2.01`; C `drive_near` `1.77` (D12 `2.29e-7`, D23 `6.69e-8`), C regressions `1.44-1.99` (note `z` orders on individual regressions range `1.69-3.15`, consistent with floor/bracket effects, and pass `D23 < D12`).
- Cross-scheme agreement at identical exact grid-1-cell-end times (no interpolation; `cross_scheme_summary.csv`):
  - `drive_near` B vs C position RMS difference decreases from `9.62e-6 m` (g1) to `3.03e-6 m` (g2) to `7.17e-7 m` (g3), and max position difference from `3.85e-5 m` to `2.70e-6 m`; velocity RMS from `1.14e-3` to `7.96e-5 m/s`; `z` RMS from `6.96e-5` to `5.84e-6`. Maximum cumulative normal-contact dissipation difference at g3 is `1.23e-8 J` and drive work difference `2.68e-10 J`.
  - `cross_fine_ratio.csv`: on `drive_near`, the fine-grid cross-scheme difference B3-vs-C3 (`d_pos_cross = 7.174e-7 m`) is **0.290** of B's own remaining grid-halving difference (`D23_self = 2.477e-6 m`), i.e., B and C converge toward the same trajectory within remaining discretization error. For the three regression cases, `cross_over_self_pos_ratio` is `0.010, 0.168, 0.121` (B3 and C3 differ far less than their own grid-halving differences).
  - A vs B before A aborts: exact `0.0` difference at all common exact times (A partial segments `t <= 0.015, 0.24, 0.105` for g1/g2/g3).
- Contact crossing times (`contact_time_comparison.csv`, accepted-node `q=1` downward crossings):
  - Crossing count on `drive_near` is **18** for every B and C grid (vs 10 and 4 on aborted A g2 and g3; 0 on A g1).
  - Within-scheme B g1-g2 vs g2-g3 matched 18/18 crossings; median |dt| `4.86e-4 s` -> `1.58e-4 s` (max `8.87e-4` -> `2.41e-4 s`). Within-scheme C matched 18/18; median |dt| `1.88e-5 s` -> `4.87e-6 s` (max `3.20e-5` -> `7.99e-6 s`). B's contact timing is less grid-stable than C's because B lacks local step-size screens near contact onset.
  - Cross-scheme B vs C matched 18/18 crossings on `drive_near`; median |dt| `6.67e-4 s` at g1, shrinking to `4.73e-5 s` (max `7.48e-5 s`) at g3. Regressions also match all crossings with small differences (g3 medians `3.24e-8`, `4.08e-7`, `5.72e-8 s`).

### 3.6 Cost comparison (`cost_summary.csv`, `comparison_10_metrics.csv`)

- Summed over the 3 grids of `drive_near` (complete trajectories for B and C; A partial only):
  - A (aborts early): wall `3.842 s`, CPU `3.844 s`, solve calls `1224`, Newton iterations `2473`, accepted substeps `1076`. (Not a full-run cost; do not interpret A's smaller total time as efficiency.)
  - B: wall `18.758 s`, CPU `18.719 s`, solve calls `3892`, Newton iterations `7810`, accepted substeps `3346`. Full `drive_near` trajectory takes `18.758 s` over `0.4` simulated seconds summed across 3 grids. Newton-failure bisection itself adds very little work: only `2, 3, 1` extra split nodes (6 across all three grids). Relative to a single full trajectory on the coarsest grid (`g1`), B `drive_near` g1 costs `3.979 s` wall and `764` solves vs A g1 aborting after `0.076 s` and `18` solves; compared with T006-style coarse fixed-step cost (`n_solve_calls ~ 2*n_substeps`), B uses roughly `3892` solver calls across 3 full grids vs `1224` for A's short partial segments.
  - C: wall `47.512 s`, CPU `47.281 s`, solve calls `10891`, Newton iterations `21525`, accepted substeps `10346`. Relative to B on full `drive_near` trajectories, C costs about **2.53x wall time** (`47.51/18.76`), **2.80x solve calls** (`10891/3892`), and **2.76x Newton iterations**. Per grid on `drive_near`, C/B wall ratios are `2.15x, 1.94x, 3.21x` (g1/g2/g3) and solve-call ratios `2.31x, 2.71x, 3.04x`. C's pre-screen rejects `120 / 240 / 481` candidates on `drive_near` g1/g2/g3 (0 post-screen rejects), plus switch brackets (`ev_depth=10`) still contribute 180 switch splits on `drive_near`.
  - Regression cases: B makes **zero extra solve calls and zero extra Newton iterations** compared with A (`enter` 3540 solves / 5686 iterations for both A and B; `norm_app` 3660 / 7151; `tan_spin` 2860 / 5485), and produces bit-identical substep counts and physical states. Measured wall time for B on regressions was `12.65-19.38 s` per case vs A `12.20-16.61 s` (ratios `1.04x` on `tan_spin` to `1.24x` on `enter`), attributable to process wall-clock/CPU frequency noise on 2-10 s runs and minor per-candidate bookkeeping (solve and iteration counts are exact matches). C actually costs **fewer** solver calls than B/A on regressions (`enter` 1615 vs 3540 = 0.46x; `norm_app` 1896 vs 3660 = 0.52x; `tan_spin` 1240 vs 2860 = 0.43x) because C's outer clock cell is `k_max = 0.01/32 = 3.125e-4` on grid 1 (halved on grids 2 and 3), which is larger than the T006 regression base step `1.25e-4`, and the local frequency screens permit larger non-contact steps.

## 4. Unit tests and integrity

- All 10 unit tests passed (`test_01` frozen input sha256; `test_02` a004 preflight passed; `test_03` Scheme A vs T006 reproduction; `test_04` accepted time chain and telescoping energy ledger; `test_05` rejected candidates excluded from ledger and depth rules including `nf_depth <= 16`; `test_06` Scheme C grid halving and committed-leaf screens; `test_07` cross-scheme exact-time matching; `test_08` code snapshot/hash freeze; `test_09` Scheme A no Newton bisection; `test_10` sealed a004 359-file manifest intact).
- `code_snapshot/` was verified byte-identical to `src/` before sealing. `SHA256SUMS.txt` is generated last and verified in memory without post-manifest writes.

## 5. Honest scope and open limitations

- This verifies B and a specialized two-particle implementation of manuscript `Time grids` (C) on **one known failure family (`drive_near`) and three regression cases**, with D-law pair interactions and no gravity, walls, moving boundaries, multi-particle clouds or morphology search.
- C's local bounds `omega_loc` and `lambda_loc` are **pointwise analytic bounds** evaluated at the pre-step interval start node, and post-candidate at the endpoint-midpoint coordinate `0.5*(x_m+x_p)` and candidate endpoint (with T006's FD `row["k_omega"]` and `row["k_lambda"]` screens also checked post-candidate). They are **not** proven rigorous interval suprema over all continuous intermediate states inside a step.
- Hard switch discontinuities (`q=1` normal damping indicator, `q=1.2` cohesion cutoff `B(q)` and its derivative) remain in the physics kernel. Newton-bisection rollback recovers from the resulting basin/solution-gap failures in these two-particle cases, but does not eliminate the mathematical non-smoothness.
