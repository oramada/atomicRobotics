# T007 a003 Summary: FAILED Attempt (Harness Bugs, Not Physics Verdict)

Program label: Specialized two-particle time-integration diagnostic program for manuscript Time grids controls and Newton-failure bisection. NOT full production solver acceptance.

## Outcome

Attempt `runs/T007/a003` is a **FAILED attempt** and is sealed with its partial evidence. It produced NO valid Scheme A, Scheme B or Scheme C formal trajectory summary. All frozen files in `a003` (`pre_registration.md`, `params/a003_params.json`, `src/*.py`, `code_snapshot/*.py`, `data/code_hashes.json`) were verified unchanged after failure and are sealed untouched.

## What succeeded in a003 (valid, sealed, reusable read-only)

- `src/preflight_bounds.py` ran BEFORE trajectories and exited **0** (`logs/preflight_stdout.txt`, `data/preflight_bounds.json`, `all_preflight_pass=True`).
  - Analytic `u_d` vs T006 `solver_grad` max abs error `1.7763568394002505e-15` (tol `1e-13`).
  - Scale-aware FD relative error: `U_dd` `1.8700435940224156e-10`, `Hzz` `2.6335325864128873e-9` (tol `< 1e-5`).
  - Exact 6x6 mass-scaled mechanical Hessian spectral norm / `omega_sq` bound max ratio `1.0000000000000009` (tol `<= 1 + 1e-12`); response `max|eig|/lambda_loc` max ratio `1.0`.
  - `H6` vs complex-step Hessian max relative Frobenius error `8.316848670710143e-10` (tol `< 1e-8`).
- Analytic local-bound formulas in `time_grid_bounds.py` and preflight logic are therefore verified and carried over unchanged to fresh attempt `a004`.

## Harness bugs causing a003 failure (E000211 and CORRECTION referencing E000211)

`src/run_schemes.py` exited with code **1** after ~2 s on its first run (`logs/run_schemes_stdout.txt`, `logs/run_schemes_stderr.txt`):

1. `NameError: name 't_wall0' is not defined` at `engine_abc.py` line 709 (`wall_time_s = time.perf_counter() - t_wall0`), after the integration loop finished and the `finally` block closed all CSV files. `t_wall0` and `t_proc0` initialization lines were omitted in the full rewrite of `engine_abc.py`, so `<prefix>_summary_core.json` was never written.
2. Missing Scheme A guard on Newton-failure bisection: `solve_interval` applied Newton-failure bisection (`nf_max = 16`) to Scheme A as well as B and C. Frozen Scheme A must abort immediately on Newton failure (no bisection).

## Evidence from the partial, invalid as-Scheme-A CSVs (OBSERVED, kept only as failure evidence)

`data/runs/A_drive_near_g1_*.csv` were written and closed before the NameError, but this run is **NOT a valid Scheme A result** because of bug (2):

- Nominal intervals processed: all 400 (`t_nom` 0 to 0.4), last nominal row `status = OK`.
- Committed substeps: 582 (`last t_end = 0.4`).
- Rejected candidates: 182 total (`event_switch_split` = 180, `newton_failure` = 2).
- The two Newton-failure candidates were at `t_start = 0.017, k = 0.001, nf_depth = 0` and `t_start = 0.198, k = 0.001, nf_depth = 0`; both were erroneously bisected in this run and recovered from.

Scientific note (descriptive only, NOT a formal pre-registered Scheme B result): with Newton-failure bisection enabled and identical T006 physics/1e-12 tolerance, the `drive_near` `dt = 0.001` trajectory only encountered two Newton-failure candidates (`t = 0.017` and `t = 0.198`) on its way to `t = 0.4`. Whether this holds as a valid formal Scheme B run with all physics, energy, convergence and cost gates checked will be tested fresh and properly labeled in `runs/T007/a004`.

## Disposition

- a003 frozen code is never edited or rerun in place. Partial CSVs and logs are preserved under `SHA256SUMS.txt`.
- Corrected implementation goes to fresh `runs/T007/a004/` with `t_wall0`/`t_proc0` initialized before timing, strict Scheme A immediate abort on Newton failure, and pre-freeze isolated stub-solver control-flow smoke tests (in an external temporary directory) to verify A/B/C branch logic before freezing `a004`.
