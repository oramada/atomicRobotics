# T007 a002 Pre-registration: Corrected drive_far Independent Analysis Only

Status: FROZEN before executing `src/drive_far_analytic.py` in a002.
Predecessor: `runs/T007/a001/` sealed permanently with `SHA256SUMS.txt` (sha256 `a9e02d119721098f5831f65616aa3a0c6b2eb965a0ce0ddfbf58cc6ea45a79e5`, 26 entries). a001 Part 4 failed before writing any result JSON/CSV due to `TypeError` (`math.sin` on numpy array). Therefore no Part 4 numerical result from a002 was seen when this pre-registration was frozen.

## Unchanged pre-registered tolerances and rules

All Part 4 scientific rules, geometric proof method, closed-form formulas, three definitions of negative/positive drive work (M1 negative part of summed power integrated, M2 per-particle negative power integrated then summed, M3 T006 discrete per-substep total drive work negative-part sum), comparison procedure and tolerances are IDENTICAL to `runs/T007/a001/pre_registration.md` Section 2 and `runs/T007/a001/params/a001_params.json` key `part4`.

- `params/a002_part4_params.json` stores the `part4` block copied verbatim from a001 (checked by equality in code). No tolerance or threshold is adjusted.
- Non-retroactivity: T006 frozen gate `w_drive_neg_sum < -1e-8` J remains FAILED and is never modified. Manuscript line 1199 preservation rule applies.

## Harness fix (code-only, no physics change)

1. In `u_cmd(t)` use `np.sin(omega * t)` instead of `math.sin(omega * t)` so `u_cmd` accepts numpy arrays (as well as scalars) for the ODE residual vector check. `np.sin` on scalars computes the same sine function (floating-point libm ulp differences are orders of magnitude below the `1e-13` ODE residual tolerance).
2. Path helper renamed `common_a002.py` with `attempt_root()` rooted at `a002` so all a002 outputs write with exclusive `'x'` mode inside `runs/T007/a002/` only. The `part4` config is loaded from `params/a002_part4_params.json` under key `part4` (identical content to a001 `part4`).

## Frozen checks and pass conditions (identical to a001)

- Rigorous non-interaction geometric proof passes (`a*w_rel > 0`, `d0 > d_cut_max`, `q_min_analytic_lower > 1.2`, invariant `|z|` bounds).
- ODE residual max `< 1e-13` on 10001 points; initial condition abs error `< 1e-13` (reported).
- DOP853 independent integration max `|z_ivp - z_exact| <= 1e-12`.
- Antiderivative vs `quad` on 500 subintervals max abs diff `< 1e-20` per particle; exact antiderivative interval sums vs `quad` max diff `< 1e-20`.
- Continuous energy identity `|W_drive_cont_total - (dW_pot + D_resp_cont)| < 1e-18` J.
- Recomputed T006 `W_pos`, `W_neg` from raw `_substeps.csv` match T006 `*_metrics.json` to `< 1e-20` J absolute.
- For all three T006 grids (`k = 0.004, 0.002, 0.001`): T006 `W_neg` relative difference vs exact-z discrete `M3_exact` `< 0.02`, and vs continuous `M1` `< 0.02`.
- Frozen T006 gate check confirms all three T006 `w_drive_neg_sum` values fail `< -1e-8` (preserved as historical failure).
- AST independence test: `drive_far_analytic.py` must not import T006 solver or author `material`/`substrates` modules.

## Outputs and sealing

- Writes only new files (`'x'`) inside `runs/T007/a002/`.
- After scripts and unittest finish, write `a002_summary.md` (English ASCII), snapshot code in `code_snapshot/`, and build `SHA256SUMS.txt` LAST (excluding itself and `logs/build_manifest*`), then verify in memory without creating unlisted files, log manifest sha256 to ledger, and seal a002 permanently.
