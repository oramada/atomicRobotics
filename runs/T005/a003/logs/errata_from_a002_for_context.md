# T005 a001 failure and a002 test-harness errata

## Summary

`runs/T005/a001` completed its pre-registered batch (`run_contact_checks.py`) with exit code 1: 25/34 cases passed, 9/9 symmetry specs passed, and 677/691 gates passed with 14 failures and 0 unexpected exceptions. Inspection of `a001/data/gate_results.csv` and `a001/data/raw_outputs.json` shows all 14 failures are Test Harness Bugs in our own test script, not discrepancies between author `material.internal` and the manuscript formulas. No author file, frozen parameter, pre-registered tolerance, reference formula, or raw a001 file was changed.

Preserved a001 identifiers:

- `runs/T005/a001/src/run_contact_checks.py` sha256 `a3b230a703307cb60fe3f7337179adc87017a7f9c23a4470e96a5c49d4e6ff99`
- `runs/T005/a001/data/summary.json` sha256 `00a5cf93a62a248c1af1c2bee9df6a8b9aff7867561bd4a7d66ea98dbb0c761c`
- `runs/T005/a001/SHA256SUMS.txt` sha256 `26d207ff6a04e04a4fe4ec8451d0e2979badbe1cc249d7ef513ea7e8a9418283` (28 entries, verified OK before starting a002).

## Bug 1: descriptive tag `mixed_active` treated as unknown failure

- Observed: 4 gates named `unknown_tag_mixed_active` failed on `C_mix_1`, `C_mix_2_unequal_z_b_u`, `C_mix_3_lowcomp`, `C_mix_1_u065`.
- Cause: `mixed_active` is a descriptive category label in `params/cases.json`. Pre-registration section 5 assigns tag-specific gates only to the named behavioral tags plus the separately specified guard and u-pair checks. Combined-motion cases are already checked by general gates G1-G12. The a001 script's catch-all `else` flagged `mixed_active` as unrecognized.
- a002 fix: added `"mixed_active"` to the explicit no-extra-tag-gate tuple alongside `"regularization_sweep"`, `"u_pair_compare"`, and `"core_guard"`. The strict failure branch for genuinely unknown tags is kept unchanged.

## Bug 2: inverted monotonicity inequality on regularization sweep

- Observed: 10 gates `sweep_monotone_force_after_*` and `sweep_monotone_loss_after_*` failed on `Z_reg_1` through `Z_reg_5`.
- Pre-registered rule (section 5, `regularization_sweep`): non-decreasing with `lam`, `norm(dF_a[0])_{k+1} + 1e-11 >= norm(dF_a[0])_k` and `loss_{k+1} + 1e-12 >= loss_k` (equivalently `prev - next <= tol`).
- a001 code erroneously evaluated `norms[idx + 1] <= norms[idx] + 1e-11` and `losses[idx + 1] <= losses[idx] + 1e-12` (non-increasing).
- Actual author outputs (recomputed from `a001/data/raw_outputs.json` force minus baseline force) across `lam = [0.0, 1e-05, 0.001, 0.01, 0.1, 1.0]`:
  - friction norms `[0.0, 0.0011145382373180994, 0.10928968436198533, 0.49843764930550905, 0.5565749487916662, 0.557263267448852]`
  - losses `[0.0, 1.1145382373180738e-08, 0.00010928968436198534, 0.00498437649305509, 0.05565749487916664, 0.557263267448852]`
  Both sequences are strictly increasing. All general reference gates on these states passed in a001.
- a002 fix: evaluate `diff = prev - next` and gate `diff <= 1e-11` (force) and `diff <= 1e-12` (loss), algebraically identical to the frozen pre-registration formula.

## What did NOT change in a002

Copied byte-identical from a001 (SHA256 unchanged):

- `pre_registration.md` sha256 `0e3b5fa81bc07d0f07b9f2f324fc9101237c92daae4dc8537df7fb5b54f7dd92`
- `source_correspondence.md` sha256 `70971d8a7585e01327fa12146e5ee50e7495043c8d269558c0e1804ee431948a`
- `params/t005_params.json` sha256 `161cc14050b4a40a5fb0ecc289ad4aab1e16262f5e37508d824d38115015bc76`
- `params/cases.json` sha256 `fbe421fbaaab1c977b9a673474e651e8cd698c5244b6d37f080a019ffa8eda61`
- `src/ref_contact.py` sha256 `1a353a2539d376d2d62c4a773cfcd1dd24bf1313b7a2128ca44be10aca36aba2`
- `src/build_cases.py`, `src/ref_selfcheck.py`, `src/verify_inputs.py`, `data/ref_selfcheck.json`.

Tolerances are identical to pre-registration. Author physics and protocol files were never touched. The full 34-case and 9-symmetry matrix was rerun from scratch inside `runs/T005/a002`; a001 raw outputs were not overwritten or deleted.

## Observed a001 numeric agreement already present despite harness failures

In a001, all reference-comparison gates G3-G8 and all conservation gates G9-G11 passed on all 33 non-fault cases: maximum absolute errors were `1.2434497875801753e-14` (full force), `1.2323475573339238e-14` (dissipative force), `1.6704744583480378e-16` (moment), `1.4100939698068355e-14` (loss), and maximum residuals `0.0` (force sum), `1.3877787807814457e-17` (total moment about origins), `5.551115123125783e-17` (power identity).
