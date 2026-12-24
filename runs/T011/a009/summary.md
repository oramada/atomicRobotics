# T011 a009 Summary: Waveforms, R3 Symmetry, and R4 Composition Series

## 1. Scope and lineage

- Attempt: `runs/T011/a009` (fresh attempt directory; no earlier sealed attempt was modified).
- Pre-registered scope: Stage 2/3 waveform tests (`pulse_pos` at T=0.4 s and T=1.2 s, `periodic_sine` at T=0.6 s), R3 symmetry and equivariance tests, and R4 five-composition series (`4S`, `3S1D`, `2S2D`, `1S3D`, `4D`), each paired with matched `off` controls from exact rest `X0` under the unchanged engine and Scheme C solver.
- Lineage and concurrency transparency: R3 canonical `3S1D` runs are embedded in Group 1 of this attempt. `a008` and `a009` executed concurrently on disjoint CPU cores after Priority 1 work was already running or complete, as pre-registered in each frozen `pre_registration.md`. This attempt finished third of the three (after `a005` and `a008`). Chronological directory names (`a001` through `a010`) do not imply strict completion order; see `runs/T011/a010/manifest_index.md` for the cross-attempt lineage table.

## 2. Freeze and integrity verification

- Frozen before execution: `pre_registration.md` (sha256 `bef954d211f2422f675bf5f224d88b0528a946a4dee3a25d1d4bf178579c828a`), `code_snapshot/`, `params/a009_params.json` (sha256 `f95e15c4e6ba0a55dc924c55d2e179fd6de9b4c47be46658703981c37c4efa5a`), and `data/code_hashes.json` (sha256 `450702ac6f23a545fc8a03fab120208ca7216e0bfef90cd0178af4bd94a19886`). Freeze receipt: ledger OBS E000478; run PLAN E000479.
- Immediately before running the frozen analyzer, all 15 entries in `data/code_hashes.json` were re-verified against the working files: 15/15 matched (0 mismatches).
- Author code was not edited (`engineN.py` and `physicsN.py` byte-identical to sealed originals). Solver tolerances, Scheme C rules, and physical parameters were unchanged.

## 3. Harness execution (OBSERVED)

- Command: `<LOCKED_PYTHON> -B src/run_a009.py` (where `<LOCKED_PYTHON>` denotes the locked T002 a003 virtual-environment Python 3 interpreter, never hardcoded in scripts) with `PYTHONDONTWRITEBYTECODE=1` and `T008_ATTEMPT_ROOT` pointing to `a009`.
- Harness exit code: `0` (`logs/run_exit.txt` = `0`), stderr size `0` bytes (`logs/run_stderr.txt`), stdout final line `A009_RUN_DONE ...` in `logs/run_stdout.txt`.
- Slots: `n_index_rows = 58`, `COMPLETED = 51`, `FAILED = 7`, `NOT_RUN_BUDGET = 0`, `WALL_TIMEOUT_ABORT = 0`. Group 5 (`w12`, T=1.2 s) passed the strict budget reserve gate (`wall_cap_s + 30 s`) and launched.
- Wall budget: `w_cum_harness_s = 3910.6036448000086 s` vs `B_cap = 12000.0 s`; `budget_stopped = false`; total harness wall `3912.043 s`.
- Cross-checks: `ledger_identity_gap_max = 2.2031260783635348e-17`.

## 4. Frozen analysis execution (OBSERVED)

- Frozen analyzer `src/analyze_a009.py` was run under ledger PLAN E000521 and exited `0` (wall about 5 s, `logs/analysis_exit.txt` = `0`, `logs/analysis_stderr.txt` 0 bytes, stdout `logs/analysis_stdout.txt`).
- Stdout verdict tally: `A009_ANALYSIS_OK completed 51/58 verdicts {'R4:RESOLVED_SIGN_AND_ABOVE_UNC': 1717, 'R4:UNRESOLVED_WITHIN_UNC': 68, 'R4:UNRESOLVED_SIGN_FLIP': 135, 'WP04:UNOBSERVED_MISSING_GRID': 960, 'WP12:UNOBSERVED_MISSING_GRID': 384}`.
- Note on `UNRESOLVED_SIGN_FLIP`: when a symmetric net signal is identically zero (or changes sign across fine grids), `net3*net2 > 0` fails and the frozen classifier labels the row `UNRESOLVED_SIGN_FLIP`. This means unresolved net drive under the Section 10 rule, not evidence of a physical reversal.

## 5. R4 five-composition results at 50 ms (`pos_const` from exact rest `X0`, Section 10)

Signal: uniform positive `pos_const` PWL (`[[0,0],[0.01,0.08],[0.02,0.15]]`, slopes `+8` and `+7` within `|du/dt| <= 8`, hold `u = 0.15`) applied to all four particles from exact static equilibrium `X0`.

| Composition | Mean edge net (um, G3) | Mean radius change net (um, G3) | `e01_minus_e23` net (um, G3) | `shape_dev_norm` net (dimensionless) | `V_abs` net (m^3, G3) |
|---|---|---|---|---|---|
| `4S` | +23.8419 (RESOLVED, s10=True) | +11.8732 (RESOLVED) | 0.0 (`UNRESOLVED_SIGN_FLIP`) | 1.20e-16 (`UNRESOLVED_WITHIN_UNC`) | +2.10835e-8 (RESOLVED) |
| `3S1D` | +25.0230 (RESOLVED) | +12.4271 (RESOLVED) | +2.4736 (RESOLVED, s10=True) | 2.14111e-5 (RESOLVED, s10=True) | +2.21284e-8 (RESOLVED) |
| `2S2D` | +26.2045 (RESOLVED) | +12.9811 (RESOLVED) | -4.9348 (RESOLVED, s10=True) | 2.46611e-5 (RESOLVED, s10=True) | +2.31738e-8 (RESOLVED) |
| `1S3D` | +27.3865 (RESOLVED) | +13.5351 (RESOLVED) | -2.4620 (RESOLVED, s10=True) | 2.13098e-5 (RESOLVED, s10=True) | +2.42197e-8 (RESOLVED) |
| `4D` | +28.5686 (RESOLVED) | +14.0891 (RESOLVED) | 0.0 (`UNRESOLVED_SIGN_FLIP`) | 0.0 (`UNRESOLVED_SIGN_FLIP`) | +2.52657e-8 (RESOLVED) |

Key observations (`OBSERVED`):
- All 5 compositions show resolved uniform swelling (mean edge and mean radius net changes and `V_abs` are all `RESOLVED_SIGN_AND_ABOVE_UNC` and pass the exploratory `screen_10x` screen on all grids).
- Mean edge swelling at 50 ms increases monotonically with the number `n_D` of D-material particles (`0..4`): `+23.8419, +25.0230, +26.2045, +27.3865, +28.5686 um` (increments about `+1.18 um` per added D particle).
- Symmetric compositions `4S` and `4D` produce pure scaling: their shape-change metrics (`e01_minus_e23` and `shape_dev_norm`) have zero or round-off net values and are unresolved.
- Mixed compositions `3S1D`, `2S2D`, and `1S3D` produce resolved directional shape change superimposed on swelling. The sign of `e01_minus_e23` differs between `3S1D` (+2.4736 um) and `1S3D` (-2.4620 um), while `2S2D` is largest in magnitude (-4.9348 um). Exact material placement per composition is defined in frozen `params/a009_params.json` (`comps`) and must be read from there, not guessed from the label name.

## 6. R3 symmetry and equivariance (OBSERVED plus post-hoc diagnostic)

### 6.1 Axial symmetry of `3S1D` (G1, G2, G3 all COMPLETED)

From `data/a009_r3_axial_symmetry.csv` (windows `w5ms`, `w50ms`, `full_run`; note `w50ms` and `full_run` span the same T=0.05 s horizon):
- Base triangle relative edge spread net is about `1.5e-14` to `6.4e-14`, and lateral edge relative spread is about `1e-16` to `1.6e-14`: the three base S-S edges stay equal to machine round-off while the three lateral S-D edges stay equal to machine round-off.
- At 50 ms (G3): `base_edge_mean` net `+2.37861e-5 m` (+23.786 um), `lat_edge_mean` net `+2.62591e-5 m` (+26.260 um), and `L_apb` net `+2.24508e-5 m` (+22.451 um; G1 `+2.24500e-5 m`, G2 `+2.24507e-5 m`). Signed `H` net is `-2.24508e-5 m` because `X0` has negative signed height convention (`H0 < 0`), so the height magnitude `|H|` increases by +22.451 um.
- The three grids agree closely: grid-to-grid net differences `E_grid32` are around `3.4e-11 m`, roughly three orders of magnitude below the `+22.451 um` signal. These R3 rows were not included in `a009_net_credibility.csv` (whose groups are `R4`, `WP04`, `WP12`); cross-grid agreement here is stated directly from the per-grid values rather than assigned a formal Section 10 label.

### 6.2 Equivariance checks (frozen analyzer output reported verbatim)

From `data/a009_r3_equivariance.csv`:
- Proper spatial rotation `spatial_rotation_R_sym_D_vertex0_to_vertex1` (rotation moving D from vertex 0 to vertex 1):
  - G1: `equiv_pass = True`, `max_pos_err_m = 1.5566637505207214e-11` (exploratory threshold about `3.3675e-7 m`).
  - G2: `equiv_pass = True`, `max_pos_err_m = 3.1781602625740907e-13`.
  - G3: `equiv_pass = True`, `max_pos_err_m = 1.0367095074493168e-12`.
  - Net `H` and `A_base` differences between rotated and canonical runs are likewise at round-off scale (`net_H_abs_diff_max_m` `2.08e-11`, `4.24e-13`, `1.38e-12`).
- Frozen label permutation check `label_permutation_swap_0_2_pos_only` (reported verbatim, NOT overwritten):
  - G1: `equiv_pass = False`, `max_pos_err_m = 2.1417059234978315e-06` (threshold `3.3675e-7 m`).
  - G2: `equiv_pass = False`, `max_pos_err_m = 2.142085786472399e-06` (threshold `3.3675e-7 m`).
  - The frozen check compared `x_perm[:, i]` against `x_can[:, perm[i]]` with `perm = [2,1,0,3]`. However, `Xperm_pos = X0[[2,1,0,3]]` with material rows `c` left unchanged places material row 0 (D in `3S1D`) at `X0[2]` and material row 2 (S) at `X0[0]`. Comparing particle row `i` of the permuted-geometry run with row `perm[i]` of the canonical run therefore pairs D row 0 with canonical S row 2.

Post-hoc geometric diagnostic (labelled `DERIVATION` / `OBSERVED` post-hoc check, NOT a frozen criterion change; ledger PLAN E000522 and OBS E000523):
- The exact vertex-transposition reflection `Q` (`det(Q) = -1`, orthogonal to machine precision, maps centered `X0[0]` to `X0[2]`, fixes `X0[1]` and `X0[3]`, with `C0` the centroid) applied to the **same particle row `j`** (`x_expected = (x_can - C0) @ Q + C0`) gives:
  - Initial position error: `0.0` (both grids).
  - Matched `off` position error: `0.0` (both grids).
  - Driven position error: `8.948e-12 m` on G1 and `2.359e-14 m` on G2.
- Conclusion: spatial equivariance of the engine under vertex permutation holds to about `1e-11 m` when compared on matching particle identities and transformed spatial coordinates. The frozen `False` rows remain untouched in `a009_r3_equivariance.csv` and are explained by an index-pairing convention mismatch between geometry permutation and material-row identity.

## 7. Determinism check (OBSERVED)

`data/a009_determinism_check.csv` compares 6 runs (`r4_4S_off_g1..g3` and `r4_4S_pos_const_g1..g3`) against fresh `a006` `b0_4S_*` runs with identical physical parameters:
- All 6 rows: `max_x_diff = 0.0`, `max_z_diff = 0.0`, `bit_identical = True`.
- Together with `a008` checks, this confirms bit-exact reproducibility across fresh child processes and across attempts when physical parameters and horizon match.

## 8. Pulse recovery and switch-off behavior (OBSERVED)

From `data/a009_pulse_recovery.csv` and `data/a009_noncompleted_diagnostics.csv`:
- `4S` `pulse_pos` completed the full T=0.4 s horizon on **G2 and G3** (both with matched completed `off` controls). `u` returns to `0` at `t = 0.20 s`.
- Over the 0.2 s interval after switch-off completion (`0.20 s` to `0.40 s`):
  - G2 mean-edge net change decays from `+91.2929 um` at `0.20 s` to `+77.0330 um` at `0.40 s`: observed recovery fraction `0.156200` (**15.62%** decay, about **84.38% residual remaining**).
  - G3 mean-edge net change decays from `+91.2941 um` to `+77.0427 um`: recovery fraction `0.156104` (**15.61%** decay).
  - Mean radius net change decay is `15.34%` on both grids.
  - Half of the net mean-edge shift is **not** recovered within the observed window (`half_net_decay_time_after_0p20_s` is empty on both grids).
  - Reference comparison only (NOT a fitted model): an isolated first-order S-channel relaxation with `tau_S = 1.2 s` would decay `1 - exp(-0.2/1.2) = 15.35%` over the same 0.2 s interval.
- Formal three-grid Section 10 credibility for WP04 pulse recovery is **`UNOBSERVED_MISSING_GRID`** because `w04_4S_pulse_pos_g1` FAILED at `t_last = 0.35130786329507835 s` (`numerical_fault_newton_after_16_extra_bisections`, 2609 substeps, about 0.1513 s of post-switch-off recovery observed on G1). Thus full recovery asymptotics beyond 0.40 s and three-grid recovery credibility are UNRESOLVED.
- `2S2D` `pulse_pos` full-horizon recovery is **UNOBSERVED**: both G1 (`t_last = 0.22236863255500794 s`, 22.4 ms after switch-off completion) and G2 (`t_last = 0.3872948908060789 s`, 187.3 ms after switch-off completion) ended in `numerical_fault_newton_after_16_extra_bisections` before T=0.4 s.
- Long-horizon `w12_4S_pulse_pos_g1` FAILED at the exact same physical time `t = 0.35130786329507835 s` and exact same substep count `2609` as `w04_4S_pulse_pos_g1`, confirming a prefix-intrinsic Newton failure independent of the nominal T=1.2 s loop count.

## 9. Periodic sine results and repeatability (OBSERVED / UNOBSERVED)

- All three `periodic_sine` (`s06`, T=0.6 s) driven runs FAILED with `numerical_fault_newton_after_16_extra_bisections`:
  - `s06_4S_periodic_sine_g1`: `t_last = 0.39990234375000006 s` (just under 2 cycles of period 0.2 s).
  - `s06_4S_periodic_sine_g2`: `t_last = 0.3998646998405456 s` (just under 2 cycles).
  - `s06_2S2D_periodic_sine_g1`: `t_last = 0.14975479306187478 s` (less than 1 full cycle).
- All 7 failed runs in this attempt terminated with `numerical_fault_newton_after_16_extra_bisections` at `q` within `[0.99999845, 1.00004348]` (immediately adjacent to the `q = 1` kink) and minimum node spacing `d_min` in `[0.04999468, 0.05] m`, far above the elastic core distance `core_d = 0.035 m`.
- `data/a009_periodic_cycles.csv` has 0 data rows (and `periodic_cycles_mean_edge` in `a009_summary.json` is empty). Therefore **3-cycle repeatability is UNOBSERVED**.

## 10. Section 10 credibility verdict summary

- `a009_net_credibility.csv` formal verdicts:
  - `R4` (`pos_const` at 50 ms): resolved uniform swelling and resolved shape metrics for mixed compositions as listed above; `UNRESOLVED_WITHIN_UNC` (68 rows across metrics/windows) and `UNRESOLVED_SIGN_FLIP` (135 rows, mostly identically zero symmetric shape metrics or zero net shape components) are reported without overclaiming.
  - `WP04` and `WP12`: every row is `UNOBSERVED_MISSING_GRID` (960 and 384 rows respectively) because required grids failed before completing their horizons.
- Interpretation boundary (`INFERENCE` bounded by `OBSERVED`): within the observed windows, a uniform positive command from exact static rest produces resolved net size growth and (for mixed materials) resolved net directional shape change far above numerical uncertainty; stopping the command after 0.2 s does **not** restore the initial shape on the 0.2 s post-command observation window (only about 15.6% decays by 0.4 s, with much of that consistent in magnitude with slow `tau_S` relaxation). Whether the residual persists indefinitely or eventually relaxes is UNOBSERVED because longer runs hit the `q = 1` Newton kink fault.
