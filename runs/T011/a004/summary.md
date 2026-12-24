# T011 a004 Summary - Q2/Q5 Early-Spin Grid Refinement Analysis (Analysis-Only Retry of a003)

Evidence classes: SOURCE / OBSERVED / DERIVATION / INFERENCE / UNKNOWN. All numbers below are OBSERVED from solver outputs unless marked DERIVATION.

## 1. Scope and lineage
- a003 ran all 8 G4-G7 full 5 ms runs (Q2 and Q5, scheme C, unchanged initial states, materials, velocities, friction, damping, drive u=0) to COMPLETED status and was sealed as a FAILED analysis attempt after `analyze_refinement.py` raised `KeyError 'w0_0'` on substeps CSV (seal OBS E000449, manifest sha256 `4feb002cb0cc8ecb2618a9e07a67f13e5d6c5f9f97164a5a718712367f94de8a`). a003 remains untouched (CORRECTION E000450 confirms transient accidental edit reverted byte-identical).
- a004 copies all 72 raw simulation files and `l3_runs_index.csv` / `g4_prefix_check.csv` from sealed a003 byte-identical (verified at freeze, E000451) and runs only the corrected frozen `src/analyze_refinement.py` (sha256 `65a6c2a156932da55de5386fd4bdfd6468d4dee5f43bdd06daf3c5bfe6763c1b`).
- Harness-only fixes (pre-registered in `pre_registration.md`):
  1. Review substep check uses scalar substeps columns (`t_start, t_end, k, W_drive, D_contact_n, D_contact_t`) and compares spin `w0_0..w3_2` on `*_trajectory.csv` rows with `t <= EARLY_END + 1e-15`.
  2. Common-node count on coarse grid `ta` vs fine grid `tb` (step `s = len(tb)//len(ta)` fixed) corrected to `ncom = min(len(ta), (len(tb)-1)//step + 1)` so the final nominal node is included.
- Physical tolerances, legacy limits, pair pass rule and convergence trend rule are unchanged from a003 pre-registration: `x <= 1e-5`, `v <= 1e-3`, `w <= 1e-2`, `z <= 1e-5` applied to BOTH plain and corrected trapezoidal-weighted (TW) RMS over BOTH the full 5 ms window and the early window `[0, 3.125e-4]` s; a candidate grid requires two consecutive passing adjacent-grid pairs plus early plain-RMS trend (`r_w < 1.0` and each field early plain ratio `<= 1.25`).

## 2. Reproduction and sanity checks (OBSERVED)
- Fresh G4 nominal states vs sealed T010 a014 `l2x_Q2_g4` and `l2x_Q5_g4`: `max_time_diff = 0.0`, `max_state_diff = 0.0` (129 rows each; `data/g4_prefix_check.csv`, inherited from a003).
- Historical G3-G4 early spin plain RMS: Q2 `0.02293385693946001`, Q5 `0.024867374983655047`, matching review E000430 with `abs_diff = 0.0`.
- Fresh G4 early window vs `review_gpt_02` short-window output: 32 substeps and 32 early trajectory rows each, `max_diff = 0.0`, `max_w_traj_diff = 0.0` (exact match).
- Simulation wall/substeps (OBSERVED from a003): Q2 G4/G5/G6/G7 substeps `256/490/960/1900`, engine wall `16.15/25.80/33.04/62.45 s`; Q5 `272/488/915/1768` substeps, `13.67/24.91/31.55/55.94 s`. Cumulative simulation harness wall `263.69 s` vs budget cap `1500 s`; zero budget skips.

## 3. Adjacent-grid pair results (OBSERVED)
Legacy tolerances: x `1e-5`, v `1e-3`, w `1e-2`, z `1e-5`.

### Q2
| Pair | primary_pass | early plain w | early TW w | full plain w | full TW w | max vector dw (time s) | trend check |
|---|---|---|---|---|---|---|---|
| G4-G5 | False (`w_early` fails) | 1.38048e-2 | 1.46422e-2 | 3.64705e-3 | 3.66126e-3 | 0.082815 (3.90625e-5) | - |
| G5-G6 | True | 3.23011e-4 | 3.32913e-4 | 8.90791e-5 | 8.92392e-5 | 0.00265523 (3.90625e-5) | G4-G5->G5-G6 True |
| G6-G7 | True | 1.00459e-4 | 1.02017e-4 | 2.59325e-5 | 2.59572e-5 | 0.00102671 (3.90625e-5) | G5-G6->G6-G7 True |

- Early plain w ratios: G5-G6 / G4-G5 = `0.02340` (steep drop once spin transient resolves on scheme C), G6-G7 / G5-G6 = `0.31101` (< 1).
- All x, v, z plain and TW checks pass on every pair and window. On G6-G7 full window: x plain/TW `6.358e-10 / 6.361e-10`, v `4.085e-7 / 4.089e-7`, z `4.485e-9 / 4.488e-9`.
- `g6_candidate_pass = False`, `g7_candidate_pass = True` -> `status = REFERENCE_ESTABLISHED`, `provisional_reference_grid = 7` (G7, `k = 4.8828125e-6` s base).

### Q5
| Pair | primary_pass | early plain w | early TW w | full plain w | full TW w | max vector dw (time s) | trend check |
|---|---|---|---|---|---|---|---|
| G4-G5 | True | 6.60533e-3 | 7.00600e-3 | 1.74598e-3 | 1.75278e-3 | 0.0501381 (7.8125e-5) | - |
| G5-G6 | True | 6.96270e-4 | 7.17699e-4 | 1.80508e-4 | 1.80856e-4 | 0.00649937 (7.8125e-5) | G4-G5->G5-G6 True |
| G6-G7 | True | 1.96870e-4 | 1.99922e-4 | 5.02467e-5 | 5.02953e-5 | 0.00200448 (2.92969e-5) | G5-G6->G6-G7 True |

- Early plain w ratios: G5-G6 / G4-G5 = `0.10541`, G6-G7 / G5-G6 = `0.28275` (both < 1, smooth convergence).
- On G6-G7 full window: x plain/TW `8.202e-10 / 8.205e-10`, v `5.463e-7 / 5.468e-7`, z `7.852e-9 / 7.855e-9`.
- `g6_candidate_pass = True`, `g7_candidate_pass = True` -> `status = REFERENCE_ESTABLISHED`, `provisional_reference_grid = 7`.

## 4. Events, dissipation and spin peaks (OBSERVED)
- `W_drive = 0.0` everywhere. Early window `[0, 3.125e-4]` s has 0 contact events in both Q2 and Q5 on all four grids.
- Q2 full window: 6 contact-exit events (pair cluster exits near t = `0.0013545` and `0.0016588` s). Normal contact dissipation converges `4.54594e-7` (G4) -> `4.56896e-7` (G5) -> `4.57459e-7` (G6) -> `4.57599e-7` J (G7); tangential dissipation `1.58428e-6 -> 1.58322e-6 -> 1.58293e-6 -> 1.58288e-6` J; response dissipation `3.64521e-4 -> 3.64527e-4` J.
- Q5 full window: 6 contact-exit events (`t = 0.0014407` to `0.0015164` s, max spread across grids < `3e-6` s). Normal dissipation `1.17535e-8` (G4) -> `1.20594e-8` J (G7, ~2.6% shift); tangential `9.24696e-6 -> 9.24681e-6` J; response `2.01756e-4 -> 2.01762e-4` J.
- Peak spin vector magnitude: Q2 `10.6448` (G4) -> `10.64507` (G7) rad/s near `t = 0.00165883` s; Q5 `7.3552` (G4, at `9.77e-6` s) -> `7.9184` rad/s (G7, at `1.22e-6` s). The early G4 peak-time mismatch on Q5 reflects unresolved first-microsecond spin peak at coarse k, consistent with G4-G5 early-w failure risk margin.

## 5. Verdict and limits
- DERIVATION (pre-registered rule applied to OBSERVED RMS values): Under legacy tolerances without relaxation, four-particle early-spin accuracy on original scheme C IS achieved: both Q2 and Q5 establish provisional numerical reference **G7** (`k = 4.8828125e-6` s, local limits `0.003125 / 0.003125 / 3.90625e-5`). For Q2, `g6_candidate_pass` is False because candidate G6 requires consecutive pairs (G4,G5) and (G5,G6), and G4-G5 failed early w; nevertheless both pairs involving G6 (G5-G6 and G6-G7) pass individually, and G6-G7 early w plain RMS is already 1.00459e-4 (99x below tolerance).
- Scope limit: This verdict applies to the four-particle scheme C solver at original Q2/Q5 initial conditions. It does NOT retroactively change T010 A5 INSUFFICIENT entries, T008 `all_layer2_pass=False`, or T009-C `NOT_CONVERGED`, and it does not by itself validate high-spin schemes on arbitrary initial conditions.

## 6. Reproduce
```
cd <repo>/runs/T011/a004
PYTHONDONTWRITEBYTECODE=1 T008_ATTEMPT_ROOT=<abs path to a004> <LOCKED_PYTHON> -B src/analyze_refinement.py
```
(`<LOCKED_PYTHON>` is the locked venv interpreter recorded in the task rules and ledger.)
(Executed with locked interpreter, exit 0, `logs/analysis_exit.txt` = `0`, stderr empty.)
