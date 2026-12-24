# T011 a011 Pre-Registration: Final Visualization, Replay, Handoff, and Manifest Index

## 1. Scope and lineage

- `runs/T011/a011` is the final synthesis and visualization attempt for T011, succeeding the frozen and sealed FAILED synthesis-script attempt `a010` (ledger freeze OBS E000528, FAIL E000531, seal OBS E000533). All `a001` through `a010` directories and all review directories are sealed and remain unmodified.
- Lineage from `a010` to `a011`:
  - `a010` froze cleanly, then its strict post-freeze `src/build_replay.py` exited 1 on a partial FAILED run (`w04_2S2D_pulse_pos_g2`, `D_resp` difference `7.745974607210451e-12`): the script compared cumulative work/dissipation at the last NOMINAL output node `d["t"][-1]` against `summary_core["ledger_totals"]`, which sums ALL substeps in `substeps.csv` through the failure time `t_last = 0.3872948908060789 s` (including tail substeps after the last nominal node). Full-substep sums match `ledger_totals` to 0.0 error.
  - The ONLY code change from `a010` to `a011` in `src/build_replay.py` is that cross-check for non-COMPLETED (partial) runs: it now asserts that the full substep cumulative sum (`np.cumsum` last value) matches `lt[key]` within `max(1e-15, 1e-9*|lt|)` and records the expected tail amount after the last nominal node (`work_ledger_partial_tail_after_last_nominal_max_abs`) separately in the manifest. COMPLETED runs keep the strict nominal-grid check `max(1e-18, 1e-9*|lt|)`. Two text strings (coverage note and manifest key addition) were updated to report these fields accurately. No physics, scenario selection, metric, or figure code changed.
- `a011` performs NO new physics simulations and modifies NO engine or physics code, NO manuscript file, and NO previously sealed attempt or review directory. All outputs derive deterministically from sealed real solver trajectories and sealed analyzer CSVs.

## 2. Pre-freeze development tests (disclosed)

- Predecessor dev test before `a010` (recorded in `logs/dev_test_log.txt`): 31 scenarios on pre-seal `a009` data, `pulse_recovery=True`, `SMOKE_OK scenarios=31 drawCalls=542575 pulseRec=true`; generated dev artifacts deleted before `a010` freeze.
- Pre-freeze end-to-end dev test for `a011` (ledger PLAN E000536, run BEFORE this freeze after `a009` was sealed): executed `src/build_replay.py --dev-nosseal`, `src/build_figures.py`, `node --check data/replay_script.js`, and `node src/smoke_replay.js`. All exited `0` in about 11 s wall:
  - `REPLAY_BUILD scenarios 35 html_mb 16.15 strict=False pulse_recovery=True`
  - `FIGURES_BUILD classes 8 svg_files 20`
  - `SMOKE_OK scenarios=35 drawCalls=837214 pulseRec=true`
  - Manifest values from that dev run: `n_scenarios=35`, `strict_seal_verified=false`, `has_completed_pulse_recovery=true`, `recovery_partial=false`, `work_ledger_crosscheck_max_abs_err=0.0`, `work_ledger_crosscheck_completed_max_abs_err=0.0`, `work_ledger_partial_tail_after_last_nominal_max_abs=3.34709012942173e-11`, `same_vs_mixed_series_count=4`, `credibility_row_count=430`. All 20 dev SVGs were ASCII and well-formed XML with no `nan`/`inf`.
  - Full summary preserved in `logs/pre_freeze_dev_test_log.txt` and per-command stdout/stderr files in `logs/dev_*`.
- ALL generated dev data/HTML/SVG artifacts (`replay.html`, `data/replay_bundle.json`, `data/replay_bundle_manifest.json`, `data/replay_script.js`, `data/figures/`) were deleted before freezing this attempt. Only `src/`, `params/`, `logs/`, and this `pre_registration.md` exist at freeze time.
- Post-freeze execution MUST run WITHOUT `--dev-nosseal` (strict seal verification ON). All source attempts (`a004`, `a005`, `a006`, `a008`, `a009`, and `T010/a014`) are sealed (`a009` sealed in OBS E000525), so strict mode must verify every input CSV/JSON against its sealed `SHA256SUMS.txt` and produce `strict_seal_verified = True`.

## 3. Frozen inputs and hash verification rules

- Frozen local config: `params/replay_figure_config.json`.
- External read-only inputs (paths constructed relative to repository root `REPO = ROOT.parents[2]`, never hardcoded with user-specific prefixes):
  - `runs/T011/a005/params/params4p.json` and `runs/T011/a005/params/stab_params.json` for `X0` and physical constants (`h = 0.025 m`, `lam = 0.12`, `core_d = 0.035 m`); cross-checked that `X0` matches `runs/T011/a009/params/a009_params.json`.
  - `runs/T011/a006/data/r12_runs_index.csv` and `runs/T011/a006/params/r12_params.json` (`signals` and `comps`).
  - `runs/T011/a008/data/a008_runs_index.csv` and `runs/T011/a008/data/a008_net_credibility.csv`.
  - `runs/T011/a009/data/a009_runs_index.csv`, `runs/T011/a009/data/a009_net_credibility.csv`, and `runs/T011/a009/params/a009_params.json` (`signals`, `comps`).
  - For every bundled run: `data/runs/<run_id>_nominal_states.csv`, `data/runs/<run_id>_substeps.csv`, `data/runs/<run_id>_summary_core.json` (if present), and `data/slot_specs/<run_id>.json`.
  - T010 natural-relaxation reference: `runs/T010/a014/data/runs/l2x_Q4_S0_g4_nominal_states.csv` (`u = 0` natural relaxation) and `l2x_Q4_S1_g4_nominal_states.csv` (`S1` driven reference for net curve).
  - Spin convergence: `runs/T011/a004/data/refinement_metrics.csv` (`field == "w"`, `window == "early"`, `pair` in `G4-G5`, `G5-G6`, `G6-G7`, `case` in `Q2`, `Q5`).
- In strict mode (`strict = True`), `verify_file` requires every such input file to have a matching entry in that attempt's sealed `SHA256SUMS.txt` and requires exact sha256 equality. Missing manifest entry or hash mismatch raises an error and exits nonzero.
- `data/code_hashes.json` is a flat mapping `{relative_posix_path: sha256_hex}` over `pre_registration.md`, all `src/*` files (`.py` and `.js`), and `params/*.json`. Byte-identical copies stored under `code_snapshot/`. Both are included in the final `SHA256SUMS.txt`.

## 4. Trajectory selection and pairing rules (frozen)

- Only runs listed in sealed indices (`a006`, `a008`, `a009`) are considered. `COMPLETED` index rows enter full runs after confirming `summary_core.json` status is `COMPLETED`. Non-COMPLETED rows enter `partial_runs` only if real `nominal_states.csv` and `substeps.csv` exist, carrying `t_last_obs` and `failure_reason`, and are never labelled COMPLETED.
- Exact `u_spec` comes from `data/slot_specs/<run_id>.json` (`case_j["u_spec"]`), cross-checked against `a009_params.json` / `r12_params.json` signal tables (never guessed by signal name). Material rows `c` are cross-checked against `comps` tables; display colors and S/D labels derive from comparing each `c` row to `MS = [0.5, 0.8, 1.2, 1.0]` and `MD = [0.5, 0.5, 0.6, 2.0]` (D = orange `#e8862b`, S = blue `#2b78c5`).
- Pairing driven (`on`) with undriven (`off`):
  - Requires a COMPLETED `off` in the SAME attempt with identical `(comp, geometry, grid, T)` (`T` within `1e-12 s`).
  - Common prefix length `n = min(len(t_on), len(t_off))` with assertion `max|t_on[:n] - t_off[:n]| <= 1e-12 s`; identical common node indices `ii` (cap `sample_cap_scenario = 320`, keeping first and last) used for positions, radii, `z`, and curves.
  - Partial (`PARTIAL_<status>`) `on` runs carry explicit status, failure reason, and last recorded time `t_end` in label and `source_note`, stopping at the last recorded common node (never extrapolated).
- Bundled scenario preference order (deduplicated by `(attempt, run_id)`): Stage A T=0.05 s `pos_const` for `4S` and `2S2D` on all completed grids; any COMPLETED `neg_const` if present (none exist: all 6 attempted `neg_const` rows are FAILED or WALL_TIMEOUT_ABORT, stated in `coverage_notes`); H02/H12 `pos_const` if completed; R4 `3S1D`, `1S3D`, `4D` `pos_const`; R3 `Xrot` and `Xperm_pos` `pos_const`; COMPLETED `pulse_pos` (`4S` and `2S2D` T=0.4, `4S` T=1.2) and `periodic_sine` if completed; PLUS up to 4 real partial `pulse_pos` runs with `t_last_obs >= 0.05 s` preferring those past `0.20 s`, explicitly labelled partial.
- `same_vs_mixed`: finest common grid `g` in `(3, 2, 1)` with Stage A T=0.05 s `X0` `4S` and `2S2D` `pos_const` and matched `off` all COMPLETED (expected G3 from `a008`); common indices cap `sample_cap_same_mixed = 1200`; 4 series (on-initial and net on-off for both) with max off drift in `sm_note`.

## 5. Metrics and formulas (frozen)

- Mean edge `me = (1/6) sum_{i<j} ||x_i - x_j||_2`; `mean_r_delta` = mean of `h*(exp(lam*z_i) - 1)`; `scale = me/me(t0) - 1`.
- Signed volume `V` of `X0` is negative (`V0 < 0`) and signed `H = 3V/A_base` is negative. Both signed values and `V_abs` (absolute volume) are provided and explicitly labelled so swelling (`V_abs` and `|H|` increasing) is never misread as shrinking.
- Shape change after removing global scale:
  - `shape_dev_um(t) = kabsch_rms((x(t)-centroid)/me(t), (x0-centroid)/me(t0)) * me(t0) * 1e6` (Kabsch with proper rotation `det = +1`, removes translation, rotation, and uniform scale).
  - `net_shape_dev_um(t) = kabsch_rms(x_on_c(t)/me_on(t), x_off_c(t)/me_off(t)) * me_off(t0) * 1e6`.
- Section 10 credibility table is rendered verbatim from sealed `a008_net_credibility.csv` and `a009_net_credibility.csv` filtered to `stat == "end"` and `metric` in `cred_table_metrics` (`mean_edge`, `mean_r_delta`, `shape_dev_norm`, `scale`, `e01_minus_e23`):
  - `DeltaY_drive(t) = Y_on(t) - Y_off(t)` at identical physical times on >=3 grids; `E_grid21 = |net2-net1|`, `E_grid32 = |net3-net2|`, `E_off` = max off drift on G2/G3, `E_fp = 64*eps*scale_ref`; `U_num = max(E_grid32, E_off, E_fp)` (estimate, NOT strict bound); `credible_net = sign_fine_ok and |net3| > U_num`; exploratory pre-registered `screen_10x` (`|net3| > 10*U_num`) labelled non-strict.
  - Interpretation note: `UNRESOLVED_*` means unresolved net drive (for identically zero symmetric shape metrics `net3*net2 > 0` fails, giving `UNRESOLVED_SIGN_FLIP`), NOT proof of zero physical effect. `UNOBSERVED_MISSING_GRID` means a required grid did not complete the horizon.
- Cumulative `W_drive` and `D_resp` from substep cumsum at nominal times via `searchsorted` cross-checked against `summary_core["ledger_totals"]`:
  - COMPLETED: `abs(arr[-1] - lt[key]) <= max(1e-18, 1e-9*|lt|)`.
  - Non-COMPLETED partial: `abs(cumsum_all_substeps[-1] - lt[key]) <= max(1e-15, 1e-9*|lt|)` and expected tail after last nominal node recorded as `work_ledger_partial_tail_after_last_nominal_max_abs`.

## 6. Magnification and true-scale rules (frozen)

- Left replay canvas of Card 2 only:
  - True-scale mode: `p_draw = p_off + (p_on - p_off)` (`M_pos = 1`) and `r_draw_on = r_on` (`M_r = 1`).
  - Magnified net-position mode: `p_draw = p_off + M_pos*(p_on - p_off)` (or on Kabsch-aligned positions when `Remove rigid translation and rotation` is checked), and `r_draw_on = h + M_r*(r_on - h)` with selector `M_r`.
  - Dashed grey ghost wireframe (toggle) draws `off` wireframe on the left canvas.
- Right replay canvas, ALL numerical tables, and ALL line charts always use true physical values (`M_pos = 1`, `M_r = 1`).
- Camera-only auto-fit (`computeScale`) adjusts pixels-per-meter uniformly to keep spheres in view, draws an exact physical scale bar, and states camera scale on the banner. Green banner declares TRUE SCALE when `M_pos = 1` and `M_r = 1`; yellow MAGNIFIED banner states exact `M_pos` and `M_r` factors otherwise.
- Static SVGs: `draw_tet_svg` centers each geometry at its own centroid, draws an exact 10 mm scale bar at the drawing scale, and prints magnification factors in banners. `fig01a` and `fig02a` are TRUE SCALE (`M_pos=1`, `M_r=1`); `fig02b` states `M_pos=2000` (`M_r=1`); `fig02c` states `M_r=1000` (`M_pos=1`) with explicit note that visual circle overlap at large `M_r` is a display magnification artifact.

## 7. Section 12 eight required visualization classes

1. Initial compressed vs static equilibrium (`fig01a_initial_vs_equilibrium_TRUE_SCALE.svg`, `fig01b_natural_relaxation_S0_G4.svg`, `fig01c_net_command_S1_minus_S0_G4.svg`; replay Card 1 `cvInitEq` and `cvNat`).
2. Synchronous driven vs undriven replay (`replay.html` Card 2 controls `scenSel`, `btnPlay`, `speedSel`, `timeSlider`, `chkAligned`, `chkGhost`, `posModeSel`, `magSel`, `radMagSel`, `zoomSel`; `fig02a/b/c` for `4S` and `2S2D`).
3. Radius change vs center-position change (`fig03a_*_radius_vs_center_on_change.svg` and `fig03b_*_net_radius_vs_net_center.svg`; replay Card 3 two canvases).
4. Same vs mixed material mean edge change (`fig04_same_vs_mixed_mean_edge.svg`, `fig04_note.txt`; replay Card 4).
5. Shape change after removing global scale (`fig05_*_shape_change_scale_removed.svg`; replay Card 5).
6. Net drive effect vs time (`fig06_4S_net_mean_edge_grids.svg`, `fig06_2S2D_net_mean_edge_grids.svg`; replay Card 6 `netMetricSel` with 7 metrics including `net_V_abs_um3` and signed `net_V_um3`/`net_H_um`).
7. Recovery after switch-off, only if executed (`fig07_recovery_after_switch_off.svg`, `fig07_note.txt`; replay Card 7 `chRec` with dashed line at `t_off = 0.20 s`):
   - Tier 1 (expected here): COMPLETED full-horizon `pulse_pos` with matched COMPLETED `off` (sorted `4S` first, largest T, highest grid -> expected `w04_4S_pulse_pos_g3` T=0.4 s G3 with `w04_4S_off_g3`).
   - Tier 2 (fallback): real PARTIAL pulse past `0.205 s`, truncated at last node, labelled partial and UNRESOLVED long-term, never extrapolated.
   - Tier 3 (fallback): explicit `UNOBSERVED` notice SVG, never synthesized.
8. Q2/Q5 early-spin convergence (`fig08_Q2_Q5_early_spin_convergence.svg` and replay Card 8 `chSpin`): log y scale, red dashed line at `w = 0.01`, x ticks at 1, 2, 3 labelled `G4-G5`, `G5-G6`, `G6-G7`, point markers enabled.

## 8. Post-freeze execution commands and acceptance criteria

Working directory: `runs/T011/a011`. Environment: `PYTHONDONTWRITEBYTECODE=1`, `T008_ATTEMPT_ROOT=<absolute a011 dir>`, `<LOCKED_PYTHON>` = locked T002 a003 venv Python. `node` on PATH.

Commands (stdout/stderr and exit codes recorded under `logs/`):
1. `<LOCKED_PYTHON> -B src/build_replay.py` (NO `--dev-nosseal`).
   - Expected exit 0; stdout `REPLAY_BUILD scenarios 35 html_mb ~16 strict=True pulse_recovery=True` (scenario count expected 35, exact count recorded from run).
   - `data/replay_bundle_manifest.json` must have `strict_seal_verified == true`, `has_completed_pulse_recovery == true`, `recovery_partial == false`, `work_ledger_crosscheck_completed_max_abs_err <= 1e-18`, `work_ledger_crosscheck_max_abs_err <= 1e-15`, `same_vs_mixed_series_count == 4`, non-empty `credibility_row_count`.
2. `<LOCKED_PYTHON> -B src/build_figures.py`
   - Expected exit 0; stdout `FIGURES_BUILD classes 8 svg_files 20`; `figures_index.json` has `n_classes == 8`; all SVGs ASCII, well-formed XML, no `nan`/`inf`.
3. `node --check data/replay_script.js` -> exit 0.
4. `node src/smoke_replay.js` -> exit 0, stdout contains `SMOKE_OK` and `pulseRec=true`.
5. ASCII checks on `replay.html`, bundle JSON, script JS, SVGs, and written markdown docs; `data/code_hashes.json` all 9 entries unchanged post-run.

After successful execution:
- Write English `summary.md` (this attempt summary), English `handoff.md` with EXACTLY the 8 `WORKBUDDY.md` `##` headings (`Question`, `Source`, `Method`, `Expected vs observed`, `First discrepancy`, `Reproduce`, `Evidence`, `Question for Omar`), and `manifest_index.md` indexing `runs/T011/a001` through `runs/T011/a011` (read-only verified file counts, statuses, lineage including `a010`->`a011` script cross-check fix, `SHA256SUMS.txt` sha256 values, plus cross-references to sealed T010 `a014` and T010 GPT reviews and review manifests). All pure ASCII, no hardcoded user-specific paths (`<LOCKED_PYTHON>` and `<repo>` placeholders).
- Build final relative `SHA256SUMS.txt` (excluding `SHA256SUMS.txt` itself and `__pycache__`), verify `(cd runs/T011/a011 && sha256sum -c SHA256SUMS.txt)` with 0 failures and exact file-set match, and log final seal OBS with file count and manifest sha256.
- Log ONE standalone `python -B ledger.py add WB T011 READY_FOR_REVIEW "..."` command, then STOP all ledger and execution work (do NOT stop `ledger.py serve`, do NOT start any next experiment). Deliver `handoff.md` and `replay.html` from `a011` to Philip with plain-Chinese answers to the 12 Section 14 questions tagged with the four required Chinese evidence-class labels (in the Chinese chat reply only, never in ASCII research files).
