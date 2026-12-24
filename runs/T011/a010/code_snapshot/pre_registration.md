# T011 a010 Pre-Registration: Final Visualization, Replay, Handoff, and Manifest Index

## 1. Scope and nature of attempt

- `runs/T011/a010` is the final synthesis and visualization attempt for T011. It performs NO new physics simulations and modifies NO engine or physics code, NO manuscript file, and NO previously sealed attempt or review directory.
- All outputs are derived deterministically from sealed real solver trajectories and sealed analyzer CSVs produced in earlier attempts (`a004`, `a005`, `a006`, `a008`, `a009`, and sealed T010 `a014`), verified by their sealed `SHA256SUMS.txt` manifests.
- Pure Python standard library + numpy + pure-Python SVG/Canvas rendering only; `node` (v22) is used solely for static JavaScript syntax checking and a headless DOM/Canvas smoke test of the generated `replay.html`. No new dependencies are installed.

## 2. Pre-freeze development test disclosure

- Before freezing this attempt, the scripts in `src/` were tested with the explicit pre-freeze-only flag `--dev-nosseal` and with headless `node` smoke tests. At that time `a009` was not yet sealed (and its index initially contained non-COMPLETED rows on disk); the dev run bundled 31 scenarios, produced real COMPLETED pulse recovery curves from completed `4S` G2/G3 pulse runs (`pulse_recovery=True`), had `work_ledger_crosscheck_completed_max_abs_err = 0.0` (max abs error `0.0` on all COMPLETED runs), and passed `node --check` and `smoke_replay.js` (`SMOKE_OK scenarios=31 drawCalls=542575 pulseRec=true`). All 20 dev SVGs were well-formed XML without `nan` or `inf`.
- Full details of that dev run (including its dev manifest JSON) are preserved in `logs/dev_test_log.txt`.
- ALL generated dev artifacts (`replay.html`, `data/replay_bundle.json`, `data/replay_bundle_manifest.json`, `data/replay_script.js`, and `data/figures/`) were deleted before freezing. Only `src/`, `params/`, `logs/dev_test_log.txt`, and this `pre_registration.md` remain at freeze time.
- Post-freeze execution MUST run WITHOUT `--dev-nosseal` (strict seal verification ON), so that `strict_seal_verified = True` and every input trajectory/parameter/analyzer CSV is hash-checked against the corresponding sealed `SHA256SUMS.txt` (`a004`, `a005`, `a006`, `a008`, `a009`, `T010/a014`). `a009` was sealed in ledger OBS E000525 before this freeze.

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
- In strict mode (`strict = True`), `verify_file` requires every such input file to have a matching entry in that attempt's sealed `SHA256SUMS.txt` and requires exact sha256 equality. If a manifest entry is missing or a hash mismatches, the build raises an error and exits nonzero.
- In `code_hashes.json`, flat mapping `{relative_posix_path: sha256_hex}` over `pre_registration.md`, all `src/*` files (`.py` and `.js`), and `params/*.json`. Byte-identical copies stored under `code_snapshot/`. `code_snapshot` and `code_hashes.json` are themselves included in the final `SHA256SUMS.txt`.

## 4. Trajectory selection and pairing rules (frozen)

- Only runs listed in sealed indices (`a006`, `a008`, `a009`) are considered. `COMPLETED` index rows are eligible as full runs after confirming `summary_core.json` status is `COMPLETED`. Non-COMPLETED rows are never presented as completed runs; they enter `partial_runs` only if real `nominal_states.csv` and `substeps.csv` exist, and carry `t_last_obs` and `failure_reason`.
- Exact `u_spec` comes from `data/slot_specs/<run_id>.json` (`case_j["u_spec"]`), cross-checked against `a009_params.json` / `r12_params.json` signal tables (never guessed by signal name). Material rows `c` are cross-checked against `comps` tables; display colors and S/D labels are derived from comparing each `c` row to `MS = [0.5, 0.8, 1.2, 1.0]` and `MD = [0.5, 0.5, 0.6, 2.0]` (D = orange `#e8862b`, S = blue `#2b78c5`).
- Pairing driven (`on`) with undriven (`off`) control:
  - COMPLETED `on` requires a COMPLETED `off` in the SAME attempt with identical `(comp, geometry, grid, T)` (`T` within `1e-12 s`).
  - Common prefix length `n = min(len(t_on), len(t_off))` and assertion `max|t_on[:n] - t_off[:n]| <= 1e-12 s`; identical common node indices `ii` (subsampled with cap `sample_cap_scenario = 320`, always retaining first and last indices) are used for positions, radii, `z`, and derived curves so no interpolation mismatch is introduced.
  - Partial (`PARTIAL_<status>`) `on` runs are labelled explicitly with their status, failure reason, and actual last recorded physical time `t_end = t_last_obs`, and are truncated at the last recorded node (never extrapolated).
- Curated preference order for bundled scenarios (deduplicated by `(attempt, run_id)`): Stage A T=0.05 s `pos_const` for `4S` and `2S2D` on all grids; any COMPLETED `neg_const` if present; H02/H12 `pos_const` if completed; R4 `3S1D`, `1S3D`, `4D` `pos_const`; R3 `Xrot` and `Xperm_pos` `pos_const`; COMPLETED `WP04`/`WP12` `pulse_pos` and `WS06` `periodic_sine` runs; PLUS up to 4 real partial `pulse_pos` runs with `t_last_obs >= 0.05 s` (preferring those reaching past `0.20 s`) explicitly labelled partial.
- `same_vs_mixed` (Section 12 item 4): finest common grid `g` in `(3, 2, 1)` where Stage A T=0.05 s `X0` `4S` and `2S2D` `pos_const` and their matched `off` are all COMPLETED; uses common indices capped at `sample_cap_same_mixed = 1200` and plots on-initial and net on-minus-off mean edge changes, with max off drift stated in `sm_note`.

## 5. Metrics and formulas (frozen)

- Mean edge `me = (1/6) sum_{i<j} ||x_i - x_j||_2`. `mean_r_delta` = mean of `h*(exp(lam*z_i) - 1)` (radius change from initial `h`). `scale` = `me / me(t0) - 1`.
- Volume: signed volume `V` of `X0` is negative (`V0 < 0`) and signed `H = 3V/A_base` is negative. Both signed values and `V_abs` (absolute volume) are provided and explicitly labelled in the UI so a swelling (`V_abs` and `|H|` increasing) is never misread as shrinking.
- Shape change after removing global scale:
  - `shape_dev_um(t) = kabsch_rms(x_c(t)/me(t), x0_c/me(t0)) * me(t0) * 1e6`, where `_c` subtracts the centroid and `kabsch_rms` finds the optimal proper rotation (`det = +1` Kabsch) and RMS residual between the scale-normalized configurations. Removes translation, rotation, and uniform scale.
  - `net_shape_dev_um(t) = kabsch_rms(x_on_c(t)/me_on(t), x_off_c(t)/me_off(t)) * me_off(t0) * 1e6`.
- Net drive credibility (Section 10) values shown in the bottom table are taken verbatim (not recomputed) from sealed `a008_net_credibility.csv` and `a009_net_credibility.csv` filtered to `stat == "end"` and `metric` in `cred_table_metrics` (`mean_edge`, `mean_r_delta`, `shape_dev_norm`, `scale`, `e01_minus_e23`):
  - `DeltaY_drive(t) = Y_on(t) - Y_off(t)` at identical physical times on 3 grids; `E_grid21 = |net2-net1|`, `E_grid32 = |net3-net2|`; `E_off` = max off drift on G2/G3; `E_fp = 64*eps*scale_ref`; `U_num = max(E_grid32, E_off, E_fp)` (an uncertainty estimate, NOT a strict bound); `credible_net = sign_fine_ok and |net3| > U_num`. Exploratory pre-registered `screen_10x` (`|net3| > 10*U_num`) is labelled non-strict.
  - Interpretation note included in UI and handoff: `UNRESOLVED_*` means unresolved net drive under this criterion (for identically zero symmetric shape metrics, `net3*net2 > 0` fails giving `UNRESOLVED_SIGN_FLIP`), NOT proof of zero physical effect. `UNOBSERVED_MISSING_GRID` means one or more required grids did not complete the horizon.
- Cumulative drive work `W_drive` and dissipation `D_resp` are computed by cumulative sums of substep columns evaluated at nominal times via `searchsorted` and cross-checked against `summary_core.json` `ledger_totals`: strict tolerance `max(1e-18, 1e-9*|lt|)` for COMPLETED runs, and looser documented tolerance `max(1e-14, 1e-5*|lt|)` for partial FAILED runs (terminal substep accounting extends past summary ledger cutoff). Both max errors are recorded in `replay_bundle_manifest.json`.

## 6. Magnification and true-scale rules (frozen)

- Left replay canvas of Card 2 only:
  - True-scale position mode: `p_draw = p_off + (p_on - p_off)` (`M_pos = 1`) and `r_draw_on = r_on` (`M_r = 1`).
  - Magnified net-position mode: `p_draw = p_off + M_pos*(p_on - p_off)` (or on Kabsch-aligned configurations when `Remove rigid translation and rotation` is checked: `p_draw = p_off0 + M_pos*(p_on0 - p_off0)` where `p_off0`, `p_on0` are Kabsch-aligned centered positions mapped to common origin), and `r_draw_on = h + M_r*(r_on - h)` with `M_r` chosen from the Radius magnification selector.
  - Dashed grey ghost wireframe (when enabled) draws `off` positions/edges on the left canvas for visual comparison.
- Right replay canvas of Card 2, ALL numerical tables, and ALL line charts always use `M_pos = 1` and `M_r = 1` (true physical values, no position or radius magnification).
- Camera-only auto-fit (`computeScale`) may adjust screen pixels-per-meter uniformly to keep spheres in view and draws an exact physical scale bar and states the camera scale on the canvas banner. A prominent green banner declares TRUE SCALE when `M_pos = 1` and `M_r = 1`, and a yellow MAGNIFIED banner states exact `M_pos` and `M_r` factors otherwise, explicitly warning not to confuse magnified separation with physical motion.
- Static figure classes:
  - Class 1 (`fig01a`): initial compressed TET vs `X0` drawn at TRUE SCALE (`M_pos = 1`, `M_r = 1`), with `core_d = 0.035 m` note; `fig01b` natural relaxation S0 G4; `fig01c` net command effect `S1 - S0` G4.
  - Class 2 per composition (`4S`, `2S2D`): `fig02a` end state at TRUE SCALE with off ghost; `fig02b` net-position magnification `M_pos = 2000` (`M_r = 1`) stated in banner; `fig02c` radius-change magnification `M_r = 1000` (`M_pos = 1`) with explicit note that visual circle overlap at large `M_r` is a display magnification artifact (physical pair distances checked separately).
  - All `draw_tet_svg` views center each geometry at its own centroid (removes pure rigid translation in projection), draw an exact 10 mm scale bar at the drawing scale, and print exact magnification factors in the banner.

## 7. Section 12 eight required visualization classes (all from real data)

1. Initial compressed vs static equilibrium (`fig01a`, `fig01b`, `fig01c` + replay Card 1 canvases `cvInitEq` and `cvNat`).
2. Synchronous driven vs undriven replay (`replay.html` Card 2 with `timeSlider`, `Play/Pause`, `Speed`, Kabsch align toggle, off ghost toggle, true/magnified modes; `fig02a/b/c`).
3. Independent radius change vs center position change (`fig03a` on-run change and `fig03b` net on-minus-off change so small net curves are not squashed; replay Card 3 two canvases).
4. Same material (`4S`) vs mixed material (`2S2D`) mean edge change (`fig04_same_vs_mixed_mean_edge.svg`, `fig04_note.txt`, replay Card 4).
5. True shape change after removing global scale (`fig05_<comp>_shape_change_scale_removed.svg` for `4S` and `2S2D`, replay Card 5 `shape_dev_um` and `net_shape_dev_um`).
6. Net drive effect vs time (`fig06_<comp>_net_mean_edge_grids.svg` for G1/G2/G3, replay Card 6 `netMetricSel` with `net_mean_edge_um`, `net_center_disp_um`, `net_mean_r_delta_um`, `net_e01_e23_um`, `net_V_abs_um3`, `net_V_um3`, `net_H_um`).
7. Recovery after switch-off, if executed (`fig07_recovery_after_switch_off.svg`, `fig07_note.txt`, replay Card 7 `chRec` with grey dashed vertical line at `t_off = 0.20 s`):
   - Tier 1: COMPLETED full-horizon `pulse_pos` with matched COMPLETED `off` at same T and grid (sort preference `4S` first, then largest T, then highest grid index -> expected `w04_4S_pulse_pos_g3` T=0.4 s on G3 paired with `w04_4S_off_g3`).
   - Tier 2 (only if no full-horizon pair exists): real partial pulse runs with `t_last_obs > 0.205 s` and matching off covering `t_last_obs`, curve stops at `t_last_obs`, explicitly labelled partial, never extrapolated, long-term recovery explicitly marked UNRESOLVED.
   - Tier 3 (if neither exists): explicit `UNOBSERVED` notice SVG and text; never synthesize a recovery curve.
8. Q2/Q5 early-spin convergence with tolerance (`fig08_Q2_Q5_early_spin_convergence.svg`, log y scale, red dashed horizontal tolerance line `w = 0.01`, explicit x ticks 1/2/3 labelled `G4-G5`/`G5-G6`/`G6-G7`, markers on points; replay Card 8 `chSpin`).

## 8. Post-freeze execution commands and acceptance criteria

Working directory: `runs/T011/a010`. Environment: `PYTHONDONTWRITEBYTECODE=1`, `T008_ATTEMPT_ROOT=<absolute a010 dir>`, interpreter `<LOCKED_PYTHON>` (locked T002 a003 `.venv/Scripts/python.exe`). Node available on PATH (`node` v22).

Commands (each logged with stdout/stderr files and exit codes under `logs/`):
1. `<LOCKED_PYTHON> -B src/build_replay.py` (NO `--dev-nosseal`).
   - Expected stdout: `REPLAY_BUILD scenarios <N> html_mb <M> strict=True pulse_recovery=True`.
   - Expected exit 0; `data/replay_bundle_manifest.json` has `strict_seal_verified == true`, `has_completed_pulse_recovery == true`, `recovery_partial == false`, `work_ledger_crosscheck_completed_max_abs_err <= 1e-18`, `same_vs_mixed_series_count == 4`, non-empty `credibility_row_count`.
2. `<LOCKED_PYTHON> -B src/build_figures.py`
   - Expected exit 0 and `figures_index.json` with `n_classes == 8` (8 required classes present), all SVGs pure ASCII and well-formed XML (`xml.etree.ElementTree.parse`), no `nan`/`inf` tokens.
3. `node --check data/replay_script.js` -> exit 0.
4. `node src/smoke_replay.js` -> exit 0, stdout contains `SMOKE_OK` and `pulseRec=true`, exercising scenario switching, Kabsch align, true/magnified modes, slider, all 7 `netMetricSel` values, Play/Pause ticks, `natSlider`, absence of `NaN`/`undefined` in DOM text/HTML, non-empty `recNote`, and tables present.
5. ASCII verification of `replay.html`, `data/replay_bundle.json`, `data/replay_script.js`, all `data/figures/*`, `summary.md`, `handoff.md`, `manifest_index.md`.

After successful execution and verification:
- Write English `summary.md` (this attempt summary), English `handoff.md` with EXACTLY the 8 `WORKBUDDY.md` `##` headings (`Question`, `Source`, `Method`, `Expected vs observed`, `First discrepancy`, `Reproduce`, `Evidence`, `Question for Omar`), and `manifest_index.md` indexing all `runs/T011/a001` through `a010` (read-only verified file counts, statuses, lineage, `SHA256SUMS.txt` sha256 values, plus cross-references to sealed T010 `a014` and T010 GPT reviews). All pure ASCII with no hardcoded user-specific paths (`<LOCKED_PYTHON>` and `<repo>` placeholders used in commands).
- Build final relative `SHA256SUMS.txt` (excluding `SHA256SUMS.txt` itself and `__pycache__`), verify via `(cd runs/T011/a010 && sha256sum -c SHA256SUMS.txt)` with 0 failures and exact file-set match, and log final seal OBS with file count and manifest sha256.
- Log ONE standalone `python -B ledger.py add WB T011 READY_FOR_REVIEW "..."` command, then STOP all ledger and execution work (do NOT stop `ledger.py serve`, do NOT start any next experiment). Deliver `handoff.md` and `replay.html` to Philip with plain-Chinese answers to the 12 Section 14 questions tagged with the four required Chinese evidence-class labels (observed fact, verified mathematical derivation, reasonable inference, unresolved problem; those Chinese tags appear only in the Chinese chat reply to Philip, never in ASCII research files).
