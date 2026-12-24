# T011 a011 Summary: Final Visualization, Replay, and Handoff Synthesis

## 1. Role and status

- `runs/T011/a011` is the final synthesis and visualization attempt of T011. It runs no new physics simulations and modifies no engine/physics code, manuscript, or previously sealed directory.
- Lineage: succeeds `a010` (frozen synthesis script failed on a partial-run ledger comparison convention and was sealed unchanged as FAILED, ledger E000531 / E000533). The only code change in `src/build_replay.py` is verifying partial non-COMPLETED runs by comparing the full substep cumulative sum with `summary_core["ledger_totals"]` (tolerance `max(1e-15, 1e-9*|lt|)`) and recording the expected post-last-nominal-node tail separately. COMPLETED runs retain the strict check `max(1e-18, 1e-9*|lt|)`. All other scripts and config are byte-identical to `a010`.

## 2. Freeze and strict execution record (all verified)

- Pre-freeze end-to-end dev test (ledger PLAN E000536, disclosed in `pre_registration.md` and `logs/pre_freeze_dev_test_log.txt`): `--dev-nosseal` run produced 35 scenarios, `pulse_recovery=True`, `work_check_max_err = 0.0`, `FIGURES_BUILD classes 8 svg_files 20`, `SMOKE_OK scenarios=35 drawCalls=837214 pulseRec=true` in ~11 s. All generated dev data/HTML/SVGs were deleted before freeze.
- Frozen artifacts:
  - `pre_registration.md` sha256 `95a489088bf8f303f3b774665632bb46d6f7c0e74123b745093cddd43b43a0e0`
  - `params/replay_figure_config.json` sha256 `28237700df987d513ffc22f5ecf9d6d4f25290a7928aed653fafa64a746cfeb8`
  - `data/code_hashes.json` sha256 `0d76cdaa6e670798134ff17f2285639bfef5e67fe4c6ecf11cb80feaf365728d` (9 flat entries, byte-equal to `code_snapshot/`, all 9 re-verified unchanged after post-freeze run). Freeze receipt: ledger OBS E000539.
- Strict post-freeze run (ledger PLAN E000540, results OBS E000542), cwd `runs/T011/a011`, `PYTHONDONTWRITEBYTECODE=1`, locked venv Python `-B`:
  - `src/build_replay.py` (no `--dev-nosseal`): exit `0`, stderr `0` bytes, stdout `REPLAY_BUILD scenarios 35 html_mb 16.15 strict=True pulse_recovery=True`.
  - `src/build_figures.py`: exit `0`, stderr `0` bytes, stdout `FIGURES_BUILD classes 8 svg_files 20`.
  - `node --check data/replay_script.js`: exit `0`, stderr `0` bytes.
  - `node src/smoke_replay.js`: exit `0`, stderr `0` bytes, stdout `SMOKE_OK scenarios=35 drawCalls=837214 pulseRec=true`.
  - Post-run verification: exit `0`, `POSTFREEZE_VERIFY_OK svgs=20 classes=8 cred_rows=430 code_hashes=9`. All 20 SVGs are pure ASCII, parse cleanly with `xml.etree.ElementTree`, and contain no `nan` or `inf`. `figures_index.json` has `n_classes = 8` covering classes 1 through 8. Zero `__pycache__` anywhere in `a011`. Total wall time 11 s.

## 3. Integrity and real-data guarantees in `replay.html`

- `data/replay_bundle_manifest.json` confirms:
  - `strict_seal_verified = true`: every bundled trajectory CSV, substeps CSV, summary JSON, slot spec, parameter JSON, analyzer credibility CSV, and T010 reference CSV was sha256-checked against the sealed `SHA256SUMS.txt` of its source attempt (`a004`, `a005`, `a006`, `a008`, `a009`, and `runs/T010/a014`).
  - `work_ledger_crosscheck_max_abs_err = 0.0` and `work_ledger_crosscheck_completed_max_abs_err = 0.0`: cumulative drive work and dissipation match engine ledger totals to 0.0 on every bundled run when evaluated over matching substeps. Expected tail work/dissipation after the last nominal node on partial runs is `3.34709012942173e-11 J` (recorded separately, not hidden).
  - `has_completed_pulse_recovery = true`, `recovery_partial = false`: Item 7 recovery uses the real COMPLETED full-horizon `w04_4S_pulse_pos_g3` (T=0.4 s, G3) paired with COMPLETED `w04_4S_off_g3` (from sealed `a009`). It shows net mean-edge residual `+91.294 um` at switch-off completion (`t = 0.20 s`) and `+77.043 um` at `t = 0.40 s` (15.61% decay over 0.2 s, ~84% remaining), with the `u=0` reference line at `0.20 s`. Nothing is synthesized.
  - `same_vs_mixed_series_count = 4` on Stage A G3 (`max off mean-edge drift = 0.000e+00 um`), `credibility_row_count = 430` verbatim endpoint Section 10 rows from sealed `a008` and `a009`.
- Scenarios in the bundle (35 total, deduplicated by `(attempt, run_id)`): COMPLETED Stage A `pos_const` on multiple grids (`4S`, `2S2D`), H02/H12 `pos_const` where completed (including G1 1.2 s runs, explicitly labelled by grid and T), R4 `3S1D`/`1S3D`/`4D` `pos_const`, R3 `Xrot` and `Xperm_pos` `pos_const`, COMPLETED `4S` pulse runs, plus 4 explicitly labelled PARTIAL pulse runs (stopping at last recorded node, tagged `PARTIAL_FAILED` with failure reason and cutoff time, never extrapolated). `neg_const` has 0 COMPLETED runs and is explicitly flagged in `coverage_notes` (not silently substituted).

## 4. Visualization inventory (all 8 Section 12 classes present)

In `data/figures/` (20 SVG files, all real-trajectory based, magnification factors and scale bars explicit):
- Class 1: `fig01a_initial_vs_equilibrium_TRUE_SCALE.svg` (true scale), `fig01b_natural_relaxation_S0_G4.svg`, `fig01c_net_command_S1_minus_S0_G4.svg`.
- Class 2: for `4S` and `2S2D`: `fig02a_<comp>_end_TRUE_SCALE.svg` (M_pos=1, M_r=1, off ghost), `fig02b_<comp>_end_MAG_pos.svg` (labelled `M_pos=2000`), `fig02c_<comp>_end_MAG_rad.svg` (labelled `M_r=1000` with visual-overlap disclaimer).
- Class 3: `fig03a_<comp>_radius_vs_center_on_change.svg` and `fig03b_<comp>_net_radius_vs_net_center.svg` for `4S` and `2S2D`.
- Class 4: `fig04_same_vs_mixed_mean_edge.svg` (+ `fig04_note.txt`).
- Class 5: `fig05_4S_shape_change_scale_removed.svg` and `fig05_2S2D_shape_change_scale_removed.svg`.
- Class 6: `fig06_4S_net_mean_edge_grids.svg` and `fig06_2S2D_net_mean_edge_grids.svg` (G1/G2/G3).
- Class 7: `fig07_recovery_after_switch_off.svg` (+ `fig07_note.txt`, real COMPLETED G3 pulse, `partial = false`, `t_obs_end = 0.4`).
- Class 8: `fig08_Q2_Q5_early_spin_convergence.svg` (log scale, red dashed `w = 0.01` tolerance line, exact ticks G4-G5 / G5-G6 / G6-G7, point markers).

Interactive `replay.html` (single self-contained file, ~16.15 MB, pure ASCII HTML/JS, no external libraries or network calls) contains 8 cards matching the 8 classes plus the verbatim Section 10 credibility table and coverage notes. True scale and magnified views are explicitly separated with green/yellow banners; right-hand replay canvas, all tables, and all plots always show un-magnified physical values.

## 5. Documentation and deliverables

- `handoff.md`: English handoff for Omar with EXACTLY the 8 required `WORKBUDDY.md` sections (`Question`, `Source`, `Method`, `Expected vs observed`, `First discrepancy`, `Reproduce`, `Evidence`, `Question for Omar`), covering all results, failures, unresolved items, frozen verdict preservation (T008 `all_layer2_pass=False`, T009-C `NOT_CONVERGED`, T010 A2/A3/A5/A7 unchanged, no 8-particle scaling), and the blank layout figure disclosure.
- `manifest_index.md`: chronological directory mapping `a001`-`a011`, seal order and concurrency notes, lineage DAG, exact verified manifest file counts and sha256 values for `a001`-`a010` plus T010 `a014` and review directories, and ledger milestone index.
- Final `SHA256SUMS.txt` uses attempt-relative POSIX paths, excludes itself and `__pycache__`, is verified with `sha256sum -c`, and its sha256 and file count are recorded in the final seal OBS and single `READY_FOR_REVIEW` ledger entry. After `READY_FOR_REVIEW` returns OK, all ledger and execution work stops and `ledger.py serve` is left running for Philip.
