# T011 handoff: Four-particle mechanical shape control from exact verified rest (N <= 4)

## Question

Scope set by Philip (ledger START E000436, no prior historical result modified, N <= 4 strictly, no 8-particle scaling, no robot motion/morphology search):

1. Errata on T010 and strict separation of natural relaxation (initial compressed elastic rebound) from net command drive under paired `on` minus `off` controls (`Delta Y_drive(t) = Y_on(t) - Y_off(t)` at identical physical times).
2. Whether Q2/Q5 early-spin grid non-convergence on G3-G4 can be resolved by refinement to G4-G7 under unchanged Scheme C and legacy tolerances, without erasing historical T010 A5 or review failures.
3. Whether a free-standing four-particle tetrahedron has a true static equilibrium with no external fixation, and how it behaves after small perturbations (recovery, oscillation, or separation/instability).
4. Paired constant, waveform (`pulse_pos`, `periodic_sine`), and material/spatial arrangement tests R1-R4 from verified equilibrium `X0`: R1 same material (`4S`), R2 mixed (`2S2D`), R3 `1D+3S` symmetry and vertex-position dependence, R4 `4S / 3S1D / 2S2D / 1S3D / 4D` composition comparison. All signals within manuscript limits (`|u| <= 1`, `|du/dt| <= 8`, controller clock `0.01 s`, Appendix B material law).
5. Physically motivated durations from material response times (`tau_i = eta_i / kappa_i`; isolated `tau_S = 1.2 s`, `tau_D = 0.3 s`), staged budgeted computation, and the pre-registered Section 10 net-drive credibility criterion on >= 3 refined grids compared against grid-refinement differences of net signals, `off` drift, and floating-point floor (not raw trajectory tolerances).
6. Section 9 metrics separating material state (`z`, radius, work, dissipation), overall size (`mean_edge`, `V_abs` / absolute volume, height `H`, base area, scale), scale-free shape (normalized edges, spread, height/base ratio, Kabsch scale-free shape deviation), and net command contribution; Section 12 eight visualization classes from real trajectories only, with true-scale and explicitly labelled magnified views, and a single-file `replay.html`.

Frozen boundaries that remain UNCHANGED after T011:
- T008 `all_layer2_pass = False` is unchanged.
- T009-C friction candidate `NOT_CONVERGED` is unchanged.
- T010 historical review/audit failures A2 (`COST_N2` energy overshoot), A3 (wrong static/positive-work expectation), A5 (early spin insufficiency on original G3-G4 pairs), and A7 (wrong sign prediction) remain on record unchanged. New G4-G7 results establish a separate refinement fact on fresh G4-G7 runs and do not retroactively rewrite T010 entries.
- Author code (`engineN.py` sha256 prefix `51a020ec...`, `physicsN.py` prefix `f25932a6...`) and the formal manuscript are byte-identical to sealed originals and untouched. `engineN_ext.py` (sha256 prefix `20a64c1e...`) only added `pwl` and `sine` waveform constructors to `make_u_fn` (`const` and `ramp_hold` regression proven), without altering physics or solver numerics.
- Solver Scheme C, contact law, damping/friction law, and solver tolerances were never modified or relaxed. No Git/Overleaf operations, no new dependencies, no data sent to external services.

## Source

- Repository root `<repo>` (all paths below repository-relative; locked interpreter `<LOCKED_PYTHON>` = sealed T002 `a003` virtual environment Python with numpy 2.3.5 and scipy 1.17.0, always run with `-B` and `PYTHONDONTWRITEBYTECODE=1`).
- Governing discipline: `WORKBUDDY.md`. Ledger receipts for T011 span START `E000436` through final seal OBS and `READY_FOR_REVIEW` (logged after this file is sealed into `SHA256SUMS.txt`; last pre-seal milestone receipts are `E000543` PLAN and `E000544` OBS for the 13-directory integrity audit). Concurrent session `T012` events are interleaved in the shared ledger (e.g. `E000486-E000488`, `E000520`) and are unrelated to T011; `manifest_index.md` gives the exact T011 event map.
- Prior review and correction sources:
  - `runs/T010/review_gpt_01` (sealed, 4 files, manifest sha256 `2bff8859cafe7963a586b03fd4bcf703de939e9ca2d4729ef51da27f97710ba5`).
  - `runs/T010/review_gpt_02` (sealed, 76 files, manifest sha256 `261b4fa5dafb0f2b6740bda6baf6781cff8ccccc119ada75b05865a34665615f`).
  - `runs/T010/a014` (sealed T010 final four-particle archive, 286 files, manifest sha256 `f4d1347682c48e1bafaf501fec890c72891ce5c737f7d2f02c5801c4256a7c4b`).
  - Ledger `E000430` (review reproduction numbers), `E000433` (CORRECTION: elastic core gate is `core_d = 1.4*h = 0.035 m`, not `3.5*h`; center distance equals radius sum only at `q = 1`), `E000434` (review verdict: targeted reproduction only; Q4 passive asymmetry dominates at 5 ms; small consistent incremental drive contrast does not prove useful controllable motion; keep early spin failures and all prior verdicts), `E000435` (PROPOSAL motivating this T011 paired-rest design).
  - Review `E000430` numbers reproduced in T011: `312 + 286` files verified; at 5 ms on G4 `Q4` `D1 - D0` mean edge `+2.391421 um`; `e01 - e23` contrast change `-0.115929 um` (G4) vs `-0.115582 um` (G3); Q2/Q5 early `w` RMS `0.022934` / `0.024867` (a004 exact `0.02293385693946001` and `0.024867374983655047`).
- Manuscript sources read only: Appendix B (`sec:physics`, `A(q)/B(q)/W(z)` pair potential, damping/friction, radius law `r_i = h*exp(lam*z_i)` with `h = 0.025 m`, `lam = 0.12`, material parameter rows `MS = [0.5, 0.8, 1.2, 1.0]` for S and `MD = [0.5, 0.5, 0.6, 2.0]` for D, both with `b = 0.5`), drive limits (`|u| <= 1`, `|du/dt| <= 8`, tick `0.01 s`), numerics (`sec:num`, Scheme C).
- Sealed T011 inputs used by a011 (all hash-verified against their sealed `SHA256SUMS.txt` during strict `build_replay.py` execution, `strict_seal_verified = True`):
  - `a004/data/refinement_metrics.csv` (spin convergence).
  - `a005/params/params4p.json` and `a005/params/stab_params.json` (`X0` and parameters).
  - `a006/data/r12_runs_index.csv`, `r12_params.json`, and verified `a006` runs.
  - `a008/data/a008_runs_index.csv`, `a008_net_credibility.csv`, and `a008` trajectory/substep/spec files.
  - `a009/data/a009_runs_index.csv`, `a009_net_credibility.csv`, `a009/params/a009_params.json`, and `a009` trajectory/substep/spec files.
  - `runs/T010/a014` `l2x_Q4_S0_g4_nominal_states.csv` and `l2x_Q4_S1_g4_nominal_states.csv` (Card 1 natural-relaxation and `S1-S0` net-command reference only).
  - Full lineage, manifest counts, and sha256 values for `a001` through `a011` are in `manifest_index.md` (in this attempt directory). Every attempt was verified in a fresh directory and sealed with attempt-relative `SHA256SUMS.txt`.

## Method

### Verified rest state `X0` and physical parameters

- `X0`: regular tetrahedron of vertices `(+/-a, +/-a, +/-a)` with `a = 0.017677669529663688 m`, uniform edge length `2h = 0.05 m`, `r_i = h = 0.025 m`, `z_i = 0`, pair separation-to-radius-sum ratio `q = d/(2h) = 1`, relative velocity and spin zero. Signed volume of this vertex ordering is negative (`V0 = -1.4731391e-5 m^3`, `H0 = 3V/A_base` negative); therefore swelling gives negative signed `dV`/`dH` while `V_abs = |V|` and `|H|` increase. Reports state `V_abs` explicitly alongside signed values.
- All five compositions (`4S`, `3S1D`, `2S2D`, `1S3D`, `4D`) at `X0` were verified as exact static equilibria in `a005`: maximum force, torque, radial, and internal-force residuals all `0.0` in floating-point output, total pair potential `U = -6*coh = -2.34375e-4 J`, energy relative error `0.0`, maximum rigid-body leak `3.05e-16`, and matched `off` simulations have `max|x(t) - X0| = 0.0` bit-exact for the entire run.

### Signal definitions (verbatim from frozen specs)

- `off`: `const` value `0.0`.
- `pos_const`: `pwl` points `[[0.0,0.0],[0.01,0.08],[0.02,0.15]]`, held at `0.15` thereafter (slopes `+8` and `+7` within `|du/dt| <= 8`; amplitude `0.15 <= 1`; knot spacing `0.01 s`).
- `neg_const`: `pwl` points `[[0.0,0.0],[0.01,-0.08],[0.02,-0.15]]`, held at `-0.15` thereafter (mirror negative signal within bounds).
- `pulse_pos`: `pwl` points `[[0.0,0.0],[0.01,0.08],[0.02,0.15],[0.15,0.15],[0.2,0.0]]` (plateau to `0.15 s`, linear ramp to `0` at `0.20 s`, identically `0` for `t >= 0.20 s`).
- `periodic_sine`: `sine` with `A = 0.15`, `f = 5.0 Hz` (period `0.2 s`, observed T=0.6 s = nominal 3 cycles).
- Note on `neg_const` and `sine` negative half-cycles: negative `u` compresses the particles toward `q < 1` (stiff, damped branch). Starting from `q = 1` (`z = 0`), positive `u` stretches `q` into `q > 1` along the soft cohesive branch (`k_right`), whereas negative `u` pushes against the steep compressive branch (`k_left`) and immediately encounters the stiffness/damping switch at `q = 1`.

### Section 8 staged durations and Section 11 budget control

- Isolated material timescales from analytic `tau = eta/kappa`: `tau_S = 1.2 s`, `tau_D = 0.3 s`; 5 ms is `0.42%` of `tau_S` and `1.67%` of `tau_D`; isolated characteristic crossing estimate `t = 0.191157 s` (`a002`). Staged horizons were pre-registered accordingly: short Stage A `T = 0.05 s` (fast contact transient), medium `T = 0.2 s` (`H02`, around characteristic crossing), pulse window `T = 0.4 s` (`WP04`, 0.2 s post-switch-off observation), sine window `T = 0.6 s` (`WS06`), and long horizon `T = 1.2 s` (`H12` / `WP12`, `= tau_S = 4*tau_D`) where budget and wall caps allowed. No steady-state or infinite-time recovery conclusion is drawn from short windows.
- Pre-registered staged budget caps with hard reserve admission rule `w_cum + (wall_cap_s + 30 s) <= B_cap` before launching any child run; skip branch returns an index row (`NOT_RUN_BUDGET`) rather than `None`. Every solver run executes in a fresh child process with stdout/stderr redirected to files and a hard OS wall cap (`proc.wait(timeout=wall_cap_s)` followed by `taskkill /F /T /PID <pid>` on timeout). This hard-cap rule was introduced via CORRECTION `E000463` after `a006` exposed a non-faulting micro-stepping trap; it bounds wall time only and never alters solver tolerances or steps.
- Grids G1-G4 (and G4-G7 for spin refinement) are successive grid refinements of nominal step/tolerances as frozen in `params4p.json` / `params_grids_g4_g7.json` (legacy tolerances `x 1e-5, v 1e-3, w 1e-2, z 1e-5`).

### Section 10 net-drive credibility (frozen before runs)

For each metric `Y` and window/statistic (`end` and time-resolved series):
- `net_j(t) = Y_on,j(t) - Y_off,j(t)` evaluated at identical physical times on grids `j = 1, 2, 3`.
- `E_grid21 = |net2 - net1|`, `E_grid32 = |net3 - net2|`, `E_off = max(off_drift_g2, off_drift_g3)`, floating-point floor `E_fp = 64*eps*scale_ref`, uncertainty estimate `U_num = max(E_grid32, E_off, E_fp)` (explicitly an estimate, NOT a strict mathematical error bound).
- `sign_fine_ok = (net3*net2 > 0)`. `credible_net = sign_fine_ok and |net3| > U_num` (`RESOLVED_SIGN_AND_ABOVE_UNC` when true with required grids present; `UNRESOLVED_WITHIN_UNC` when `sign_fine_ok` holds but `|net3| <= U_num`; `UNRESOLVED_SIGN_FLIP` when `sign_fine_ok` fails; `UNOBSERVED_MISSING_GRID` when required grids are missing).
- Pre-registered exploratory screen `screen_10x = |net3| > 10*U_num` is reported alongside as an exploratory screen, never as a strict error bound.
- Interpretation rule: `UNRESOLVED_SIGN_FLIP` includes cases where the true net response is identically zero by symmetry (so `net3` is round-off or `0.0` and `net3*net2 > 0` fails). `UNOBSERVED_MISSING_GRID` means missing required grid evidence, not evidence of zero physical effect.

### Scale-free shape metric and R3 equivariance diagnostics

- `shape_dev_norm` (and `shape_dev_um` in replay) uses centered, mean-edge-normalized configurations with proper-rotation Kabsch alignment (`det = +1`), removing translation, rotation, and uniform scale; `net_shape_dev` compares `on` and `off` normalized shapes at identical times. Normalized edge spread, base/lateral edge spreads, `e01_minus_e23`, `L_apb` / height, `A_base`, and `V`/`V_abs` are also reported.
- R3 tests proper spatial rotation (`Xrot`, moving D from vertex 0 to vertex 1 by rotation `R_sym`) and label/position permutation (`Xperm_pos = X0[[2,1,0,3]]`) for symmetry verification only, per prompt Section 7 rule that rotation/mirror-equivalent vertex arrangements are NOT distinct mechanical designs. Non-equivalent new geometries were not invented (and the layout figure in the prompt arrived blank, see `Question for Omar`).

### Visualization and synthesis (a011)

- `src/build_replay.py` reads only sealed CSV/JSON sources, verifies sha256 against sealed `SHA256SUMS.txt` in strict mode, pairs each `on` run with a COMPLETED `off` run in the same attempt at identical `(comp, geometry, grid, T)` over common physical time nodes (assertion `max|dt| <= 1e-12 s`), and samples common indices (cap 320 per scenario; natural cap 400; `same_vs_mixed` cap 1200). Exact `u_spec` comes from each frozen `slot_specs/<run_id>.json` cross-checked against params tables, and S/D labels and colors from material rows.
- Partial non-COMPLETED runs are never labelled completed: they carry `PARTIAL_<status>`, failure reason, and actual cutoff time, and all curves stop at the last recorded common node (never extrapolated). `W_drive` and `D_resp` cumulative curves are cross-checked against `summary_core.json` `ledger_totals` (exact 0.0 error on all bundled runs when summed over the same substeps).
- `replay.html` (single self-contained file) has 8 cards plus the verbatim Section 10 endpoint credibility table (430 rows from `a008`/`a009`). Magnification rules: left replay canvas can magnify net positions (`M_pos`) and radius changes (`M_r`), with optional Kabsch alignment and dashed off ghost; right replay canvas, all tables, and all plots are always true scale. Green banner = TRUE SCALE (`M_pos=1`, `M_r=1`), yellow banner = MAGNIFIED with exact factors; camera auto-fit only changes pixels-per-meter uniformly and draws an exact 10 mm scale bar.
- Recovery curve (Card 7 and `fig07`) is real COMPLETED `w04_4S_pulse_pos_g3` paired with `w04_4S_off_g3` (Tier 1, not partial, never synthesized), with a dashed vertical marker at `t = 0.20 s`.
- Standalone figures in `data/figures/` (20 SVGs, all 8 classes in `figures_index.json`) are generated from the verified real-data bundle by pure Python SVG code.

## Expected vs observed

### Priority 1: historical net-effect reanalysis (a002, OBSERVED)

- Reproduced review `E000430` values 16/16 (`max_abs_diff_um = 2.183e-11` um; ledger columns match `summary` to `0.0`).
- From compressed T010 initial state (`q = 0.96`, edge `0.048 m`), at 5 ms on G4:
  - Natural material relaxation (`D0 - S0` contrast) is mean edge `244.9 um` (negative direction) and `e01 - e23` asymmetry `174.86 um`.
  - Net command drive (`on - off` at identical times): `4S` mean edge `+2.2117666 um`, `2S2D` mean edge `+2.3914213 um` (about `0.9%` of natural material-contrast mean edge change); `2S2D` `e01 - e23` net drive `-0.1159287 um` (about `0.066%` of the `174.86 um` natural asymmetry); interaction mean edge `+0.179655 um`.
  - For single-structure rebound (`Q4` `S0` `u=0` natural mean edge change over 5 ms on G4), natural change is `+8384.00 um` while net command mean edge effect is `+2.2118 um` (`4S`) to `+2.3914 um` (`2S2D`), i.e. about **`0.026%` to `0.029%`** of the natural elastic rebound. This was the origin of the misleading impression of large controllable deformation in T010.
  - G3-G4 max differences in net drive: `mean_edge 3.67e-11 m` (ratio `0.28`), `e01-e23 3.46e-10 m` (ratio `0.26`), `V 3.21e-14 m^3`. 25/27 sign rows consistent (exceptions only symmetry-zero and round-off terms). No time sign reversal in drive contrasts. Time-weighted mean net response is about `41-42%` of endpoint value. At 5 ms the response is in the early transient, far shorter than `tau_S` and `tau_D`.

### Priority 1: Q2/Q5 early-spin refinement G4-G7 (a003 simulations, a004 analysis; OBSERVED)

- All 8 fresh G4-G7 simulations COMPLETED (`a003`, cum harness wall `263.69 s` vs budget `1500 s`, 0 budget skips). Fresh G4 nominal states identical to sealed T010 `a014` G4 (`max diff = 0.0` for both Q2 and Q5). `a003` frozen analyzer failed on `KeyError w0_0` (read substep CSV for spin column stored in trajectory CSV); raw data preserved, analysis-only retry `a004` exited `0`. `a004` reproduced historical G3-G4 early `w` plain RMS exactly (`0.02293385693946001` / `0.024867374983655047`, `abs_diff = 0.0` vs review).
- Legacy tolerance for `w`: `0.01`.
  - Q2 early plain `w` RMS: G4-G5 `1.38048e-2` (`0.0138048`, FAILS `0.01`), G5-G6 `3.23011e-4` (PASS), G6-G7 `1.00459e-4` (PASS). Ratios `0.02340` and `0.31101`. Full-window plain `w` RMS all pass (`3.65e-3`, `8.91e-5`, `2.59e-5`). `g6_candidate_pass = False`, `g7_candidate_pass = True`.
  - Q5 early plain `w` RMS: G4-G5 `6.60533e-3` (`0.00660533`, PASS), G5-G6 `6.96270e-4` (PASS), G6-G7 `1.96870e-4` (PASS). Ratios `0.10541` and `0.28275`. `g6_candidate_pass = True`, `g7_candidate_pass = True`.
  - All `x`, `v`, `z` plain and time-weighted checks pass on all G4-G7 pairs and windows.
- Conclusion (`DERIVATION` under pre-registered rule applied to `OBSERVED` values): `status = REFERENCE_ESTABLISHED` for both Q2 and Q5 at provisional reference grid **G7** (`k = 4.8828125e-6 s` base; local limits `0.003125 / 0.003125 / 3.90625e-5` noted in a004). However, Q2 G4-G5 early `w` still fails, so Q2's G6 consecutive-pair candidate criterion fails (`g6_candidate_pass = False`), and high-spin initial conditions beyond the original Q2/Q5 stress cases were NOT re-validated. Historical T010 A5 `INSUFFICIENT` entries and `E000434` remain unchanged.

### Part 3: exact rest equilibrium and perturbation stability (a005; OBSERVED)

- 6/6 static checks passed (all 5 compositions exact equilibria with zero residuals; stiffness one-sided FD and analytic values agree). One-sided radial stiffness at `q = 1`: `k_left = 125 N/m` (compression side `q < 1`, normal damping/friction active) vs `k_right = 1.5625 N/m` (cohesive stretch side `1 < q < 1.2`, zero normal damping) -> **80:1 stiffness ratio** (finite-difference checks `125.0375` and `1.56249961`). Core gate `core_d = 1.4*h = 0.035 m` per erratum `E000433`; pair distances near `q = 1` are about `0.05 m`, well above `core_d` in every observed run.
- Unperturbed `off` runs from `X0` on G1, G2, G3 (and cross/longer checks) all `1_EXACT_STATIC` with `max|x - X0| = 0.0` bit-exact (`d_eq_max = 1.409e-17 m` SVD round-off). So without command, the exact equilibrium holds perfectly still numerically and physically within the model.
- `run_stability.py` planned 52 slots: **25 COMPLETED, 15 FAILED** (all `numerical_fault_newton_after_16_extra_bisections` at `q_max` in `[1.000012, 1.006783]`, `min_d_nodes >= 0.0499592 m >> core_d`), **12 NOT_RUN_BUDGET** (skipped by pre-launch reserve gate; `cum 3221.75 s <= B_dyn = 3600 s`). Harness exited `1` by its frozen convention (`exit 1` iff any executed slot not COMPLETED); stderr `0` bytes. Frozen `analyze_stability.py` exited `0` under PLAN `E000491` (OBS `E000492`). All 4 cross-grid G2/G3 completed pairs have `same_label = True` and `noise_caveat = False` on all 25 completed runs.
- Classification of the 25 completed perturbed/unperturbed runs (5-class frozen taxonomy):
  - `1_EXACT_STATIC`: **5** (unperturbed `off` controls). Exact static equilibrium holds.
  - `2_BOUNDED_RESPONSE`: **6** (`z_uniform_pos` at amplitudes `1e-4` and `1e-3` plus a `4D` `z_uniform_pos` `1e-4` check, and `z_vertex_pos` at `1e-6`, `1e-4`, `1e-3`). Small bounded excursions without asymptotic return established in window.
  - `3_ASYMPTOTIC_RECOVERY_CANDIDATE`: **4** (`stretch` at `1e-4` and `1e-3`, a cross-grid `stretch` `1e-3` check, and a `4D` `stretch` `1e-4` check). Return-trend candidates in early window, but their `0.3 s` longer-horizon counterparts hit Newton faults -> long-horizon asymptotic recovery **UNRESOLVED**.
  - `4_NEUTRAL_OR_SUSTAINED_OSCILLATION`: **3** (`z_uniform_neg` amplitudes `1e-6`, `1e-4`, `1e-3`). Sustained/undamped-like oscillation in observed window (consistent with the zero normal damping on the stretch branch near the kink).
  - `5_STABILITY_NOT_ESTABLISHED`: **7** (4 `compression` runs covering `1e-6`, `1e-4`, `1e-3` plus a cross-grid `1e-3` check, and 3 `asymmetric_spatial` runs covering `1e-4`, `1e-3` plus a cross-grid `1e-4` check). Triggered frozen heuristic `max_y > 5*y0` from transient excursion across the `q = 1` kink into the soft branch; maximum equilibrium distance offset `d_eq` is only about `2.08e-5 m` (`~20.8 um`), NOT structure blow-up or particle escape, and minimum pair distance stays far above `core_d`.
- Overall stability answer: stable in the narrow sense of exact rest without perturbation and bounded non-explosive perturbation responses observed, but **NOT globally/asymptotically verified as a robust restoring equilibrium**: perturbations show bounded response, candidate recovery, or sustained oscillation depending on sign/direction, 15 runs terminate in Newton faults at the `q = 1` kink, and 0.3 s long-window stability is unobserved.

### Priority 2/3: R1/R2 constant drive and staged horizons (a006, a008; OBSERVED)

- `a006` was externally interrupted during `neg_const` micro-stepping and sealed partial (CORRECTION `E000463` introduced hard wall-cap kill; 6 valid completed runs from `a006` were reused as verified copies in `a008`). `a007` failed preflight before running (`KeyError k_cell`, sealed unchanged). `a008` completed the constant/horizon matrix cleanly: `run_a008.py` exit `0`, 24 `COMPLETED` and 5 `WALL_TIMEOUT_ABORT` out of 29 index rows, `budget_stopped = false`, `w_cum = 2078.23 s` vs `B_cap = 9000 s`, `analyze_a008.py` exit `0`. Integrity checks all exact (`off_max_dx_from_start_max = 0.0`, prefix and `cum_vs_ledger` diffs `0.0`).
- Uniform `pos_const` from exact rest `X0` on Stage A T=0.05 s (Section 10 endpoint results on G3, all `RESOLVED_SIGN_AND_ABOVE_UNC` and `screen_10x=True` for size metrics):
  - `4S`: net mean edge `+0.35298 / +6.09868 / +23.84188 um` at `5 / 20 / 50 ms` (50 ms G1/G2/G3 nets `2.3841367e-5 / 2.3841775e-5 / 2.3841876e-5 m`, `U_num = 1.004e-10 m`, `E32/E21` about `0.25`). Net mean radius change `+11.87317 um` at 50 ms. Ratio of mean edge net change to mean radius change about `2.008` (`q` stays pinned near 1 while centers separate by roughly twice radius growth). `V_abs` net `+21.083 mm^3` (`+2.108e-8 m^3`), `|H|` increases `+19.467 um` (signed `H` net `-1.9467e-5 m`), base area increases. Scale-free shape change is zero to round-off: `shape_dev_norm` net `~1.2e-16` (`UNRESOLVED_WITHIN_UNC`) and `e01_minus_e23` net `~0` (`UNRESOLVED_SIGN_FLIP` by zero-sign rule). Conclusion: uniform `4S` produces **pure overall size swelling, not shape change**.
  - `2S2D`: net mean edge `+0.38629 / +6.7644 / +26.2045 um` at `5 / 20 / 50 ms`; net mean radius change `+12.9811 um`; `V_abs` net `+23.174 mm^3`. Scale-free directional shape change is resolved: net `e01_minus_e23` at `5 / 20 / 50 ms` = **`-0.049879 / -1.3416 / -4.9348 um`** (50 ms G1/G2/G3 `-4.9337 / -4.9346 / -4.9348 um`, `U_num = 2.15e-10 m`), `shape_dev_norm` net `2.4939e-7 / 6.7071e-6 / 2.4661e-5` (dimensionless; corresponds to ~`1.23 um` Kabsch RMS displacement on a `50 mm` mean edge) -- all `RESOLVED_SIGN_AND_ABOVE_UNC` and `screen_10x=True`. Superimposed directional shape deformation on top of overall swelling is therefore real and cross-grid resolved at 50 ms.
- Negative constant drive (`neg_const` to `u = -0.15`) and reverse-drive symmetry:
  - `a008` 5 `neg_const` runs (`2S2D` G1/G2/G3, `4S` G2/G3) plus `a006` `b0_4S_neg_const_g1` (FAILED) produced **zero COMPLETED 50 ms `neg_const` runs**.
  - The 5 `a008` `neg_const` runs all hit `WALL_TIMEOUT_ABORT` at 90 s hard wall caps after advancing only `partial_t_last = 0.339` to `0.402 ms` of substeps (last nominal output node at `0.3125 ms`), with `k_min` collapsing to `7.63e-8` to `1.53e-7 s`, Newton failure/bisection depth `nf_depth` max `9-12`, and `q` pinned at `[1.000000002, 1.000000052]` (`d_min` ~`0.05 m`, far above `core_d`). This is the non-faulting micro-stepping trap on the steep compression side of the `q = 1` kink.
  - Read-only diagnostic at the common last nominal node `t = 0.3125 ms` (PLAN `E000526`, OBS `E000527`): net mean radius change for `neg_const` is **negative** (`-0.000878 um` for `2S2D`, `-0.000781 um` for `4S`, cross-grid consistent to ~`1e-6 um`) versus **positive** for `pos_const` (`+0.000866 / +0.000774 um`), i.e. opposite-sign material radius response. But net mean edge change at `0.3125 ms` is negligible (`-1e-6 um` vs `+1.4e-5 um`, particle centers have not moved measurably yet). Therefore **opposite geometric shape change at 50 ms is UNOBSERVED**, and odd-symmetry table `a008_odd_symmetry_residual.csv` has 0 data rows. It is NOT proven that negative drive produces equal-and-opposite geometric deformation.

### Section 8 medium and long horizons (a008; OBSERVED, cross-grid limits explicit)

- `H02` (`T = 0.2 s`): completed on G1 and G2 (`4S` net mean edge `+105.76 um` on both grids; `2S2D` net mean edge `+105.91 um` on both; `2S2D` net `e01 - e23` at `0.2 s` `-0.3342 um` (G1) / `-0.3454 um` (G2), with minimum `e01 - e23` of about `-6.59 um` around `t approx. 0.105 s`). G3 `H02` missing -> formal 3-grid Section 10 verdict `UNOBSERVED_MISSING_GRID` even though G1 and G2 agree closely. The early `-4.93 um` directional signal is NOT monotonic: it peaks negatively around 0.105 s, decays toward zero by 0.2 s, and reverses sign later.
- `H12` (`T = 1.2 s = tau_S = 4*tau_D`): completed on **G1 only** (formal verdict `UNOBSERVED_MISSING_GRID` for the 3-grid rule; G1-only long-time branch reported explicitly as single-grid observation, no steady-state claim):
  - `4S`: net mean edge `+280.57 um` at `0.6 s` and **`+455.07 um`** at `1.2 s` (net linear scale `9.10e-3`, about `0.91%`), net `mean_r_delta` `+227.52 um`, net `V_abs` increase `+405.90 mm^3`.
  - `2S2D`: net mean edge `+338.16 um` at `1.2 s`; net `e01_minus_e23` crosses zero at `t approx. 0.203125 s` on G1 and reaches `+15.20 um` (`0.3 s`), `+36.19 um` (`0.4 s`), `+86.64 um` (`0.6 s`), and **`+233.84 um`** (`1.2 s`), `shape_dev_norm` `1.1614e-3`. Thus long-time direction on G1 is **opposite** in `e01 - e23` sign to the 50 ms direction -- an important time-dependent material relaxation effect, observed on G1 only pending G2/G3 cross-grid verification.

### Waveforms, R3 symmetry, and R4 composition (a009; OBSERVED)

- Harness `run_a009.py` exit `0`, stderr `0` bytes, 15/15 frozen hashes unchanged at analysis, 58 slots: **51 COMPLETED, 7 FAILED, 0 NOT_RUN_BUDGET, 0 WALL_TIMEOUT_ABORT**, `w_cum = 3910.60 s <= B_cap = 12000 s`, Group 5 `w12` admitted and launched, `ledger_identity_gap_max = 2.20e-17`. Exact group breakdown from the sealed `a009_runs_index.csv`: `G1_R4_comps_005` = 30/30 COMPLETED (15 driven `pos_const` for `4S`, `3S1D`, `2S2D`, `1S3D`, `4D` on G1/G2/G3, plus 15 matched `off`); `G2_R3_symmetry` = 10/10 COMPLETED (5 driven `pos_const` on `Xrot` G1/G2/G3 and `Xperm_pos` G1/G2 plus 5 matched `off`); `G3_Wpulse_T04` = 10 slots (all 5 `off` COMPLETED, 2 `4S` `pulse_pos` COMPLETED on G2/G3, 3 `pulse_pos` FAILED); `G4_Wsine_T06` = 6 slots (all 3 `off` COMPLETED, all 3 `periodic_sine` FAILED); `G5_Wpulse_long_T12` = 2 slots (1 `off` COMPLETED on G1 at T=1.2 s, 1 `4S` `pulse_pos` FAILED). Total COMPLETED driven = 22 and COMPLETED `off` = 29 (sum 51 COMPLETED), and FAILED driven = 7 (sum 58 slots). Frozen `analyze_a009.py` exit `0` under PLAN `E000521` (OBS `E000523`).
- R4 50 ms `pos_const` cross-composition comparison (`Section 10` endpoint, G3):
  - Mean edge net: `4S` `+23.8419 um`, `3S1D` `+25.0230 um`, `2S2D` `+26.2045 um`, `1S3D` `+27.3865 um`, `4D` `+28.5686 um` -- **strictly monotonic increase with number of D particles `n_D = 0..4`** (~`+1.18 um` per added D particle), all `RESOLVED_SIGN_AND_ABOVE_UNC` and `screen_10x=True` (`U_num` `3.1e-11` to `1.0e-10 m`).
  - Mean radius change net: `+11.8732, +12.4271, +12.9811, +13.5351, +14.0891 um` (all resolved).
  - Shape metrics `e01_minus_e23` net: `4S` `0.0` (`UNRESOLVED_SIGN_FLIP` on zero), `3S1D` **`+2.4736 um`** (`RESOLVED`), `2S2D` **`-4.9348 um`** (`RESOLVED`), `1S3D` **`-2.4620 um`** (`RESOLVED`), `4D` `0.0` (`UNRESOLVED_SIGN_FLIP` on zero). `shape_dev_norm` net: `4S` `1.20e-16`, `4D` `0.0` (unresolved, pure scaling); `3S1D` `2.141e-5`, `2S2D` `2.466e-5`, `1S3D` `2.131e-5` (all dimensionless, resolved and `screen_10x=True`).
  - Material placement is defined by `params/a009_params.json` (`comps`): for `3S1D`, material row 0 is D (`MD`) and rows 1-3 are S (`MS`). Same uniform signal produces different directional shape response depending on composition and material arrangement.
- R3 axial symmetry (`3S1D` on `X0`, G1/G2/G3):
  - Base S-S triangle stays equilateral to round-off: net base edge relative spread `~1.5e-14` to `6.4e-14`; lateral S-D edges relative spread `~1e-16` to `1.6e-14`.
  - At 50 ms: net lateral edge mean `+26.260 um` vs net base edge mean `+23.786 um`; net apex-to-base separation `L_apb` `+22.451 um` (G3; G1 `+22.450 um`, G2 `+22.451 um`); `|H|` increases accordingly (signed `H` net `-2.24508e-5 m` because `H0 < 0`). Grid-to-grid net difference `E_grid32` ~`3.4e-11 m` vs signal `2.245e-5 m` (about three orders of magnitude smaller; R3 rows were not in `a009_net_credibility.csv` so cross-grid agreement is quoted directly from per-grid nets). Response has a controllable elongation component along the apex-to-base-center axis, with no rigid translation/rotation contamination.
- R3 equivariance (frozen `a009_r3_equivariance.csv` reported verbatim + clearly separated post-hoc explanation):
  - Proper spatial rotation `R_sym` (D moved vertex 0 -> vertex 1): **`equiv_pass = True` on G1, G2, G3**, `max_pos_err` `1.5567e-11 m`, `3.1782e-13 m`, `1.0367e-12 m` vs exploratory threshold `3.3675e-7 m`.
  - Frozen `label_permutation_swap_0_2_pos_only`: **`equiv_pass = False` on G1 and G2**, `max_pos_err` `2.1417059e-6 m` and `2.1420858e-6 m` (about `2.142 um`) vs threshold `3.3675e-7 m`. Reported verbatim and left untouched in sealed CSV.
  - Post-hoc geometric diagnostic (labelled post-hoc, ledger PLAN `E000522`, OBS `E000523`): frozen check compared `x_perm[:, i]` with `x_can[:, perm[i]]`, which pairs D material row 0 (placed at `X0[2]`) with canonical S row 2. Using the exact vertex-transposition orthogonal reflection `Q` (`det = -1`, maps centered `X0[0]->X0[2]`, fixes `X0[1]`, `X0[3]`) applied to the **same particle row `j`** gives initial error `0.0`, `off` error `0.0`, and driven `max_pos_err` **`8.948e-12 m` (G1)** and **`2.359e-14 m` (G2)**. Hence spatial equivariance of the physics/engine under vertex permutation holds to ~`1e-11 m`; the frozen `False` was an index-pairing convention mismatch, not broken physics.
- Effect of changing D material position (`Q6` diagnostic, PLAN `E000526` / OBS `E000527`): for `3S1D` the unit base-centroid-to-D elongation axis is `u_D = [0.57735, 0.57735, 0.57735]` for `X0`, `[0.57735, -0.57735, -0.57735]` for `Xrot` (D at vertex 1), and `[-0.57735, 0.57735, -0.57735]` for `Xperm_pos` (angle `109.47 deg`, dot `-1/3` relative to `X0`). Along each geometry's own `u_D`, apex-height net increase is the same `+22.450 um` (and base spread stays `0`, axis tilt `~0`). So moving the single D particle **rotates the spatial direction of the asymmetric elongation in the lab frame** according to spatial symmetry, without changing its symmetry-equivalent magnitude. This is symmetry relabelling, not a new non-equivalent mechanical design; changing composition (e.g. `3S1D` vs `1S3D`) or comparing fixed lab edge pairs also changes relative edge-change signs (`+2.4736 um` vs `-2.4620 um` on `e01_minus_e23`).
- Real pulse switch-off and recovery (WP04, T=0.4 s):
  - `4S` `pulse_pos` **COMPLETED full horizon on G2 and G3** with COMPLETED matched `off` controls. Net mean-edge residual at `0.15 s` `+79.61 um`, at switch-off completion `0.20 s` **`+91.293 um`** (G2) / **`+91.294 um`** (G3), and at `0.40 s` **`+77.033 um`** (G2) / **`+77.043 um`** (G3). Over the `0.2 s` post-switch-off interval (`0.20 -> 0.40 s`), only **`15.62%` (G2) / `15.61%` (G3)** of net mean-edge shift decays (`~84%` remains), and mean radius net decays `15.34%`. Half-decay time is not reached. For reference only (not a fit), isolated `tau_S = 1.2 s` first-order decay over `0.2 s` would be `1 - exp(-0.2/1.2) = 15.35%` -- suggesting a large part of the observed slow decay magnitude is consistent with slow S-channel relaxation rather than rapid elastic snap-back, though we do not claim a fitted mechanism.
  - Formal WP04 3-grid Section 10 credibility is **`UNOBSERVED_MISSING_GRID`** because `w04_4S_pulse_pos_g1` FAILED at `t_last = 0.35130786 s` (`2609` substeps, `numerical_fault_newton_after_16_extra_bisections`, `0.1513 s` post-switch-off interval observed on G1). Longer-term recovery beyond `0.40 s` and whether the residual vanishes eventually are **UNRESOLVED**.
  - `2S2D` `pulse_pos` full-horizon recovery is **UNOBSERVED**: G1 failed at `t = 0.22237 s` (`22.4 ms` after switch-off) and G2 at `t = 0.38729 s` (`0.1873 s` after switch-off), both Newton kink faults; real partial curves are included in `replay.html` explicitly tagged `PARTIAL_FAILED` and truncated at cutoff.
  - `w12_4S_pulse_pos_g1` (planned T=1.2 s) failed at **exactly** `t = 0.35130786329507835 s` and `2609` substeps -- identical to `w04_4S_pulse_pos_g1` -- proving this failure is an intrinsic prefix trajectory event independent of nominal `T`.
- Periodic `sine` (`A=0.15, f=5 Hz`, T=0.6 s = 3 nominal cycles): all 3 driven runs FAILED with `numerical_fault_newton_after_16_extra_bisections` -- `4S` G1 at `t = 0.399902 s` and G2 at `t = 0.399865 s` (just under 2 cycles), `2S2D` G1 at `t = 0.149755 s` (less than 1 cycle). `a009_periodic_cycles.csv` has 0 data rows. **3-cycle repeatability is UNOBSERVED.**
- Failure mode characterization (a005 + a009 + a008): all Newton-failed runs in `a005` (15) and `a009` (7) terminate with `numerical_fault_newton_after_16_extra_bisections` at `q` within a hair of `1` (`[1.000012, 1.006783]` in a005, `[0.9999984, 1.0000435]` in a009), and minimum pair distances stay around `0.05 m` (`>= 0.0499592 m` a005, `>= 0.0499947 m` a009), nowhere near hard-core overlap `core_d = 0.035 m`. Non-faulting failures (`neg_const`) are micro-stepping traps with `q` pinned within `5e-8` of `1`. Both are boundary-layer numerical difficulties at the **C1 stiffness/damping kink at `q = 1`**, not physical contact penetration or structural disintegration.
- Reproducibility (OBSERVED): `a009` determinism check vs `a006` `b0_4S_*` is 6/6 bit-identical (`max_x_diff = 0.0`, `max_z_diff = 0.0`). Stage A T=0.05 s runs are bit-identical prefixes of T=0.2 s and T=1.2 s runs (`max_dx = max_dt = 0.0`, because `T` sets loop count only). Cross-attempt fresh runs with identical physical parameters (`a008` vs `a009` `2S2D` on G1/G2) are bit-identical.
- a011 visualization and replay synthesis (OBSERVED): strict seal-verified build succeeded (`strict_seal_verified = True`), 35 scenarios bundled, all 8 required figure classes (20 valid ASCII SVGs), real full-horizon COMPLETED pulse recovery plotted (no synthesis), `W_drive`/`D_resp` ledger cross-check max abs error `0.0`, `node --check` and headless DOM/Canvas smoke test `SMOKE_OK` pass.

## First discrepancy

The chain of first discrepancies from expectation, preserved and never papered over:

1. **T010 starting-point discrepancy (diagnosed by a002)**: T010 began from a compressed non-equilibrium tetrahedron (`q = 0.96`, edge `0.048 m` vs natural `0.05 m`). Expectation in T010 was that measured shape change primarily reflected command drive. Observed: natural elastic rebound dominates by roughly two orders of magnitude (`S0` natural mean-edge rebound `8384 um` vs net command `2.21-2.39 um`, i.e. `0.026%-0.029%`; material-contrast natural `D0-S0` `e01-e23` asymmetry `174.86 um` vs net drive `0.1159 um`, i.e. `0.066%`). This is why T010 passive asymmetry dominated (`E000434`) and motivates starting T011 strictly from verified rest `X0` where `off` drift is bit-exactly zero.
2. **Q2/Q5 coarse-grid spin discrepancy (a003/a004)**: T010 G3-G4 early `w` RMS failed (`0.02293 / 0.02487` vs tolerance `0.01`). Refinement resolved convergence at finer grids (G5-G6 and G6-G7 pass strongly, G6-G7 early plain `w` `1.0046e-4` and `1.9687e-4`), with provisional reference G7 established, but Q2 G4-G5 still fails (`0.0138048 > 0.01`) -- so coarse-grid transient spin under-resolution is a real grid-resolution boundary layer at the first tens of microseconds, not a random error. Historical A5 remains unchanged.
3. **Central physical/numerical blocker for full R1-R4 waveform and negative-drive claims: the `q = 1` C1 material switch kink.**
   - Expected (naive): from exact rest `q = 1`, smooth bounded `|u| <= 1`, `|du/dt| <= 8` signals (positive/negative constants, switch-off pulses, 5 Hz sine) would integrate smoothly over their horizons and return smoothly after switch-off.
   - Observed: `q = 1` is simultaneously the rest equilibrium and a one-sided stiffness/damping switch (`k_left = 125 N/m` with damping vs `k_right = 1.5625 N/m` without normal damping, an 80:1 jump). Unloading (`u` returning toward 0 or negative), `neg_const` compression, and post-switch-off relaxation repeatedly drive `q` into the immediate neighborhood of `1` (`|q - 1| < 1e-6` to `1e-3`).
   - Consequence A (terminal Newton failure): 15 perturbed stability runs in `a005` and 7 waveform runs in `a009` (including `4S` pulse G1, `2S2D` pulse G1/G2, all 3 sine runs, and `w12` pulse G1) die with `numerical_fault_newton_after_16_extra_bisections` after hitting the minimum time-step split floor (`k_min` down to `~1.5e-10 s` and below in substeps). Because of this:
     - Formal 3-grid Section 10 verdicts for `WP04` (pulse recovery) and `WP12` (1.2 s pulse) are **all `UNOBSERVED_MISSING_GRID`**.
     - 3-cycle periodic repeatability is **UNOBSERVED** (`a009_periodic_cycles.csv` empty).
     - `2S2D` pulse recovery full horizon is **UNOBSERVED**.
   - Consequence B (non-faulting micro-stepping wall trap): `neg_const` runs in `a008` do not even raise a Newton terminal fault -- they crawl at `k ~ 1e-7 s` with `q` stuck within `5e-8` of `1`, advancing only `0.339-0.402 ms` in 90 s wall and hitting `WALL_TIMEOUT_ABORT`. Consequently 50 ms negative-drive shape and odd-symmetry checks are **UNOBSERVED** (`a008_noncompleted_diagnostics.csv`, `a008_odd_symmetry_residual.csv` empty).
4. **Secondary cross-grid coverage gaps (not physics failures, budget/admission or single-grid scope limits)**:
   - Long-time directional sign reversal (`2S2D` `e01 - e23` going from `-4.93 um` at 50 ms to `+233.84 um` at 1.2 s with zero crossing `~0.2031 s`) is resolved on G1 at 1.2 s and cross-checked on G1/G2 at 0.2 s (`-0.334 / -0.345 um`), but 1.2 s G2/G3 and 0.2 s G3 are missing -> formal verdicts `UNOBSERVED_MISSING_GRID`. Do not overclaim the 1.2 s reversal as 3-grid verified or steady state.
   - R3 frozen label-permutation `equiv_pass = False` (`~2.142 um`) initially contradicted expected permutation symmetry until the material-row vs vertex-label convention was identified; frozen result is reported verbatim alongside the post-hoc fixed-row reflection `Q` result (`~1e-11` to `1e-14 m`) confirming true spatial equivariance.
   - a010 frozen synthesis script failed once on partial-run ledger cross-check convention (nominal cutoff vs full-substep tail); sealed unchanged (`a010`) and fixed cleanly in fresh `a011` without touching any physics.

## Reproduce

All commands below use placeholders `<repo>` (repository root directory) and `<LOCKED_PYTHON>` (locked T002 `a003` venv interpreter). Never use system Python for numpy scripts. Set `PYTHONDONTWRITEBYTECODE=1` and `-B` on every Python invocation. Do not run `py_compile`. Each sealed attempt directory must be copied to a scratch working directory before re-running its scripts (never write into sealed attempt directories); the commands below show the original working-directory invocations for provenance, and `handoff.md` re-running of `a011` synthesis can also be done by copying `a011` to a scratch folder (its scripts resolve paths via `Path(__file__).resolve()`).

### 1. Verify sealed integrity (read-only, safe on original directories)

Using Git Bash starting at `<repo>` root (works directly on originals because `sha256sum -c` is read-only). Note manifest path conventions differ: all T011 attempt manifests (`a001`-`a011`) and the two review manifests use paths relative to their own directory (`./` style in reviews), whereas `runs/T010/a014/SHA256SUMS.txt` stores repository-root-relative paths and must therefore be checked from `<repo>` root:
```bash
cd "<repo>"
for d in runs/T011/a001 runs/T011/a002 runs/T011/a003 runs/T011/a004 runs/T011/a005 \
         runs/T011/a006 runs/T011/a007 runs/T011/a008 runs/T011/a009 runs/T011/a010 \
         runs/T011/a011 runs/T010/review_gpt_01 runs/T010/review_gpt_02; do
  (cd "$d" && sha256sum -c SHA256SUMS.txt > /dev/null) && echo "$d OK"
done
sha256sum -c runs/T010/a014/SHA256SUMS.txt > /dev/null && echo "runs/T010/a014 OK (checked from <repo> root)"
```
Expected: every directory prints `OK` (all 10 pre-a011 T011 manifests and T010 manifests were also hash-verified by Python in `E000543`/`E000544` with 0 missing / 0 bad / 0 extra after normalizing `./` and repo-relative prefixes).

### 2. Rebuild `a011` replay, figures, and headless smoke test in strict mode (recommended scratch copy)

Because `a011` inputs are external sealed attempts referenced relative to `<repo>` (`REPO = ROOT.parents[2]`), to test a scratch rebuild without touching sealed `a011`, copy `runs/T011/a011` to `<repo>/runs/T011/a011_repro_tmp` (a new sibling depth-3 folder so `ROOT.parents[2]` is still `<repo>`), delete its `replay.html`, `data/replay_*`, and `data/figures` inside the **copy only**, then from `<repo>`:
```bash
export PYTHONDONTWRITEBYTECODE=1
export T008_ATTEMPT_ROOT="<repo>/runs/T011/a011_repro_tmp"
cd runs/T011/a011_repro_tmp
"<LOCKED_PYTHON>" -B src/build_replay.py
"<LOCKED_PYTHON>" -B src/build_figures.py
node --check data/replay_script.js
node src/smoke_replay.js
```
Expected stdout (identical to recorded `logs/replay_stdout.txt`, `logs/fig_stdout.txt`, `logs/smoke_stdout.txt`):
- `REPLAY_BUILD scenarios 35 html_mb 16.15 strict=True pulse_recovery=True`
- `FIGURES_BUILD classes 8 svg_files 20`
- `SMOKE_OK scenarios=35 drawCalls=837214 pulseRec=true`
Expected checks: all four commands exit `0` with empty stderr; `data/replay_bundle_manifest.json` has `strict_seal_verified: true`, `has_completed_pulse_recovery: true`, `recovery_partial: false`, `work_ledger_crosscheck_max_abs_err: 0.0`, and `html_sha256` equal to `c5a44dcd99bff54658808c4f58e13232f7dc6826e9013c8651435522d6378712` (deterministic byte-identical HTML); `data/figures/figures_index.json` has `n_classes: 8`. After checking, remove only the scratch `a011_repro_tmp` copy -- leave sealed `a011` untouched.

Original recorded execution environment in `a011`: cwd `runs/T011/a011`, `T008_ATTEMPT_ROOT` set to that attempt's absolute path, interpreter `<LOCKED_PYTHON>` with `-B`, `PYTHONDONTWRITEBYTECODE=1`. `code_snapshot/` and `data/code_hashes.json` (sha256 `0d76cdaa6e670798134ff17f2285639bfef5e67fe4c6ecf11cb80feaf365728d`, 9 entries) freeze exact script and parameter hashes.

### 3. Re-run earlier solver stages (only in fresh attempts, not sealed directories)

Each solver stage has its own frozen `pre_registration.md`, `code_snapshot/`, `params/`, and `data/code_hashes.json`, and was run from its own attempt directory with `PYTHONDONTWRITEBYTECODE=1`, `T008_ATTEMPT_ROOT=<abs attempt dir>`, and `<LOCKED_PYTHON> -B`:
- Spin G4-G7 (`a003` `src/run_refinement.py`, analysis in `a004` `src/analyze_refinement.py` on copied raw data).
- Stability (`a005` `src/run_stability.py`, then frozen `src/analyze_stability.py`; expect harness exit `1` by frozen convention because 15 slots failed Newton, with 25 completed and 12 budget-skipped).
- Constants/horizons (`a008` `src/run_a008.py` then `src/analyze_a008.py`).
- Waveforms/R3/R4 (`a009` `src/run_a009.py` then `src/analyze_a009.py`).
Solver re-runs take ~1 to 1.1 hours cumulative child wall per large harness (parallelizable only across disjoint fresh attempts with separate budgets, as pre-registered). All harnesses are deterministic (`max_x_diff = 0.0` on repeated runs) except hard OS wall-timeout slots (`WALL_TIMEOUT_ABORT`) whose cutoff times depend on machine wall clock.

## Evidence

Evidence classes follow `WORKBUDDY.md`: `SOURCE` (manuscript/author code/sealed prior inputs), `OBSERVED` (directly computed outputs from runs/files), `DERIVATION` (mathematical/analytic consequence applied to observed values or formulas), `INFERENCE` (bounded interpretation), `UNKNOWN` (unresolved or unobserved). In Philip's Chinese summary these correspond to observed facts, verified mathematical derivations, reasonable inferences, and unresolved problems.

### Sealed attempt and external evidence ledger

| Directory / reference | Status | Files in manifest | SHA256SUMS.txt sha256 | Ledger receipts / role |
|---|---|---|---|---|
| `runs/T011/a001` | Sealed FAIL (preserved) | 16 | `6819764ca0df96c44909c98f08543291bec1f098c125561bbd5a324c11dc6776` | E000440 FAIL, E000441 seal; superseded by a002 |
| `runs/T011/a002` | Sealed PASS | 23 | `e256c94bb833eefb19a55b686622f30c7d161df625d4a1f130c1872b9e09d627` | E000442-E000444; errata, natural vs net separation, timescales |
| `runs/T011/a003` | Sealed FAIL analysis (8/8 sims COMPLETED and valid) | 95 | `4feb002cb0cc8ecb2618a9e07a67f13e5d6c5f9f97164a5a718712367f94de8a` | E000446-E000450; G4-G7 raw runs |
| `runs/T011/a004` | Sealed PASS (analysis retry of a003) | 96 | `e25189a92dfd24356304cdbaa8b1a46b78c93caf5f96c88e10d2f13d16138532` | E000451-E000453; Q2/Q5 REFERENCE_ESTABLISHED at G7 |
| `runs/T011/a005` | Sealed (harness exit 1 convention, analysis exit 0) | 409 | `2d8d544657d04ab95a95a2285778dc87947d8db985b333a64a9517b7607f3d5d` | E000491-E000493; exact equilibrium and 5-class stability |
| `runs/T011/a006` | Sealed interrupted partial | 140 | `537466220398f39180fee48cdba9131523f3ea152ca14e36571a5f1b2fc9e2c4` | E000463 CORRECTION hard wall cap, E000464 FAIL, E000465 seal |
| `runs/T011/a007` | Sealed FAIL preflight (0 runs) | 35 | `e0ef0efb30e5e8bf1555599739071f342753649a0bddcd2c304e0ec913ec4985` | E000473; `KeyError k_cell` preflight, superseded by a008 |
| `runs/T011/a008` | Sealed PASS (24 COMPLETED, 5 WALL_TIMEOUT_ABORT) | 403 | `8f8833fe6443c0147363ce24020371911bbc4a45d5483358e4e3dfe76375ae32` | E000498-E000502; constant drive, H02/H12 horizons |
| `runs/T011/a009` | Sealed PASS harness/analyzer exit 0 (51 COMPLETED, 7 FAILED) | 823 | `36c93124d1f260a7b0614e5d8c0fe79535cbe7252bb9b9b4f329fb8a569ebac7` | E000478-E000525 (analyzer PLAN E000521, results E000523, seal E000525); waveforms, R3, R4 |
| `runs/T011/a010` | Sealed FAIL post-freeze script cross-check | 27 | `bf742b9c4422acc8723017b7b3b0e390fd79f61b68ac0c0ad605cbc2d43ec2f6` | E000528-E000533; frozen preserved, superseded by a011 |
| `runs/T011/a011` | Final synthesis, sealed after this file (see final seal OBS and READY_FOR_REVIEW receipts) | self-excluded from SHA256SUMS.txt; count in seal OBS | Reported in final seal OBS receipt | Freeze E000539, strict PLAN E000540 / OBS E000542, pre-seal audit E000543/E000544 |
| `runs/T010/a014` (external sealed input) | Sealed T010 archive | 286 | `f4d1347682c48e1bafaf501fec890c72891ce5c737f7d2f02c5801c4256a7c4b` | Verified read-only in E000504 and E000544 audits |
| `runs/T010/review_gpt_01` | Sealed GPT review 1 | 4 | `2bff8859cafe7963a586b03fd4bcf703de939e9ca2d4729ef51da27f97710ba5` | Matches E000432 |
| `runs/T010/review_gpt_02` | Sealed GPT review 2 | 76 | `261b4fa5dafb0f2b6740bda6baf6781cff8ccccc119ada75b05865a34665615f` | Matches E000432; E000430 numbers |

All 13 previously sealed directories above were re-audited read-only immediately before writing this handoff (`E000543`/`E000544`): **0 missing, 0 bad hash, 0 unlisted extra, 0 `__pycache__` in every manifest**.

### Primary data products in sealed attempts (for reviewer lookup)

- `a002/data/`: paired metric tables, `errata.md`, `duration_notes.md`, `summary.md`.
- `a004/data/refinement_metrics.csv`, `summary.md` (Q2/Q5 pair pass/fail and provisional G7 reference).
- `a005/data/`: `stab_classification.csv` (note: non-completed rows carry placeholder label `"NOT_RUN"` in CSV column while status column distinguishes 15 `FAILED` from 12 `NOT_RUN_BUDGET`, documented in `a005/summary.md`), static equilibrium check JSON/CSV, `summary.md`.
- `a008/data/`: `a008_net_credibility.csv`, `a008_net_timeseries.csv`, `a008_noncompleted_diagnostics.csv`, `a008_odd_symmetry_residual.csv` (0 data rows -- negative-drive symmetry unobserved), run metrics and index.
- `a009/data/`: `a009_net_credibility.csv`, `a009_r4_net_summary.csv`, `a009_r3_axial_symmetry.csv`, `a009_r3_equivariance.csv` (verbatim frozen `False` rows), `a009_determinism_check.csv` (6/6 bit-identical), `a009_pulse_recovery.csv`, `a009_noncompleted_diagnostics.csv` (7 FAILED rows with exact `t_last`, `q` range, `d_min`), `a009_periodic_cycles.csv` (0 data rows), `a009_summary.json`, `summary.md`.
- `a011/replay.html`, `a011/data/replay_bundle.json`, `a011/data/replay_bundle_manifest.json`, `a011/data/figures/` (20 SVGs + `figures_index.json` + notes), `a011/summary.md`, `a011/manifest_index.md`, `a011/logs/postfreeze_verify_summary.txt`.

### Explicit UNRESOLVED / UNOBSERVED / FAILED inventory (do not overclaim)

- `UNRESOLVED` (long-horizon or asymptotic physics):
  - Asymptotic stability/recovery of perturbed equilibrium beyond early windows: 4 `stretch` candidates returned a candidate trend early but 0.3 s counterparts failed; 15 stability slots failed Newton; 12 slots `NOT_RUN_BUDGET` (reserve-gate skipped, not evidence about physics). 0.3 s perturbed stability UNRESOLVED.
  - Whether residual deformation after switch-off decays to zero at long times (`t >> 0.4 s`): `4S` pulse retains ~84% of net mean-edge shift at `0.40 s` and half-decay is not reached; longer runs hit Newton faults. UNRESOLVED.
  - Steady state at `1.2 s`: even on G1 where `pos_const` completed, deformation is still evolving (and `2S2D` `e01-e23` is still growing at `1.2 s`); no steady state is claimed.
  - High-spin stress generality: G7 provisional reference is established for Q2 and Q5 original conditions, but Q2 G4-G5 fails early `w` and arbitrary high-spin initial conditions were not re-tested; T010 A5 and `E000434` verdicts stand.
- `UNOBSERVED_MISSING_GRID` (formal Section 10 three-grid label):
  - All `WP04` and `WP12` rows in `a009_net_credibility.csv` (`960` and `384` rows respectively) because required grid pulse runs failed before completing horizon.
  - `H02` (`T=0.2 s`) and `H12` (`T=1.2 s`) `pos_const` formal 3-grid rows in `a008` (`H02` has G1/G2 agreement quoted directly, G3 missing; `H12` is G1-only).
  - R3 rows are not in `a009_net_credibility.csv` (3-grid agreement quoted directly from per-grid values, `E_grid32` ~`3.4e-11 m` vs signal `2.245e-5 m`).
- `UNOBSERVED` (not observed at all in completed trajectories):
  - `neg_const` 50 ms geometric response and positive-vs-negative odd-symmetry check: 0 completed runs (5 `WALL_TIMEOUT_ABORT` micro-stepping traps in `a008` + 1 `FAILED` in `a006`). Only tiny opposite-sign radius response at `t = 0.3125 ms` is observed (`+/-0.0008 um`).
  - 3-cycle `periodic_sine` repeatability (0 completed cycle rows; runs fault at `~0.3999 s` or `0.1498 s`).
  - `2S2D` full-horizon (`T=0.4 s`) pulse recovery (G1 fails `0.2224 s`, G2 fails `0.3873 s`).
- `UNRESOLVED_WITHIN_UNC` and `UNRESOLVED_SIGN_FLIP`: Section 10 labels meaning net signal not distinguishable above `U_num` or fine-grid sign test failing. Many `UNRESOLVED_SIGN_FLIP` rows are identically zero symmetric shape metrics (`4S`, `4D` `e01-e23`) -- `UNRESOLVED` does not mean proven absence of every physical effect, just not resolved as a non-zero credible net drive by the frozen rule.
- Failed execution attempts preserved unchanged: `a001`, `a003` (analysis only), `a006` (interrupted partial), `a007` (preflight), `a010` (synthesis cross-check), plus 15 FAILED slots in `a005`, 5 `WALL_TIMEOUT_ABORT` in `a008`, and 7 FAILED slots in `a009`. `a011` itself had clean pre-freeze dev tests and clean strict post-freeze execution (no post-freeze code changes after `E000539`).

## Question for Omar

1. **`q = 1` C1 kink regularization (scientific permission question only -- NOT implemented or tested)**: In the author material law (Appendix B), the radial stiffness jumps by a factor of 80 (`125 N/m` compression with normal damping vs `1.5625 N/m` cohesive stretch with zero normal damping) at exactly `q = 1`, which is also our static rest equilibrium. Unloading (`u -> 0` from stretch or negative `u`) drives the solver repeatedly through this switch, causing both Newton-after-16-bisections failures and non-faulting micro-stepping traps (`k ~ 1e-7 s`). From the authors' physical standpoint, is `q = 1` intended as a strictly non-smooth contact/cohesion transition, or would a narrow physically motivated regularization (smoothing width, damping continuity across `q = 1`) be scientifically permissible in a future author-sanctioned study? WorkBuddy has not changed any physics and will not without author approval.
2. **Interpreting negative-drive absence**: Given that `neg_const` from exact rest stalls within `0.31-0.40 ms` due to the compressive kink while producing opposite-sign nanometer-scale radius change, should negative-drive tests in future work start from a slightly pre-stretched `q > 1` equilibrium (if another free equilibrium exists), or is the immediate `q -> 1` compression stall itself considered an intrinsic physical property of the material model to report? (We did not search for other equilibria beyond authorized scope and never substituted far-apart non-interacting particles.)
3. **Cross-grid verification of long-time branch**: Do the authors want a targeted follow-up filling G3 at `T = 0.2 s` and G2/G3 at `T = 1.2 s` (and finer or better-conditioned long-horizon runs past `t = 0.3513 s` where `4S` pulse currently faults) to test whether the G1-observed `2S2D` directional reversal (`-4.93 um` at 50 ms to `+233.84 um` at 1.2 s, zero crossing `~0.203 s`) and slow recovery asymptote hold on refined grids?
4. **Missing layout figure in prompt text**: After the sentence stating Philip's desired next-round experiment design, the pasted prompt contained only blank lines (verified verbatim in the session transcript: the Chinese sentence ends with a period and is followed by 21 newline characters before the next paragraph, with no image or layout table attached). Consequently we implemented R1-R4 strictly from the explicit text specifications and frozen composition table (`4S`, `3S1D`, `2S2D`, `1S3D`, `4D` on `X0`, plus `Xrot` and `Xperm_pos` for R3 symmetry verification), and did NOT invent unspecified non-equivalent geometries or separately registered extra geometry designs. Could Philip confirm what layout figure was intended there (e.g. a non-regular tetrahedral geometry, a specific `2S2D` arrangement with different symmetry, or a non-colocated signal broadcast layout)? If a genuinely non-equivalent geometry is desired, we can design and register it via a separate pre-registered PROPOSAL.
