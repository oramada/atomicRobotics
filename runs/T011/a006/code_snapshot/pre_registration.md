# T011 a006 pre-registration: R1/R2 paired constant-drive from verified rest

Frozen before any R1/R2 simulation in a006. Evidence classes: SOURCE (manuscript /
protocol / formal rules), DERIVATION (exact math), OBSERVED (solver outputs),
INFERENCE (interpretations), UNKNOWN.

## 0. Prerequisite verification gate (task section 6: verified rest first)
Initial state for every run in a006 is the exact regular tetrahedron at touching
rest: `TET(edge = 0.05 m)` coordinates `X0` from `params/r12_params.json`
(identical to a005 `stab_params.json` X0), `z_i = 0` (`r_i = h = 0.025 m`),
`q_ij = 1`, `v_i = w_i = 0`, `gamma_i = 1`, `dissipation_enabled = True`,
`pair_order = "fwd"`, no fixtures, no added springs/rods/damping/cohesion, no
manual velocity or symmetry resets. This initial state is already verified:
- Algebraically (`runs/T011/a005` OBS E000456): `verify_static.py` exit 0 for
  4S, 4D, 3S1D, 1S3D, 2S2D with `|F|, |M|, |dz/dt|, |grad_z| <= 1e-15`, energy
  `-6*coh = -2.34375e-4 J`, one-sided pair stiffness `k_left ~ 125 N/m`,
  `k_right = 1.5625 N/m` (ratio 80:1).
- Dynamically on unperturbed scheme C (a005 Group 0 completed runs, checked
  before a006 freeze): G1/G2/G3 over 0.05 s have `max|x - X0| = 0.0`,
  `max|z| = 0.0` at every nominal node (160/320/640 substeps respectively).
Four-particle early-spin accuracy context: a004 established G7 as provisional
reference for Q2 and Q5 under legacy tolerances (OBS E000453). R1/R2 runs start
at rest (`w=0`) with small drive `|u| <= 0.15` and are evaluated on scheme C
grids G1/G2/G3 with Section 10 net-drive credibility screens (never assumed
accurate from raw trajectory decimals alone).

## 1. Engine extension and mandatory pre-flight regression
Formal drive law (SOURCE, manuscript sec:physics and sec:controls and sec:num):
`|u| <= 1`, `|du/dt| <= 8` in reference units; controller period `0.01 s` with
linear interpolation between ticks; base max step `k0 = 0.01/32 = 3.125e-4 s`,
local limits halved per finer grid; split at command changes.

`engineN` supports only `const` and `ramp_hold`. Per ledger PROPOSAL E000458,
`src/engineN_ext.py` is a copy of `src/engineN.py` with ONLY `make_u_fn`
extended by `"pwl"` (piecewise linear through `points`, validated `t_0=0`,
increasing times, `|u|<=1`, segment `|slope|<=8`, constant hold after last
point) and `"sine"` (validated `|A|<=1`, `2*pi*f*|A| <= 8`). `engineN.py` and
`physicsN.py` remain byte-unchanged (expected sha256 checked in
`verify_ext_engine.py`:
`engineN.py` `51a020ecac00359af307d18a3ef0460ba58ecb579e4fc24cdfd455ad2bff5903`,
`physicsN.py` `f25932a68862306cb9800efb68960cd797510736da700b4cd37121d128ace6cc`).

Mandatory gate before `run_r12.py`: run `src/verify_ext_engine.py`; require
exit 0. It verifies:
- `const` and `ramp_hold` `u_fn` identical on 10001 sample times (`diff = 0.0`).
- Full trajectory regression from compressed TET(0.048) rest (active contact
  and friction) at `T = 0.01 s` on G1 for `const u=0.15` and
  `ramp_hold(u_max=0.15, slew=1.5, t_kink=0.1)`: `*_nominal_states.csv` and
  `*_substeps.csv` numeric max diff `0.0` between `engineN` and `engineN_ext`.
- Legality of a006 signals and rejection (`ValueError`) of slope > 8, `|u| > 1`,
  sine slope > 8, sine `|A| > 1`.

## 2. Compositions, signals and grids (R1 and R2)
Compositions (both from identical X0, matching T010 Q4 material placement):
- R1 `4S`: rows `[MAT_S, MAT_S, MAT_S, MAT_S]`, `MAT_S = [0.5, 0.8, 1.2, 1.0]`.
- R2 `2S2D`: rows `[MAT_S, MAT_S, MAT_D, MAT_D]` (S at particles 0,1; D at 2,3;
  `MAT_D = [0.5, 0.5, 0.6, 2.0]`). SS edge is `e01`, DD edge is `e23`, the 4
  cross SD edges are `e02, e03, e12, e13` (mathematically equal by the symmetry
  swapping 0<->1 and 2<->3; solver symmetry deviation is measured, not assumed).

Signals (`u(0) = 0`, `u_kinks` set to interior breakpoints `[0.01, 0.02]` for
`pwl` and `[]` for `off`; exact solver kink split uses `u_kinks`):
- `off`: `{"type": "const", "value": 0.0}` (`u(t) = 0`).
- `pos_const`: `pwl` points `[[0.0, 0.0], [0.01, 0.08], [0.02, 0.15]]`, then
  constant hold `+0.15`. Segment slopes `8.0` and `7.0` (`<= 8`), breakpoints on
  `0.01 s` clock, `|u| <= 0.15 <= 1`. Positive constant target `0.15` (same
  magnitude as T010 S1, but slew-legal on the formal clock; for `t >= 0.02 s`
  strictly constant).
- `neg_const`: `pwl` points `[[0.0, 0.0], [0.01, -0.08], [0.02, -0.15]]`, then
  constant hold `-0.15` (slopes `-8.0` and `-7.0`, exact negative mirror of
  `pos_const`).

Grids G1, G2, G3 (scheme C halving rule, identical to T010 G1-G3 and a005):
- G1: `k = 3.125e-4 s`, limits `omega 0.2 / lambda 0.2 / rel_motion 0.0025`
- G2: `k = 1.5625e-4 s`, limits `0.1 / 0.1 / 0.00125`
- G3: `k = 7.8125e-5 s`, limits `0.05 / 0.05 / 0.000625`

## 3. Stage A benchmark + base paired matrix (fixed, 18 runs, T = 0.05 s)
Order: `comp` in (`4S`, `2S2D`), `signal` in (`off`, `pos_const`, `neg_const`),
`grid` in (1, 2, 3). Run IDs `b0_<comp>_<sig>_g<g>`, `off_run_id` =
`b0_<comp>_off_g<g>`. All `T = 0.05 s` (integer multiple of `k` on all grids:
160/320/640 nominal intervals).

Prior substeps and wall estimates (before running):
- Expected substeps per 0.05 s run: nominal 160 (G1), 320 (G2), 640 (G3) plus
  command-kink splits at 0.01 and 0.02 s and screen/event splits -> roughly
  170-900 substeps on driven runs, 160/320/640 on `off`.
- Prior `wall_est` (`west_prior`): `off` 5 s (G1/G2) and 10 s (G3); driven
  (`pos_const`, `neg_const`) 30 s (G1), 70 s (G2), 150 s (G3). Prior Stage A
  total wall ~ 2*(3*5 + 2*(30+70+150)) - off G3 adj ~ 950 s; expect ~ 700-2000 s.
- Stage A per-slot budget gate: launch iff `w_cum + 1.5*west_prior(g, sig) <=
  B_cap` (`B_cap = 4200 s`). Stage A measured walls double as the calibration
  benchmark for Stage B horizon choice (task section 11 short-benchmark rule).

## 4. Stage B medium-horizon block (deterministic package selection)
After Stage A, define measured mean harness wall `w_meas(comp, g, sig)` from
completed Stage A runs (fallback `west_prior` if none completed for that key).
Estimated wall of a fresh run at horizon `T`:
`w_unit(comp, g, sig, T) = w_base * (T / 0.05) * 1.4` (1.4 transient margin).
Estimated substeps scale with the same factor `T/0.05 * 1.4` applied to
measured Stage A substeps (reported after run; selection uses wall).

Candidate packages in fixed priority order (all cover `comps` and `signals`
listed, on all grids G1/G2/G3):
0. `T = 0.3 s`, signals `[off, pos_const, neg_const]`, comps `[4S, 2S2D]` (18 runs)
1. `T = 0.2 s`, same full set (18 runs)
2. `T = 0.2 s`, signals `[off, pos_const]` (12 runs; negative medium omitted if budget-bound, then 50 ms negative still observed)
3. `T = 0.1 s`, full set (18 runs)
4. `T = 0.1 s`, signals `[off, pos_const]` (12 runs)
5. `T = 0.05 s`, full set (0 new runs; exact deterministic duplicate of Stage A, reused)

Selection rule: compute `est_cost(pkg)` = sum of `w_unit(comp, g, sig, pkg.T)`
over all runs in package that are NOT duplicates of Stage A (duplicates occur
only when `pkg.T == 0.05`). Choose the FIRST package with
`est_cost <= B_cap - w_cum_after_stage_A - 60.0`. If none qualifies, choose
package 5 (no new runs). Record all `est_cost` values and choice in
`data/stage_b_selection.json`.

Execution order inside chosen package (`T > 0.05`): iterate `comp` in
`pkg.comps` order, then `sig` in `["off", "pos_const", "neg_const"]` filtered to
`pkg.signals`, then `g` in `(1, 2, 3)` so complete grid triplets run first for
each (comp, signal). Run IDs `b1_<comp>_<sig>_g<g>`, `off_run_id` =
`b1_<comp>_off_g<g>`. Per-slot launch gate:
`w_cum + 1.5*w_unit(comp, g, sig, T) <= B_cap`.

Unified budget-stop rule across Stage A and Stage B: the first time ANY slot
fails its budget-gate inequality, set `budget_stopped = True` and mark that
slot and ALL later slots in both stages `NOT_RUN_BUDGET`. Never kill a launched
run. `B_cap = 4200 s` is total harness wall across Stage A and B (plus pre-flight
regression runs logged separately, expected ~ 20-60 s wall).

Solver failures inside `run_trajectory_c` (`status != COMPLETED`) are never
re-run with relaxed parameters and never deleted: harness records `FAILED` and
its `failure_reason`, continues its frozen loop, and exits 0 when the loop
finishes (exit 0 means harness integrity, not all-physics-pass). A net-drive
comparison requiring a failed or skipped run is marked
`UNOBSERVED_MISSING_GRID` (never interpolated or borrowed from another grid).

Physics horizon context (SOURCE/DERIVATION from a002): isolated response time
constants are `tau_S = eta/kappa = 1.2 s`, `tau_D = 0.3 s`; isolated z_S(t) and
z_D(t) at `u = 0.15` cross at `t_cross = 0.191157425 s`. Therefore 0.05 s and
even 0.1-0.3 s are NOT asymptotic steady-state horizons for S; recovery after
switch-off, pulse and periodic repeatability belong to a007 and are reported
`NOT_MEASURED_IN_a006` here (never faked).

## 5. Metrics computed (task section 9 groups 1-3 and net contribution 9.4)
All on nominal states `t` (common `k_cell` clock, exact on/off time alignment
verified to `<= 1e-15 s`):

Group 9.1 (per-particle):
- `z0..z3`, actual radius change `dr_i = r_i - h` with `r_i = h*exp(lambda*z_i)`
  (`dr_i` reported in m and `dr{i}_end_um`), `W_drive` and `W_drive_0..3` and
  `D_resp`, `D_resp_0..3` cumulative from substep records (two-pointer/searchsorted
  on `t_end <= t_nom + 1e-12`), cross-checked against `summary_core` ledger totals
  (`cum_vs_ledger_max_diff` reported), plus `D_contact_n`, `D_contact_t`.
- Same-material internal consistency diagnostics: `|z0 - z1|` (S-S pair in
  2S2D) and `|z2 - z3|` (D-D pair) endpoints, and SD-edge spread
  `max(e02,e03,e12,e13) - min(...)` (symmetry preservation check).

Group 9.2 (structure size and geometry):
- Six edges `e01..e23`, `mean_edge`, signed `V` (`det/6` with vertex order
  p0; p1,p2,p3) and absolute volume `V_abs = |V|`, `A_base` (area of triangle
  p1,p2,p3), `H = 3V/A_base` and `H_over_base_edge = H / mean(e12,e13,e23)`,
  uniform scale `scale = mean_edge / mean_edge(0)` and relative mean edge
  change `mean_edge/mean_edge(0) - 1`.

Group 9.3 (shape beyond uniform scaling):
- Normalized edges `d_hat_ij = d_ij / mean_d` (`n01..n23`), edge spread /
  mean (`edge_rel_spread`), coefficient of variation of the 6 edges `edge_cv`
  (`std` population / `mean_edge`), `e01_minus_e23` (SS minus DD in 2S2D).
- Post-scale shape deviation: centered positions divided by current
  `mean_edge`, `Xu(t) = (x - x_bar)/mean_edge`, compared to initial rest
  `Xu_ref = (X0 - X0_bar)/0.05` via Kabsch optimal PROPER rotation (SVD with
  determinant sign correction so mirror reflections are not counted as rigid
  rotations): `shape_dev_norm(t)` (dimensionless), and
  `shape_dev_um(t) = shape_dev_norm(t) * mean_edge(0) * 1e6` (shape deviation
  expressed in micrometers at initial edge scale, excluding global size
  change, translation and rotation). A pure radius change with unchanged
  centers shows up in `dr_i` and `q_ij` and NOT as center-shape change.

Group 9.4 (net drive contribution and paired comparisons):
- On identical physical times: `dY(t) = Y_on(t) - Y_off(t)` computed on each
  grid for all 28 `NET_METRICS`. Un-driven drift of each window is measured
  directly from `Y_off` (`off_drift = max|Y_off(t) - Y_off(t0)|`).
- Summaries per window: `end` (value at window last node, plus full-run
  endpoint), `peak_abs` (signed value at argmax |dY| and its time `t_at`),
  `tw_mean` (trapezoidal time integral divided by window duration). Windows:
  `w5ms` `[0, 0.005]`, `w20ms` `[0, 0.02]` (ramp phase), `w50ms` `[0, 0.05]`,
  `full_run` (`0` to run `T`), `post50ms` `[0.05, T]` (only if `T > 0.05`).
- Recovery after off and multi-cycle repeatability: NOT APPLICABLE to constant
  hold signals (drive never switches off in a006); explicitly reported as
  deferred to a007 pulse/periodic runs, never estimated from constant runs.
- Forward vs reverse signal comparison: per grid compute
  `odd_residual = dY_pos + dY_neg` and `abs_half_diff = 0.5*|dY_pos - dY_neg|`
  and `odd_ratio = |dY_pos + dY_neg| / max(|dY_pos| + |dY_neg|, 1e-30)` for
  `end` and `tw_mean` on all windows. `odd_ratio = 0` means perfectly
  opposite-signed deformation; positive/negative distinguishability is
  assessed together with net-drive credibility (Section 10 below).

## 6. Frozen Section 10 net-drive credibility rules
Computed for `pos_const` and `neg_const` on metrics in `NET_METRICS` and
summaries `end, peak_abs, tw_mean` in every valid window, ONLY when all three
grids G1, G2, G3 have `COMPLETED` on and matched off runs (otherwise
`verdict = UNOBSERVED_MISSING_GRID`, no numeric pass claimed).

For each net scalar summary, let `net_1, net_2, net_3` be values at G1, G2, G3:
- Grid-refinement change of net effect: `E_grid21 = |net_2 - net_1|`,
  `E_grid32 = |net_3 - net_2|`, convergence ratio `conv_ratio = E_grid32 / E_grid21`
  (reported; `""` if `E_grid21 == 0`).
- Raw-trajectory grid change for contrast: `raw_on_diff_g32 = |Y_on_3 - Y_on_2|`
  of the same summary on G3 vs G2 (`NaN` for `peak_abs` where argmax times can
  differ; `end` and `tw_mean` reported) -- shows why net-drive across grids is
  compared on net differences, not raw trajectories.
- Un-driven drift term `E_off = max(off_drift_g2, off_drift_g3)` on the same
  window (includes accumulated un-driven solver round-off/drift).
- Floating-point noise floor `E_fp = 64 * machine_eps * scale_ref` with
  `machine_eps = 2.220446049250313e-16` and `scale_ref` = `1.25e-4` for volume
  metrics (`V`, `V_abs`), `2.5e-3` for `A_base`, `1e-4` for `W_drive` and
  `D_resp`, and `0.05` otherwise (lengths in m and dimensionless metrics use
  `0.05`, conservative relative to ~1 values).
- Combined numerical uncertainty estimate `U_num = max(E_grid32, E_off, E_fp)`.
  Explicitly labelled an ESTIMATE, not a strict mathematical error bound.
- Adjacent fine-grid sign consistency: `sign_fine_ok = (net_3 * net_2 > 0)`
  (strictly nonzero and same sign on G2 and G3). G1 sign consistency is
  visible in `net_g1` column but the formal screen requires adjacent FINE pair
  G2-G3 (and `E_grid32` small relative to `|net_3|` via `above` below).
- Credibility decision (`credible_net`):
  `credible_net = sign_fine_ok AND (abs(net_3) > U_num)`.
  Verdict labels:
  - `RESOLVED_SIGN_AND_ABOVE_UNC` if `credible_net` true.
  - `UNRESOLVED_SIGN_FLIP` if not `sign_fine_ok` (sign unstable on fine grids;
    NEVER interpret a nonzero decimal as a real directional effect).
  - `UNRESOLVED_WITHIN_UNC` if sign consistent on G2/G3 but `abs(net_3) <= U_num`
    (indistinguishable from grid change / drift / noise).
- Pre-registered exploratory screen `screen_10x = (abs(net_3) > 10*U_num)`:
  explicitly reported as `net effect > 10x main estimated numerical uncertainty`,
  NOT a strict mathematical error bound and NOT required for `credible_net`
  (both columns reported so readers see both levels).

## 7. Reproducibility checks, outputs and figures
- Prefix determinism check: every completed Stage B run with `T > 0.05 s` is
  compared to its Stage A counterpart of same `(comp, signal, grid)` on the
  first `n_A` nominal times (`[0, 0.05]`): `max|x_b - x_a|` and `max|z_b - z_a|`
  written to `data/r12_prefix_check.csv` (expected `0.0` because `T` only sets
  nominal loop count in engine; any nonzero is reported honestly).
- Energy ledger identity and cumsum checks: max `|ledger_identity_gap|` and max
  difference between substep cumsum endpoint and `summary_core` ledger totals
  reported in `r12_summary.json`.
- Outputs: `data/ext_engine_verification.json`, `data/r12_runs_index.csv`,
  `data/stage_b_selection.json`, `data/r12_run_metrics.csv`,
  `data/r12_net_timeseries.csv` (subsampled to <=2000 nodes per series for 8
  key metrics; exact unthinned scalar summaries in `r12_net_long.csv`),
  `data/r12_net_long.csv`, `data/r12_net_credibility.csv`,
  `data/r12_prefix_check.csv`, `data/r12_summary.json`, and diagnostic SVGs in
  `data/figures/` (net mean edge, net post-scale shape deviation, net
  `e01-e23` across G1-G3 for pos and neg, and per-particle/radius mean change
  curves `r - h`). Full Section 8 curated figure set and interactive HTML
  replay are produced in the final visualization attempt from sealed data.
