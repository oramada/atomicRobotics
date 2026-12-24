# T011 a008 Pre-Registration (R1/R2 completion + staged horizons): R1/R2 constant-drive completion and Section 8 staged horizons (wall-capped child processes)

Evidence classes used below: SOURCE (manuscript / review), OBSERVED (completed sealed runs or measured static checks), DERIVATION (analytic algebra), INFERENCE (prior expectation only, not a result), UNKNOWN (not yet observed). All text and outputs in this attempt are English ASCII. No author code, sealed attempts, T006-T010 files, or ledger files are modified by this attempt (except ledger additions through ledger.py only).

## 1. Question and scope

- Complete R1 (4S) and R2 (2S2D) paired constant-drive experiments from the exact verified interacting rest state X0 (regular tetrahedron edge 2h = 0.05 m, q = 1, z = 0, v = 0, w = 0) on scheme C, after a006 was externally interrupted and sealed as an incomplete partial attempt (seal OBS E000465; correction E000463; FAIL E000464).
- Include negative constant u = -0.15 bounded attempts on G1-G3 (2S2D) and G2-G3 (4S; G1 already observed FAILED in sealed a006 in 2.27 s at substep 16, t=0.001982 s, q_pre near 1.00000125).
- Address manuscript Section 8 durations and staged horizons honestly: tau_S = eta_S/kappa_S = 1.2 s and tau_D = 0.3 s (SOURCE/DERIVATION from sealed a002); 5 ms is only 0.004167 tau_S and 0.016667 tau_D. Staged horizons T = 0.05 s (base), T = 0.2 s (near isolated crossing time t_cross = 0.191157425 s; 0.1667 tau_S and 0.6667 tau_D), and T = 1.2 s (= tau_S and 4 tau_D, G1 only exploratory). Long-horizon affordability is tested under explicit hard OS wall caps; steady state or recovery is NEVER claimed without completed trajectories.

## 2. Source and frozen physics/numerics

- SOURCE: manuscript control limits |u| <= 1, |du/dt| <= 8, tick period 0.01 s with u(0) = 0 and linear interpolation between ticks, base max step k0 = 0.01/32 = 3.125e-4 s, exact splitting at command kinks, core diameter parameter relation core_d = 1.4h = 0.035 m (E000433). Contact/kink structure: both MAT_S and MAT_D have b = 0.5 so X0 is a static equilibrium for all compositions (verified in sealed a005 E000456).
- DERIVATION/OBSERVED (sealed a005 E000456): one-sided pair radial stiffness at q = 1 is k_left = 125 N/m (compression side q < 1, normal damping c_n = 0.125 and friction load active) versus k_right = 1.5625 N/m (cohesive side 1 < q < 1.2, zero normal damping), ratio 80:1. B(q) = 1 flat cohesion plateau for all q <= 1.
- OBSERVED (sealed a006): u > 0 pwl pos_const from X0 completed on G1/G2/G3 (61.36 / 77.63 / 92.26 s wall; 1026/1237/1709 substeps; q in [0.99999875, 1.00000389]) with net mean_edge = +23.841367/+23.841775/+23.841876 um at 50 ms and post-scale shape deviation ~1e-11 to 1e-9 um. u < 0 pwl neg_const reached q > 1 cohesive side and failed (G1 Newton line-search fault in 2.27 s; G2 non-terminating kink micro-stepping k ~ 2.4e-9 s, aborted at t = 0.00099797 s after ~404 s). This motivates hard OS wall caps per child process.
- Original scheme C is UNCHANGED: src/engineN.py sha256 51a020ec... and src/physicsN.py sha256 f25932a6... are byte-identical to sealed a006 (verified against a006 SHA256SUMS.txt in preflight). Tolerances newton_tol, 16 extra bisections, local grid limits, pair_order=fwd, dissipation_enabled=True are unchanged and never relaxed.
- u(t) evaluation uses src/engineN_ext.py (sha256 20a64c1ec1ebf09b9d634be24405a99c220ab752a806bab1dc599f799a3dd499, only make_u_fn extended with pwl and sine per PROPOSAL E000458; bit-identical regression on const/ramp_hold verified in a006 E000460 and its sha256 re-checked in a008 preflight). Only pwl and const signals are used in a008. Interior breakpoints with slope changes (and final pwl point before hold) are listed in case[u_kinks] so physicsN splits cells at every command breakpoint.

## 3. Signals, initial states, and grids

- Initial geometry X0 = exact 4x3 coordinates in params/a008_params.json (identical to sealed a006); initial v = w = z = 0; gamma = [1,1,1,1]; t0 = 0.
- off: const u = 0.0 (u_kinks = []).
- pos_const: pwl points [[0.0,0.0],[0.01,0.08],[0.02,0.15]] hold 0.15 after 0.02 s (slopes 8 and 7, |u| <= 1); u_kinks = [0.01, 0.02].
- neg_const: pwl points [[0.0,0.0],[0.01,-0.08],[0.02,-0.15]] hold -0.15 after 0.02 s (slopes -8 and -7); u_kinks = [0.01, 0.02].
- Material placements: 4S all MAT_S [0.5,0.8,1.2,1.0]; 2S2D rows [MAT_S, MAT_S, MAT_D, MAT_D] (e01 is S-S pair, e23 is D-D pair), matching a006.
- Grids: G1 k_cell=3.125e-4 s lim_omega=0.2 lim_lambda=0.2 lim_rel_motion=0.0025; G2 k_cell=1.5625e-4 s limits 0.1/0.1/0.00125; G3 k_cell=7.8125e-5 s limits 0.05/0.05/0.000625.
- All T in {0.05, 0.2, 1.2} s are exact integer multiples of k_cell on used grids and integer multiples of the 0.01 s tick; all u_kinks (0.01, 0.02) are exact cell multiples. Nominal states are written at t = n * k_cell so paired on/off runs have identical nominal time vectors (verified to <= 1e-15 s in analysis).

## 4. Frozen child-process wall-cap execution policy (supersedes estimate-only reserves)

Lineage and pre-freeze verification: a007 (sealed FAILED at E000471-E000473) had a validator bug (`spec['k_cell']` KeyError) that aborted in preflight before any solver launch or copy; its frozen files were never modified. In a008 `validate_slot_spec` reads `spec['grid_row']['k_max']`, and budget-skip branch returns the row dict. Before this a008 freeze, the exact candidate `src/wall_runner.py` (sha256 f1120a2e6d1e3f27dbce1bf74398d69b19367b5428a224473b3aba93270f4787) and `src/run_child.py` passed an isolated end-to-end smoke test (PLAN E000474, OBS E000475) covering real child COMPLETED trajectory (6 substeps, max|x-X0|=0.0), forced timeout WALL_TIMEOUT_ABORT via taskkill /F /T (0.26 s, <= reserve, zero orphan PIDs), budget skip and stop-all budget gate, all in a temporary scratch dir deleted afterwards.

Implemented by frozen src/run_child.py and src/wall_runner.py:
1. Each fresh slot runs in its OWN OS child process launched as [sys.executable, -B, src/run_child.py, spec_json, result_json] with cwd = a008 root, T008_ATTEMPT_ROOT = a008 root, PYTHONDONTWRITEBYTECODE = 1, OMP_NUM_THREADS = OPENBLAS_NUM_THREADS = MKL_NUM_THREADS = 1. Child stdout and stderr are redirected to log files on disk (never pipes; pre-test E000467 showed pipe inheritance causes hangs when only a venv launcher is killed).
2. Parent calls proc.wait(timeout=wall_cap_s). On subprocess.TimeoutExpired it runs taskkill /F /T /PID <proc.pid> (timeout 10 s, exceptions caught) followed by bounded proc.wait(timeout=15 s) and fallback proc.kill(). Process-tree kill of launcher plus base-python grandchild was verified experimentally in E000467 (4-process chain terminated in 2.15 s, zero surviving PIDs via tasklist).
3. Slot status rules:
   - Timed out -> status = WALL_TIMEOUT_ABORT, exec_mode = fresh_child_process_timeout_kill, failure_reason records OS wall cap exceeded and taskkill summary. Partial CSV files are preserved unchanged and included in SHA256SUMS.txt. Never re-run within a008 with relaxed tolerances or extended caps.
   - Child returned and summary_core.json exists with matching status -> status is solver status (COMPLETED or FAILED); failure_reason from engine recorded verbatim.
   - Otherwise (non-zero exit without summary_core, missing result, status mismatch) -> status = HARNESS_CHILD_ERROR with diagnostic reason. Partial files preserved.
4. Hard budget reserve: reserve_s = wall_cap_s + OVERHEAD_S with OVERHEAD_S = 30.0 s. Because taskkill timeout (10 s) plus fallback wait timeouts (15 s) bound post-cap parent overhead well below 30 s, measured slot harness_wall_s (from before Popen to after final reap) satisfies harness_wall_s <= reserve_s. Admission rule: slot is launched iff budget_stopped is False AND w_cum + reserve_s <= B_cap. On first rejection budget_stopped becomes True and ALL subsequent fresh slots are written NOT_RUN_BUDGET (never launched).
5. Mathematical budget guarantee: cumulative harness wall w_cum = sum(harness_wall_s of launched slots) <= B_cap always. Moreover in a008 the sum of hard reserves over ALL 23 fresh slots is 8065.0 s <= B_cap = 9000.0 s, so NO slot can be budget-skipped in a008; all 23 fresh slots are mathematically guaranteed to launch and finish as COMPLETED, FAILED (solver), or WALL_TIMEOUT_ABORT. Copied slots consume zero simulation budget.
6. Provenance copies (Group 0): before fresh runs, 6 COMPLETED runs (b0_4S_off_g1/g2/g3 and b0_4S_pos_const_g1/g2/g3) are copied from sealed a006 data/runs. Preflight verifies sha256 of a006/SHA256SUMS.txt equals frozen 537466220398f39180fee48cdba9131523f3ea152ca14e36571a5f1b2fc9e2c4 and verifies every source file sha256 against that manifest, writes destinations with exclusive mode xb, and re-verifies destination sha256. Rows are marked status=COMPLETED, exec_mode=COPIED_FROM_a006_VERIFIED, source_attempt=a006, harness_wall_s=0, wall_cap_s=0, budget_reserve_s=0. Pairing fresh 4S neg_const against copied 4S off is justified because off from X0 is deterministic (and a008 independently runs fresh 4S off for a cross-attempt determinism check).
7. Preflight also verifies: data/code_hashes.json sha256 of every listed file on disk (prevents post-freeze script edits), pre_registration.md ASCII decode, engineN/physicsN byte-identity with sealed a006, signal pwl legality via make_u_fn and max|u| <= 1+1e-12 over 1001 samples per slot, u_kinks consistency rule, T/k_cell integer check, and u_kink/k_cell integer check. Section 8 horizon plan (data/section8_horizon_plan.json) and preflight summary (data/preflight_checks.json) are written BEFORE any solver slot runs.
8. Exit codes: run_a008.py exits 0 if the frozen slot loop and preflight complete normally (individual solver FAILED and WALL_TIMEOUT_ABORT rows are pre-registered outcomes, not harness crashes); exits non-zero on preflight violation or uncaught harness error. analyze_a008.py is a separate frozen script run after run_a008.py under its own PLAN ledger entry.

## 5. Frozen slot list and hard wall caps (priority order)

Overhead reserve constant OVERHEAD_S = 30.0 s. Total fresh hard-reserve sum = 8065.0 s; B_cap = 9000.0 s.

Group 0 copied from sealed a006 (zero simulation wall, reserve 0): b0_4S_off_g1, b0_4S_off_g2, b0_4S_off_g3, b0_4S_pos_const_g1, b0_4S_pos_const_g2, b0_4S_pos_const_g3 (stage A, T=0.05 s, grids 1,2,3).

Fresh slots in exact execution order:

| # | group | stage | run_id | comp | signal | grid | T (s) | wall_cap_s | reserve_s | purpose |
|---:|---|---|---|---|---|---:|---:|---:|---:|---|
| 1 | G1_const_005 | A | b0_2S2D_off_g1 | 2S2D | off | 1 | 0.05 | 20.0 | 50.0 | fresh R2 off |
| 2 | G1_const_005 | A | b0_2S2D_off_g2 | 2S2D | off | 2 | 0.05 | 30.0 | 60.0 | fresh R2 off |
| 3 | G1_const_005 | A | b0_2S2D_off_g3 | 2S2D | off | 3 | 0.05 | 45.0 | 75.0 | fresh R2 off |
| 4 | G1_const_005 | A | b0_2S2D_pos_const_g1 | 2S2D | pos_const | 1 | 0.05 | 180.0 | 210.0 | fresh R2 pos |
| 5 | G1_const_005 | A | b0_2S2D_pos_const_g2 | 2S2D | pos_const | 2 | 0.05 | 220.0 | 250.0 | fresh R2 pos |
| 6 | G1_const_005 | A | b0_2S2D_pos_const_g3 | 2S2D | pos_const | 3 | 0.05 | 270.0 | 300.0 | fresh R2 pos |
| 7 | G1_const_005 | A | b0_2S2D_neg_const_g1 | 2S2D | neg_const | 1 | 0.05 | 90.0 | 120.0 | fresh bounded R2 neg |
| 8 | G1_const_005 | A | b0_2S2D_neg_const_g2 | 2S2D | neg_const | 2 | 0.05 | 90.0 | 120.0 | fresh bounded R2 neg |
| 9 | G1_const_005 | A | b0_2S2D_neg_const_g3 | 2S2D | neg_const | 3 | 0.05 | 90.0 | 120.0 | fresh bounded R2 neg |
| 10 | G1_const_005 | A | b0_4S_neg_const_g2 | 4S | neg_const | 2 | 0.05 | 90.0 | 120.0 | fresh bounded R1 neg (G1 already FAILED in a006 in 2.27 s at substep 16) |
| 11 | G1_const_005 | A | b0_4S_neg_const_g3 | 4S | neg_const | 3 | 0.05 | 90.0 | 120.0 | fresh bounded R1 neg (G1 already FAILED in a006 in 2.27 s at substep 16) |
| 12 | G2_H02_020s | H02 | h2_4S_off_g1 | 4S | off | 1 | 0.2 | 30.0 | 60.0 | T=0.2s off control |
| 13 | G2_H02_020s | H02 | h2_4S_pos_const_g1 | 4S | pos_const | 1 | 0.2 | 600.0 | 630.0 | T=0.2s pos_const near t_cross=0.191157s |
| 14 | G2_H02_020s | H02 | h2_4S_off_g2 | 4S | off | 2 | 0.2 | 60.0 | 90.0 | T=0.2s off control |
| 15 | G2_H02_020s | H02 | h2_4S_pos_const_g2 | 4S | pos_const | 2 | 0.2 | 800.0 | 830.0 | T=0.2s pos_const near t_cross=0.191157s |
| 16 | G2_H02_020s | H02 | h2_2S2D_off_g1 | 2S2D | off | 1 | 0.2 | 30.0 | 60.0 | T=0.2s off control |
| 17 | G2_H02_020s | H02 | h2_2S2D_pos_const_g1 | 2S2D | pos_const | 1 | 0.2 | 600.0 | 630.0 | T=0.2s pos_const near t_cross=0.191157s |
| 18 | G2_H02_020s | H02 | h2_2S2D_off_g2 | 2S2D | off | 2 | 0.2 | 60.0 | 90.0 | T=0.2s off control |
| 19 | G2_H02_020s | H02 | h2_2S2D_pos_const_g2 | 2S2D | pos_const | 2 | 0.2 | 800.0 | 830.0 | T=0.2s pos_const near t_cross=0.191157s |
| 20 | G3_H12_1p2s | H12 | h12_4S_off_g1 | 4S | off | 1 | 1.2 | 90.0 | 120.0 | T=1.2s off control G1 |
| 21 | G3_H12_1p2s | H12 | h12_4S_pos_const_g1 | 4S | pos_const | 1 | 1.2 | 1500.0 | 1530.0 | T=1.2s pos_const = tau_S G1 only |
| 22 | G3_H12_1p2s | H12 | h12_2S2D_off_g1 | 2S2D | off | 1 | 1.2 | 90.0 | 120.0 | T=1.2s off control G1 |
| 23 | G3_H12_1p2s | H12 | h12_2S2D_pos_const_g1 | 2S2D | pos_const | 1 | 1.2 | 1500.0 | 1530.0 | T=1.2s pos_const = tau_S G1 only |

## 6. Section 9 per-particle and shape metrics (computed only for status == COMPLETED)

- Per run and nominal node: 6 edges e01,e02,e03,e12,e13,e23 (m), mean edge, edge spread and relative spread edge_rel_spread, edge_cv (std/mean of 6 edges); signed tetrahedral volume V and V_abs, base triangle (1,2,3) area A_base, plane height H = 3V/A_base, H_over_base_edge = H / mean(e12,e13,e23), overall scale = mean_edge / mean_edge(0); normalized edge ratios n_ij = e_ij / mean_edge.
- Radius and internal state: r_i = h*exp(lambda*z_i), dr_i = r_i - h (and mean_r_delta = mean(r_i) - h), internal z_i and mean_z, z_spread = max(z)-min(z); particle-center displacement relative to initial positions, total momentum |P| and angular momentum |L| norms (off checks: max displacement from initial position across all nodes is reported as off_max_dx_from_start).
- Work and dissipation: W_drive and per-particle W_drive_0..3, D_resp and per-particle D_resp_0..3, D_contact_n, D_contact_t accumulated by cumulative sum of substep work/dissipation columns aligned to nominal times via t_end <= t_nom + 1e-12 (same method as sealed a006), cross-checked against summary_core ledger_totals (report ledger_identity_gap_max and cum_vs_ledger_max_diff). Also E_tot drift end minus start.
- Mechanical shape deviation after removing translation, best proper rotation (Kabsch, det=+1 enforced), and overall scale: shape_dev_norm(t) = RMS per-particle residual of centered positions divided by mean_edge(t) compared with centered initial positions divided by mean_edge(0); reported in m as shape_dev_um = shape_dev_norm * mean_edge(0) * 1e6. A pure uniform scale or pure radius change at fixed centers gives shape_dev_norm = 0 (pure radius change at fixed centers changes q but not center positions, so radius change and center motion are reported separately). All values in CSV are unscaled SI unless column name ends in _um or _end_um.

## 7. Section 10 net-drive credibility rules (frozen, unchanged from a006 discipline)

Paired on/off comparison uses on - off at IDENTICAL physical times on the same grid. Statistics over windows: end (last node in window), peak_abs (max |net| in window; t_at is its time), tw_mean (trapezoidal time average over window / window span).
- Stage A windows: w5ms [0, 0.005], w20ms [0, 0.02], w50ms [0, 0.05], full_run (all run nodes).
- Stage H02 (T=0.2 s, G1 and G2 only) windows: w5ms, w50ms, w200ms [0, 0.2], full_run.
- Stage H12 (T=1.2 s, G1 only) windows: w5ms, w50ms, w200ms, w600ms [0, 0.6], full_run.
For each metric (t011_metrics.NET_METRICS list of 34 names) and window/stat:
- E_grid21 = |net2 - net1|, E_grid32 = |net3 - net2|, conv_ratio = E_grid32 / E_grid21 (blank when E_grid21 = 0).
- E_off = max(off_drift_g2, off_drift_g3) where off_drift = max_window |Y_off(t) - Y_off(first node in window)|.
- E_fp = 64 * eps * scale_ref with eps = 2.220446049250313e-16 and scale_ref: 1.25e-4 for V/V_abs, 2.5e-3 for A_base, 1e-4 for W_drive/D_resp, 0.05 default otherwise.
- U_num = max(E_grid32, E_off, E_fp): an uncertainty ESTIMATE, explicitly NOT a strict error bound.
- sign_fine_ok = (net3 * net2 > 0); credible_net = sign_fine_ok AND |net3| > U_num; screen_10x = |net3| > 10*U_num (optional exploratory screen, explicitly NOT a strict error bound and never used to upgrade credibility).
- Verdicts: RESOLVED_SIGN_AND_ABOVE_UNC if credible_net; else UNRESOLVED_SIGN_FLIP if not sign_fine_ok; else UNRESOLVED_WITHIN_UNC. Whenever any of G1, G2, G3 on/off pair is not COMPLETED, verdict = UNOBSERVED_MISSING_GRID (Chinese report term: unresolved / unobserved), while available net_g1/net_g2/net_g3 values from completed grids are still filled in descriptively and flagged by n_grids_observed in a008_multi_horizon_net.csv.
- H02 (no G3 run) and H12 (only G1 run) NEVER establish 3-grid net credibility; they are reported in a008_multi_horizon_net.csv with E_grid21 (where G1 and G2 both exist) and explicit credibility_3grid_verdict = UNOBSERVED_MISSING_GRID. H12 is explicitly single-grid exploratory.
- Positive/negative asymmetry (odd-symmetry residual) is reported on grids where both pos_const and neg_const COMPLETED: sum_pos_neg = net_pos + net_neg and odd_ratio = |net_pos + net_neg| / max(|net_pos|+|net_neg|, 1e-30). Near the 80:1 one-sided stiffness switch, strong even-symmetry components (odd_ratio near 1) are mathematically plausible (DERIVATION from one-sided stiffness) even though isolated z ODE before bounds is odd in u; distinguishing isolated variable z linearity from coupled contact geometry response is part of the analysis.
- Cross-horizon prefix check: Stage A vs H02 and H12 on common nominal nodes (n_common, max_x_diff, max_z_diff). Because T in engineN only sets loop count, prefixes with identical physics are expected (INFERENCE) to match to max diff 0.0; measured values reported without assuming 0.

## 8. Non-completed diagnostics and analysis outputs

- a008_noncompleted_diagnostics.csv lists every non-COMPLETED slot (FAILED, WALL_TIMEOUT_ABORT, HARNESS_CHILD_ERROR, NOT_RUN_BUDGET) with harness wall, wall cap, whether summary_core.json exists, and descriptive partial substep file statistics (partial_substeps_rows, partial_t_last = max t_end, partial_k_min, partial_nf_depth_max, partial_q_min/max, partial_d_min) read read-only from partial substeps CSV. These partial values are labelled diagnostic only and never used for mechanical conclusions or Section 10 nets.
- Outputs: a008_runs_index.csv (29 rows including Group 0 copies), a008_run_metrics.csv, a008_particle_work_z.csv, a008_noncompleted_diagnostics.csv, a008_net_timeseries.csv, a008_net_credibility.csv, a008_multi_horizon_net.csv, a008_odd_symmetry_residual.csv, a008_prefix_check.csv, a008_summary.json, and SVG figures under data/figures/ for completed data (files omitted when no completed pair exists).
- Reproduce commands (from attempt root with locked venv python -B; paths relative to attempt, no hardcoded Chinese paths in scripts):
  1) run_a008.py: PYTHONDONTWRITEBYTECODE=1 T008_ATTEMPT_ROOT=<abs a008> <locked python> -B src/run_a008.py > logs/run_stdout.txt 2> logs/run_stderr.txt
  2) analyze_a008.py: PYTHONDONTWRITEBYTECODE=1 T008_ATTEMPT_ROOT=<abs a008> <locked python> -B src/analyze_a008.py > logs/analysis_stdout.txt 2> logs/analysis_stderr.txt

## 9. Prior expectations vs unknowns (INFERENCE / UNKNOWN, not results)

- INFERENCE: 4S and 2S2D pos_const likely complete on G1-G3 within 180-270 s caps (4S measured 61-92 s in a006) and give credible positive mean_edge and mean radius increase at 5/20/50 ms (swelling); 4S post-scale shape deviation likely remains tiny relative to size change while 2S2D (mixed S/D stiffnesses and dissipation) may show non-zero edge/type asymmetry (e01-e23 and shape_dev). Whether 2S2D e01-e23 and H/base-edge net pass fine-grid sign consistency is UNKNOWN until measured.
- INFERENCE: neg_const slots either fault quickly (like a006 G1 in 2.27 s) or hit the 90 s hard cap in micro-stepping; thus R1/R2 negative-drive coupled response may remain UNOBSERVED_MISSING_GRID / unresolved on some or all grids. Partial diagnostics will document where (t_last, q range, min k) any abort occurred, distinguishing Newton kink nonconvergence from physical core overlap.
- INFERENCE/UNKNOWN: H02 and H12 will show whether u = 0.15 swelling approaches a plateau on 0.2 s and 1.2 s horizons within wall caps, or remains in transient / unresolved by wall timeout. At T=1.2 s 3-grid net credibility is not established even if G1 completes; no steady state or full recovery is claimed without evidence.
- Historical T010 A2, A3, A5, A7 failures, T008 all_layer2_pass=False, and T009-C NOT_CONVERGED remain unchanged and are not re-litigated here. No 8-particle scaling is performed.
