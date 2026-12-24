# T011 a009 Pre-Registration: Waveforms, R3 minority-apex symmetry, and R4 five-composition comparison from exact rest

Evidence classes: SOURCE (manuscript / review), OBSERVED (completed measured runs / ledger), DERIVATION (analytic math), INFERENCE (prior expectation), UNKNOWN (not yet observed). All files and outputs of this attempt are English ASCII. Author code (engineN.py, physicsN.py) and sealed T006-T011 attempts are never modified.

## 1. Scope and relation to other attempts

Pre-registered execution from the exact interacting static equilibrium X0 (regular tetrahedron edge 2h = 0.05 m, q = 1, z = 0, v = w = 0; verified in sealed a005 E000456 and bit-identical unperturbed dynamics on G1-G3 in a005 Group 0) using original scheme C unchanged. Four scientific blocks plus one conditional long-horizon stretch block, executed sequentially in priority order with child-process hard OS wall caps (identical wall_runner.py sha256 f1120a2e6d1e3f27dbce1bf74398d69b19367b5428a224473b3aba93270f4787 smoke-tested in E000475):
- R4 (Section 4 comparable composition conditions): compositions 4S, 3S1D (minority D at p0), 2S2D ([S,S,D,D] so e01 is S-S and e23 is D-D), 1S3D (minority S at p0), 4D under identical pos_const drive (+0.15 pwl ramp on 0.01 s clock) and paired off on G1, G2, G3 at common T_R = 0.05 s. Same-count permutations of materials at fixed positions are tested ONLY as program symmetry checks (never used as new mechanical designs).
- R3 (3S+1D minority at apex p0): base/lateral edge symmetry, axial deformation along special-vertex-to-base-centroid direction, height/base-area ratio, moving special vertex to another vertex by proper spatial symmetry (Xrot via proper rotation R_sym mapping vertex-0 axis to vertex-1 axis, det=+1, x0_moved_to_x1_err=3.47e-18 m) and by label-position permutation swap 0<->2 (Xperm_pos = X0[[2,1,0,3]] with materials fixed by particle row), all explicitly labelled program spatial-symmetry / equivariance checks, NOT arbitrary non-symmetric geometry or new mechanical design.
- Waveforms: positive pulse followed by switch-off (pulse_pos) with recovery quantified relative to isolated tau_S = 1.2 s and tau_D = 0.3 s references, and periodic broadcast (periodic_sine) with cycle repeatability on an exact 64-phase grid. No artificial rest, fixture, or state reset is applied between pulse/plateau/cycles.
- Section 8 context: 5 ms is 0.004167 tau_S and 0.016667 tau_D; pulse plateau ends 0.15 s (0.125 tau_S, 0.5 tau_D) and switch-off completes 0.20 s (0.1667 tau_S, 0.6667 tau_D, near isolated t_cross = 0.191157425 s from sealed a002). Recovery horizons observed honestly within hard wall caps; missing long horizons or timed-out runs are reported as unobserved/unresolved, never faked as steady or recovered.

## 2. Frozen engine, signals, clock and kinks

- src/engineN.py (sha256 51a020ec...) and src/physicsN.py (sha256 f25932a6...) verified byte-identical to sealed a006 manifest entries in preflight; newton_tol, 16 extra bisections, grid limits, pair_order=fwd, dissipation_enabled=True all unchanged and never relaxed.
- src/engineN_ext.py sha256 20a64c1ec1ebf09b9d634be24405a99c220ab752a806bab1dc599f799a3dd499 (only make_u_fn extended with pwl/sine per PROPOSAL E000458; const/ramp_hold regression bit-identical to engineN proven in E000460). In engineN_ext/physicsN, u_fn is evaluated directly at stage midpoint t_mid (u_stage = u_fn(t_mid)), and exact cell splitting at command breakpoints is controlled by case['u_kinks'].
- off: const u = 0.0, u_kinks = [].
- pos_const: pwl [[0.0,0.0],[0.01,0.08],[0.02,0.15]] hold 0.15 (slopes 8, 7); for T=0.05 u_kinks = [0.01, 0.02].
- pulse_pos: pwl [[0.0,0.0],[0.01,0.08],[0.02,0.15],[0.15,0.15],[0.20,0.0]] hold 0.0 after 0.20 s (segment slopes +8, +7, 0, -3, all |slope| <= 8; |u| <= 0.15 <= 1; u(0)=0). All breakpoint times are multiples of the 0.01 s tick. For T = 0.4 and T = 1.2 u_kinks = [0.01, 0.02, 0.15, 0.20]; every kink time is an exact integer multiple of k_cell on all G1/G2/G3 grids used (checked in preflight).
- periodic_sine: u(t) = A*sin(2*pi*f*t + phi) with A = 0.15, f = 5.0 Hz, phi = 0.0 -> u(t) = 0.15 sin(10*pi*t), period P_sig = 0.2 s, |u| <= 0.15, max slope 2*pi*5*0.15 = 4.712389 <= 8, u(0) = 0. Smooth C-infinity signal so u_kinks = []. T_sine = 0.6 s = exactly 3 periods (exact multiple of k_cell on G1/G2 and of 0.01 s tick).
- Initial states: x = geometry array (X0, Xrot, or Xperm_pos from params), v = w = z = 0, gamma = [1,1,1,1], t0 = 0. Nominal states at t = n*k_cell so on/off nominal time vectors are identical (checked <= 1e-15 s before pairing).
- Material rows: 4S all MS=[0.5,0.8,1.2,1.0]; 4D all MD=[0.5,0.5,0.6,2.0]; 3S1D = [MD, MS, MS, MS] (special D row 0 at p0, S at p1,p2,p3); 1S3D = [MS, MD, MD, MD]; 2S2D = [MS, MS, MD, MD].
- Geometries (frozen in params/a009_params.json): X0 canonical; Xrot = C0 + (X0-C0) @ R_sym.T where R_sym is proper rotation taking direction (X0[0]-C0) to direction (X0[1]-C0) so row 0 (D) starts at old vertex 1 position (Xrot[0]-X0[1] error 3.47e-18 m) and S rows 1-3 occupy the other three vertex positions; Xperm_pos = X0[[2,1,0,3]] (row 0 D sits directly at old vertex 2 in fixed lab frame; rows 2 S sits at old vertex 0). Note on Xrot and Xperm_pos base triangle (rows 1,2,3) is always the three S particles for 3S1D so A_base and H in t011_metrics measure S-base area and D-apex-to-base-plane height in every geometry.

## 3. Child-process hard wall-cap execution and budget guarantee

Identical architecture to a008 wall_runner.py (smoke-tested end-to-end in scratch in PLAN E000474 / OBS E000475: real off child COMPLETED with 6 substeps and max|x-X0|=0; forced timeout WALL_TIMEOUT_ABORT in 0.26 s with taskkill /F /T, zero orphan python PIDs; budget stop-all verified):
1. Each slot runs in a fresh OS child process ([sys.executable, -B, src/run_child.py, spec_json, result_json]) with T008_ATTEMPT_ROOT = a009 root, PYTHONDONTWRITEBYTECODE=1, OMP/OPENBLAS/MKL_NUM_THREADS=1, stdout/stderr redirected to log files on disk (never pipes).
2. proc.wait(timeout=wall_cap_s); on timeout taskkill /F /T /PID <proc.pid> (timeout 10 s) plus bounded proc.wait(timeout=15 s) and fallback kill -> status WALL_TIMEOUT_ABORT, partial CSVs preserved unchanged and hashed at seal, never re-run inside a009 with relaxed tolerances or extended caps. Child result + summary_core status cross-checked; mismatches/missing summary after normal exit -> HARNESS_CHILD_ERROR (partial files preserved).
3. Hard reserve reserve_s = wall_cap_s + OVERHEAD_S (30.0 s). Strict priority stop-all admission: launch iff budget_stopped is False and w_cum + reserve_s <= B_cap; first rejection sets budget_stopped=True and all subsequent slots become NOT_RUN_BUDGET. Cumulative harness wall w_cum is mathematically <= B_cap = 12000.0 s always.
4. Group hard-reserve sums: G1 R4 = 4725 s (30 slots), G2 R3sym = 1515 s (10 slots), G3 Wpulse_0.4s = 3345 s (10 slots), G4 Wsine_0.6s = 2285 s (6 slots). Sum of Groups 1-4 hard reserves = 11870 s <= B_cap = 12000 s, so ALL slots in Groups 1-4 are mathematically guaranteed to launch (zero budget skips possible for Groups 1-4). Group 5 (WP12 single-grid long recovery T=1.2 s on G1 for 4S: off cap 90 s / reserve 120 s, pulse cap 1200 s / reserve 1230 s; total reserve 1350 s) is explicitly conditional on remaining budget after Groups 1-4 under the same w_cum + reserve <= B_cap rule.
5. Preflight (before any solver child launches) verifies data/code_hashes.json sha256 of all frozen files on disk, ASCII of pre_registration.md, engineN/physicsN match to sealed a006, engineN_ext and wall_runner expected sha256, signal u_fn bounds |u| <= 1+1e-12 over 501 samples per slot, pwl slopes <= 8+1e-9 (in make_u_fn), u_kinks rule, T/k_cell and kink/k_cell integer checks. data/a009_slot_plan.json (expected nominal cells, expected prior substeps and walls, hard caps and reserves) and data/preflight_checks.json are written BEFORE any simulation.
6. run_a009.py exits 0 on normal loop completion (solver FAILED and WALL_TIMEOUT_ABORT are pre-registered outcomes, not harness failures); exits non-zero on preflight failure or uncaught harness exception. analyze_a009.py runs afterwards as a separate frozen script under a separate PLAN ledger entry.

## 4. Frozen slot list (58 slots, exact execution order; Group 5 conditional)

| # | group | stage | run_id | comp | signal | geometry | grid | T (s) | cap_s | reserve_s |
|---:|---|---|---|---|---|---|---:|---:|---:|---:|
| 1 | G1_R4_comps_005 | R4 | r4_3S1D_off_g1 | 3S1D | off | X0 | 1 | 0.05 | 20.0 | 50.0 |
| 2 | G1_R4_comps_005 | R4 | r4_3S1D_off_g2 | 3S1D | off | X0 | 2 | 0.05 | 30.0 | 60.0 |
| 3 | G1_R4_comps_005 | R4 | r4_3S1D_off_g3 | 3S1D | off | X0 | 3 | 0.05 | 45.0 | 75.0 |
| 4 | G1_R4_comps_005 | R4 | r4_3S1D_pos_const_g1 | 3S1D | pos_const | X0 | 1 | 0.05 | 180.0 | 210.0 |
| 5 | G1_R4_comps_005 | R4 | r4_3S1D_pos_const_g2 | 3S1D | pos_const | X0 | 2 | 0.05 | 220.0 | 250.0 |
| 6 | G1_R4_comps_005 | R4 | r4_3S1D_pos_const_g3 | 3S1D | pos_const | X0 | 3 | 0.05 | 270.0 | 300.0 |
| 7 | G1_R4_comps_005 | R4 | r4_1S3D_off_g1 | 1S3D | off | X0 | 1 | 0.05 | 20.0 | 50.0 |
| 8 | G1_R4_comps_005 | R4 | r4_1S3D_off_g2 | 1S3D | off | X0 | 2 | 0.05 | 30.0 | 60.0 |
| 9 | G1_R4_comps_005 | R4 | r4_1S3D_off_g3 | 1S3D | off | X0 | 3 | 0.05 | 45.0 | 75.0 |
| 10 | G1_R4_comps_005 | R4 | r4_1S3D_pos_const_g1 | 1S3D | pos_const | X0 | 1 | 0.05 | 180.0 | 210.0 |
| 11 | G1_R4_comps_005 | R4 | r4_1S3D_pos_const_g2 | 1S3D | pos_const | X0 | 2 | 0.05 | 220.0 | 250.0 |
| 12 | G1_R4_comps_005 | R4 | r4_1S3D_pos_const_g3 | 1S3D | pos_const | X0 | 3 | 0.05 | 270.0 | 300.0 |
| 13 | G1_R4_comps_005 | R4 | r4_4D_off_g1 | 4D | off | X0 | 1 | 0.05 | 20.0 | 50.0 |
| 14 | G1_R4_comps_005 | R4 | r4_4D_off_g2 | 4D | off | X0 | 2 | 0.05 | 30.0 | 60.0 |
| 15 | G1_R4_comps_005 | R4 | r4_4D_off_g3 | 4D | off | X0 | 3 | 0.05 | 45.0 | 75.0 |
| 16 | G1_R4_comps_005 | R4 | r4_4D_pos_const_g1 | 4D | pos_const | X0 | 1 | 0.05 | 180.0 | 210.0 |
| 17 | G1_R4_comps_005 | R4 | r4_4D_pos_const_g2 | 4D | pos_const | X0 | 2 | 0.05 | 220.0 | 250.0 |
| 18 | G1_R4_comps_005 | R4 | r4_4D_pos_const_g3 | 4D | pos_const | X0 | 3 | 0.05 | 270.0 | 300.0 |
| 19 | G1_R4_comps_005 | R4 | r4_2S2D_off_g1 | 2S2D | off | X0 | 1 | 0.05 | 20.0 | 50.0 |
| 20 | G1_R4_comps_005 | R4 | r4_2S2D_off_g2 | 2S2D | off | X0 | 2 | 0.05 | 30.0 | 60.0 |
| 21 | G1_R4_comps_005 | R4 | r4_2S2D_off_g3 | 2S2D | off | X0 | 3 | 0.05 | 45.0 | 75.0 |
| 22 | G1_R4_comps_005 | R4 | r4_2S2D_pos_const_g1 | 2S2D | pos_const | X0 | 1 | 0.05 | 180.0 | 210.0 |
| 23 | G1_R4_comps_005 | R4 | r4_2S2D_pos_const_g2 | 2S2D | pos_const | X0 | 2 | 0.05 | 220.0 | 250.0 |
| 24 | G1_R4_comps_005 | R4 | r4_2S2D_pos_const_g3 | 2S2D | pos_const | X0 | 3 | 0.05 | 270.0 | 300.0 |
| 25 | G1_R4_comps_005 | R4 | r4_4S_off_g1 | 4S | off | X0 | 1 | 0.05 | 20.0 | 50.0 |
| 26 | G1_R4_comps_005 | R4 | r4_4S_off_g2 | 4S | off | X0 | 2 | 0.05 | 30.0 | 60.0 |
| 27 | G1_R4_comps_005 | R4 | r4_4S_off_g3 | 4S | off | X0 | 3 | 0.05 | 45.0 | 75.0 |
| 28 | G1_R4_comps_005 | R4 | r4_4S_pos_const_g1 | 4S | pos_const | X0 | 1 | 0.05 | 180.0 | 210.0 |
| 29 | G1_R4_comps_005 | R4 | r4_4S_pos_const_g2 | 4S | pos_const | X0 | 2 | 0.05 | 220.0 | 250.0 |
| 30 | G1_R4_comps_005 | R4 | r4_4S_pos_const_g3 | 4S | pos_const | X0 | 3 | 0.05 | 270.0 | 300.0 |
| 31 | G2_R3_symmetry | R3S | r3rot_3S1D_off_g1 | 3S1D | off | Xrot | 1 | 0.05 | 20.0 | 50.0 |
| 32 | G2_R3_symmetry | R3S | r3rot_3S1D_off_g2 | 3S1D | off | Xrot | 2 | 0.05 | 30.0 | 60.0 |
| 33 | G2_R3_symmetry | R3S | r3rot_3S1D_off_g3 | 3S1D | off | Xrot | 3 | 0.05 | 45.0 | 75.0 |
| 34 | G2_R3_symmetry | R3S | r3rot_3S1D_pos_const_g1 | 3S1D | pos_const | Xrot | 1 | 0.05 | 180.0 | 210.0 |
| 35 | G2_R3_symmetry | R3S | r3rot_3S1D_pos_const_g2 | 3S1D | pos_const | Xrot | 2 | 0.05 | 220.0 | 250.0 |
| 36 | G2_R3_symmetry | R3S | r3rot_3S1D_pos_const_g3 | 3S1D | pos_const | Xrot | 3 | 0.05 | 270.0 | 300.0 |
| 37 | G2_R3_symmetry | R3S | r3perm_3S1D_off_g1 | 3S1D | off | Xperm_pos | 1 | 0.05 | 20.0 | 50.0 |
| 38 | G2_R3_symmetry | R3S | r3perm_3S1D_off_g2 | 3S1D | off | Xperm_pos | 2 | 0.05 | 30.0 | 60.0 |
| 39 | G2_R3_symmetry | R3S | r3perm_3S1D_pos_const_g1 | 3S1D | pos_const | Xperm_pos | 1 | 0.05 | 180.0 | 210.0 |
| 40 | G2_R3_symmetry | R3S | r3perm_3S1D_pos_const_g2 | 3S1D | pos_const | Xperm_pos | 2 | 0.05 | 220.0 | 250.0 |
| 41 | G3_Wpulse_T04 | WP04 | w04_4S_off_g1 | 4S | off | X0 | 1 | 0.4 | 20.0 | 50.0 |
| 42 | G3_Wpulse_T04 | WP04 | w04_4S_pulse_pos_g1 | 4S | pulse_pos | X0 | 1 | 0.4 | 450.0 | 480.0 |
| 43 | G3_Wpulse_T04 | WP04 | w04_4S_off_g2 | 4S | off | X0 | 2 | 0.4 | 30.0 | 60.0 |
| 44 | G3_Wpulse_T04 | WP04 | w04_4S_pulse_pos_g2 | 4S | pulse_pos | X0 | 2 | 0.4 | 600.0 | 630.0 |
| 45 | G3_Wpulse_T04 | WP04 | w04_4S_off_g3 | 4S | off | X0 | 3 | 0.4 | 45.0 | 75.0 |
| 46 | G3_Wpulse_T04 | WP04 | w04_4S_pulse_pos_g3 | 4S | pulse_pos | X0 | 3 | 0.4 | 800.0 | 830.0 |
| 47 | G3_Wpulse_T04 | WP04 | w04_2S2D_off_g1 | 2S2D | off | X0 | 1 | 0.4 | 20.0 | 50.0 |
| 48 | G3_Wpulse_T04 | WP04 | w04_2S2D_pulse_pos_g1 | 2S2D | pulse_pos | X0 | 1 | 0.4 | 450.0 | 480.0 |
| 49 | G3_Wpulse_T04 | WP04 | w04_2S2D_off_g2 | 2S2D | off | X0 | 2 | 0.4 | 30.0 | 60.0 |
| 50 | G3_Wpulse_T04 | WP04 | w04_2S2D_pulse_pos_g2 | 2S2D | pulse_pos | X0 | 2 | 0.4 | 600.0 | 630.0 |
| 51 | G4_Wsine_T06 | WS06 | s06_4S_off_g1 | 4S | off | X0 | 1 | 0.6 | 30.0 | 60.0 |
| 52 | G4_Wsine_T06 | WS06 | s06_4S_periodic_sine_g1 | 4S | periodic_sine | X0 | 1 | 0.6 | 600.0 | 630.0 |
| 53 | G4_Wsine_T06 | WS06 | s06_4S_off_g2 | 4S | off | X0 | 2 | 0.6 | 45.0 | 75.0 |
| 54 | G4_Wsine_T06 | WS06 | s06_4S_periodic_sine_g2 | 4S | periodic_sine | X0 | 2 | 0.6 | 800.0 | 830.0 |
| 55 | G4_Wsine_T06 | WS06 | s06_2S2D_off_g1 | 2S2D | off | X0 | 1 | 0.6 | 30.0 | 60.0 |
| 56 | G4_Wsine_T06 | WS06 | s06_2S2D_periodic_sine_g1 | 2S2D | periodic_sine | X0 | 1 | 0.6 | 600.0 | 630.0 |
| 57 | G5_Wpulse_long_T12 | WP12 | w12_4S_off_g1 | 4S | off | X0 | 1 | 1.2 | 90.0 | 120.0 |
| 58 | G5_Wpulse_long_T12 | WP12 | w12_4S_pulse_pos_g1 | 4S | pulse_pos | X0 | 1 | 1.2 | 1200.0 | 1230.0 |

## 5. Section 9 metrics (only for status == COMPLETED)

Computed by frozen t011_metrics.load_run_metrics (identical formulas to sealed a006 plus R3 additions):
- Six edges e01,e02,e03,e12,e13,e23 (m), mean_edge, edge spread and edge_rel_spread, edge_cv, normalized edges n_ij = e_ij / mean_edge; volume V (signed triple product / 6) and V_abs; base area A_base (triangle 1,2,3) and plane height H = 3V/A_base; H_over_base_edge = H / mean(e12,e13,e23); scale = mean_edge / mean_edge(0).
- Radius/spin internal variables: r_i = h exp(lambda z_i), dr_i = r_i - h, mean_r_delta = mean(r) - h, z_i, mean_z, z_spread. Note distinction: pure radius change (r-h nonzero, center positions unchanged) produces center position change = 0 and shape_dev = 0; pure uniform scaling of centers changes mean_edge and scale while shape_dev_norm = 0.
- R3 axial/base quantities: base_edge_mean = mean(e12,e13,e23) and base_edge_rel_spread = (max-min)/mean of (e12,e13,e23); lat_edge_mean = mean(e01,e02,e03) and lat_edge_rel_spread similarly; L_apb = ||x0 - mean(x1,x2,x3)|| (apex-to-base-centroid distance); axis_proj = (x0 - base_centroid) dot u0 where u0 is that run's initial apex-to-base-centroid unit direction; axis_cos_to_u0 = cos angle between current apex-to-base-centroid direction and initial u0; apex dr0 vs mean base S dr (dr1+dr2+dr3)/3 in a009_r3_axial_symmetry.csv (on and on-off net on G1-G3).
- Mechanical shape deviation after removing translation, best proper rotation (Kabsch det=+1), and overall scale: shape_dev_norm(t) comparing centered positions/mean_edge(t) with initial centered positions/mean_edge(0); shape_dev_um = shape_dev_norm * mean_edge(0) * 1e6.
- Work and dissipation: W_drive and per-particle W_drive_i, D_resp and per-particle D_resp_i, D_contact_n/t (cumulative substep sums at t_end <= t_nom + 1e-12 cross-checked against summary_core ledger_totals; ledger_identity_gap_max reported), and E_tot drift. Momentum |P| and angular momentum |L| max norms.

## 6. Section 10 net-drive credibility rules (unchanged, frozen)

Net = Y_on - Y_off at identical physical times on same grid. Windows:
- R4 (group label R4): w5ms [0,0.005], w20ms [0,0.02], w50ms [0,0.05], full_run.
- WP04 pulse (T=0.4 s): w_drive [0,0.15], w_on_full [0,0.20], w_rec_0p1 [0.20,0.30], w_rec_all [0.20, last node], full_run.
- WP12 long pulse (T=1.2 s): w_drive [0,0.15], w_rec_0p1 [0.20,0.30], w_rec_full_long [0.20, last node], full_run.
For every metric in t011_metrics.NET_METRICS and stat in end / peak_abs / tw_mean:
- E_grid21 = |net2-net1|, E_grid32 = |net3-net2|, conv_ratio = E_grid32/E_grid21 (blank if E_grid21=0).
- E_off = max(off_drift_g2, off_drift_g3), off_drift = max_window |Y_off - Y_off(first node in window)|.
- E_fp = 64*eps*scale_ref (eps = 2.220446049250313e-16; scale_ref 1.25e-4 for V/V_abs, 2.5e-3 for A_base, 1e-4 for W_drive/D_resp, 0.05 otherwise).
- U_num = max(E_grid32, E_off, E_fp) (estimate only, NOT a strict error bound). sign_fine_ok = (net3*net2 > 0); credible_net = sign_fine_ok and |net3| > U_num; screen_10x = |net3| > 10*U_num (exploratory screen only, NOT a strict error bound, never upgrades credibility).
- Verdicts: RESOLVED_SIGN_AND_ABOVE_UNC / UNRESOLVED_SIGN_FLIP / UNRESOLVED_WITHIN_UNC / UNOBSERVED_MISSING_GRID (reported as unresolved / Chinese unresolved label in final report). Missing any grid yields UNOBSERVED_MISSING_GRID while available grid nets are still filled descriptively in net_g1/net_g2/net_g3.
- Consequences pre-registered by group scope: R4 (all 5 comps G1-G3 planned) and WP04 4S pulse (G1-G3 planned) CAN achieve 3-grid net credibility. WP04 2S2D pulse only has G1,G2 planned (G3 never planned at T=0.4) so its 3-grid verdict is necessarily UNOBSERVED_MISSING_GRID even when G1/G2 agree. WP12 T=1.2 s only G1 planned -> single-grid exploratory table a009_single_grid_long.csv with explicit UNOBSERVED_MISSING_GRID on all 3-grid columns. WS06 sine only G1,G2 planned (no G3) -> no 3-grid net credibility claimed at T=0.6 s; cycle metrics reported per grid and compared G1 vs G2 descriptively.

## 7. R3 spatial symmetry and label-permutation equivariance (program symmetry checks)

Only compared on grids where both canonical and variant runs COMPLETED and nominal time vectors match to <= 1e-12 s. These checks test scheme C's rotational and label symmetry numerics; they are NOT independent mechanical designs and NOT used to inflate sample counts of independent physical mechanisms.
1. Spatial rotation check (canonical 3S1D on X0 vs rotated 3S1D on Xrot on G1,G2,G3, materials attached to particle rows unchanged):
   - max_pos_err_m = max_t_i ||(x_rot(t,i)-C0) - (x_can(t,i)-C0) @ R_sym.T||_2 where C0 = mean(X0) = (0,0,0).
   - max_net_pos_err_m computed identically on net center displacements (x_on - x_off) (C0 cancels).
   - Reference scale peak_net_disp_can_m = max_t_i ||x_can_on(t,i) - x_can_off(t,i)||_2; pre-registered exploratory pass threshold = max(1e-10 m, 0.02 * peak_net_disp_can_m) for pos_err (and net pos_err reported alongside); also report net_H_abs_diff_max_m and net_A_base_abs_diff_max_m (rotation invariants H and A_base nets must coincide under exact equivariance). Measured values always reported whether pass is True or False.
   - Physical interpretation: in Xrot particle 0 (D) starts at old vertex 1 position; rigid equivariance x_rot(t) = C0 + R_sym (x_can(t)-C0) implies that viewed in the inverse-rotated frame R_sym^T, moving the special D vertex to vertex 1 changes its motion direction and the apex-to-base axis direction by the exact spatial rotation while rotation-invariant scalars (H, A_base, edge-length changes, radius changes) are unchanged.
2. Label-position permutation check (canonical on X0 vs Xperm_pos with material rows unchanged, on G1,G2, perm = [2,1,0,3]):
   - Expect x_perm(t, i) = x_can(t, perm[i]) because row 0 (D) sits at X0[2] and row 2 (S) sits at X0[0] in fixed lab coordinates (swap of labels 0 and 2, self-inverse permutation).
   - max_pos_err_m = max_t_i ||x_perm(t,i) - x_can(t, perm[i])||_2; max_net_pos_err_m analog on (x_on-x_off); same threshold max(1e-10 m, 0.02*peak_net_disp_can_m); net H and A_base absolute differences reported. Fixed pair_order=fwd may introduce tiny round-off summation-order differences; measured magnitude reported honestly against threshold.

## 8. Cross-attempt determinism check vs sealed a006

Fresh child-process runs r4_4S_off_g1/g2/g3 and r4_4S_pos_const_g1/g2/g3 in a009 have identical physical parameters and initial conditions to sealed a006 b0_4S_off_g* and b0_4S_pos_const_g* (only case_id label string differs, which is metadata). Compare nominal_states.csv x and z over all common nodes and record n_common, max_x_diff, max_z_diff and bit_identical (array_equal on x and z). Expected (INFERENCE) bit-identical to diff 0.0; measured values reported regardless.

## 9. Pulse switch-off and recovery analysis (only from real COMPLETED pulse pairs)

For each COMPLETED pair (stage WP04 or WP12, comp, grid, pulse_pos vs matching off):
- v0 = net(t=0.20) at last nominal node with t <= 0.20+1e-12 (switch-off complete node, exact on all grids), vend = net(t[-1]) at run end, v0.30 = net at last node <= 0.30+1e-12 if available.
- Metrics: mean_edge, mean_r_delta, scale, V. Columns: net_at_0p15 (last node <=0.15), net_peak_abs_plateau_0p05_0p15, net_at_switch_off_0p20 (v0), net_at_end (vend), net_at_0p30.
- recovery_frac_abs_end = 1 - |vend|/|v0| (blank if v0=0); recovery_frac_signed_end = (v0 - vend)/v0; recovery_frac_abs_at_0p30 = 1 - |v03|/|v0| (0.10 s of recovery after 0.20 s). Positive value 0 means zero recovery, 1 means full recovery of that signed net offset (overshoot toward opposite sign can exceed 1 -- reported as measured, not clipped).
- half_net_decay_time_after_0p20_s = first t >= 0.20 s in observed trajectory where |net(t)| <= 0.5*|v0| minus 0.20 s; blank if never reached within observed horizon (never extrapolated beyond t_end).
- dt_recovery_observed_s = t[-1] - 0.20. Isolated ODE reference columns isolated_z_recovery_frac_tauS = 1 - exp(-dt_rec/1.2) and isolated_z_recovery_frac_tauD = 1 - exp(-dt_rec/0.3): DERIVATION references for isolated internal variable z (1 - exp(-dt/tau)); explicitly labelled reference only because coupled contact geometry and stiffness q(t) are NOT the isolated linear ODE. Values for reference: 0.10 s recovery -> S 8.03%, D 28.35%; 0.20 s recovery -> S 15.35%, D 48.66%; 1.00 s recovery (WP12 long) -> S 56.55%, D 96.43%.
- section10_end_verdict attaches Section 10 end verdict on w_rec_all / w_rec_full_long for that metric; three_grid_mean_edge_verdict attaches w_rec verdict for mean_edge. Recovery numbers on grids lacking 3-grid verification are reported descriptively with UNOBSERVED_MISSING_GRID noted, never claimed as grid-verified recovery.

## 10. Periodic sine cycle repeatability (only from real COMPLETED sine pairs)

For each COMPLETED (comp, grid) in WS06 with matching off:
- Exact 64-point phase grid phi_j = j*(0.2/64) = j*0.003125 s (j = 0..63) in each of 3 cycles c = 0 ([0,0.2]), 1 ([0.2,0.4]), 2 ([0.4,0.6]). Sample nominal index ii = round(t_target / k_cell); max_phase_time_err_s reported across all samples (expected 0.0 because 0.003125 = 10*k_G1 = 20*k_G2).
- For metrics mean_edge, mean_r_delta, scale, mean_z on NET series (on - off): per-cycle mean cyc_mean_c and cycle-mean-subtracted AC waveform ac_c; ac_rms_c = RMS(ac_c); cyc_mean_drift_0_1 = mean_1 - mean_0 and cyc_mean_drift_1_2 = mean_2 - mean_1 (secular mean drift, reported separately from cycle-shape repeatability); abs_rms_diff_c1_c2 = RMS(ac_1 - ac_0), abs_rms_diff_c2_c3 = RMS(ac_2 - ac_1) in metric units; rel_shape_diff_c1_c2 = abs_rms_diff_c1_c2 / ac_rms_1 and rel_shape_diff_c2_c3 = abs_rms_diff_c2_c3 / ac_rms_2 (blank if denominator 0).
- No universal pass threshold is invented: measured c2-vs-c1 differences are reported and compared with c1-vs-c0 differences, cycle-mean drift, and cross-grid (G1 vs G2) values. Also write all 64 phase samples per cycle to a009_periodic_phase_curves.csv and plot full 0.6 s net curves in SVG.

## 11. Non-completed diagnostics, outputs, reproduction

- a009_noncompleted_diagnostics.csv lists every non-COMPLETED slot with partial substep statistics (partial_substeps_rows, partial_t_last = max t_end, partial_k_min, partial_nf_depth_max, partial_q_min/max, partial_d_min, summary_core_exists) labelled diagnostic-only, never used in nets or mechanical conclusions. Distinguishes numerical Newton kink nonconvergence / wall-cap micro-stepping from physical overlap (min d vs core_d = 0.035 m).
- Outputs: a009_runs_index.csv (58 rows), a009_run_metrics.csv, a009_particle_work_z.csv, a009_noncompleted_diagnostics.csv, a009_net_credibility.csv, a009_net_timeseries.csv, a009_r4_net_summary.csv, a009_r3_axial_symmetry.csv, a009_r3_equivariance.csv, a009_determinism_check.csv, a009_pulse_recovery.csv, a009_single_grid_long.csv, a009_periodic_cycles.csv, a009_periodic_phase_curves.csv, a009_summary.json, and SVG figures in data/figures/ (only for completed data).
- Reproduce (from attempt root, locked venv python -B, PYTHONDONTWRITEBYTECODE=1, T008_ATTEMPT_ROOT set to attempt dir):
  1) -B src/run_a009.py > logs/run_stdout.txt 2> logs/run_stderr.txt
  2) -B src/analyze_a009.py > logs/analysis_stdout.txt 2> logs/analysis_stderr.txt

## 12. Prior expectations vs unknowns (INFERENCE / UNKNOWN, not results)

- INFERENCE: 4S, 3S1D, 1S3D, 4D, 2S2D pos_const may mostly complete on G1-G3 within 180-270 s caps (positive u pushes q <= 1 side on many pairs as radii grow, which is stiffer/damped), but mixed-material placements can cross q=1 asymmetrically and may fault or micro-step; measured status per composition is UNKNOWN. For 4S pure uniform swelling is expected; for 2S2D e01 (S-S) and e23 (D-D) nets and for 3S1D / 1S3D apex-minority axial vs base response are UNKNOWN until measured.
- INFERENCE: under exact rotational symmetry scheme C should be equivariant to round-off (max_pos_err ~1e-13 to 1e-9 m scale, far below 2% threshold), but pair_order=fwd summation non-associativity and adaptive branching could amplify tiny differences near q=1 kinks; measured equivariance errors are an open OBSERVED quantity, not assumed zero.
- INFERENCE/UNKNOWN: periodic sine may show non-zero secular mean drift (cycle mean drift across cycles 1-3) plus approximately periodic AC response, or incomplete convergence / faults; pulse recovery over 0.1-0.2 s is expected to be small for S-dominated response relative to isolated tau_S reference. Long T=1.2 s recovery may hit the 1200 s cap or budget gate -- all such outcomes reported honestly.
- Historical T010 A2, A3, A5, A7 failures, T008 all_layer2_pass=False, T009-C NOT_CONVERGED remain unchanged. No 8-particle scaling is performed.
