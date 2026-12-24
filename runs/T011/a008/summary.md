# T011 a008 summary: R1/R2 constant-drive completion from exact rest and Section 8 staged horizons

## Status and provenance (Evidence class: OBSERVED unless stated)
- Harness src/run_a008.py: exit code 0 (logs/run_exit.txt), stderr 0 bytes, wall_total_s = 2079.37 s. Frozen code_hashes.json 15/15 entries verified unchanged before analysis.
- Index rows = 29: 6 verified byte-identical copies from sealed a006 (b0_4S off/pos_const on G1-G3) + 23 fresh wall-capped child-process runs. Statuses: COMPLETED = 24, WALL_TIMEOUT_ABORT = 5 (solver FAILED = 0 inside a008).
- Hard budget guarantee: sum of all fresh hard reserves = 8065 s <= B_cap = 9000 s, so all 23 fresh slots launched (budget_stopped = false, NOT_RUN_BUDGET = 0). Measured cumulative harness wall w_cum = 2078.23 s <= 8065 s. Zero orphan child processes left (taskkill /F /T on timeout, log files on disk never pipes).
- 5 WALL_TIMEOUT_ABORT runs (all neg_const negative constant drive, cap 90 s each): b0_2S2D_neg_const_g1/g2/g3 and b0_4S_neg_const_g2/g3. Together with sealed a006 b0_4S_neg_const_g1 (solver FAILED in 2.27 s at t=0.001982 s), NO neg_const run completed on any grid.
- Frozen analyze_a008.py ran under PLAN E000498: exit 0, wall 3.09 s, stderr 0 bytes. Analyzer stdout: A007_ANALYSIS_OK completed 24/29 (frozen internal prefix A007 in label only; files are a008_*).

## Cross-checks of trajectory integrity and controls
- off_max_dx_from_start_max = 0.0 m: every completed off control starting from exact equilibrium X0 stayed at X0 (no numerical drift).
- prefix_max_x_diff = 0.0 m and prefix_max_z_diff = 0.0: Stage A T=0.05 s runs are exact bit-identical prefixes of longer H02 (T=0.2 s) and H12 (T=1.2 s) runs on the same grid. Changing loop horizon T does not change earlier states.
- cum_vs_ledger_max_diff = 0.0 and ledger_identity_gap_max = 1.9988e-17: cumulative substep work/dissipation sums match summary_core.json ledger_totals.
- Cross-attempt determinism (read-only check PLAN E000496 / OBS E000497): fresh a008 2S2D off and pos_const on G1/G2 are bit-identical (max_dx = 0.0) to independent fresh a009 r4_2S2D runs with identical physical parameters.

## Signal and natural relaxation separation (from exact rest X0, not compressed TET)
- Signal pos_const is legal PWL: u ramps 0 -> 0.08 over 0-0.01 s (slope +8, manuscript |du/dt| <= 8 bound met at equality) and 0.08 -> 0.15 over 0.01-0.02 s (slope +7), then holds u = 0.15; within |u| <= 1 and control tick 0.01 s.
- Because off from exact rest X0 is bit-static (off drift = 0.0), the net drive difference Y_on - Y_off is cleanly separated from natural relaxation. Contrast with sealed T010 compressed start (Part 1, sealed a002): from compressed TET (edge 0.048 m, q = 0.96) at G4, natural un-driven mean-edge relaxation over 5 ms was +8384.002 um (S0) vs net command S1-S0 of only +2.2118 um (0.0264% of natural relaxation). Starting from verified exact equilibrium X0 eliminates that natural rebound completely (off natural change = 0).

## R1 (4S same material) and R2 (2S2D mixed material) positive constant drive -- Section 10 3-grid credibility
All values below are net (on minus synchronous off) at window endpoint stat=end from a008_net_credibility.csv (G3 values shown, G1/G2 also consistent; full table in CSV). Native m units given with um in parentheses.

R1 4S pos_const (pure swelling, no resolvable shape change):
- mean_edge net at 5 / 20 / 50 ms: +0.35298 um / +6.09868 um / +23.84188 um (G1/G2/G3 at 50 ms: 2.3841367e-5 / 2.3841775e-5 / 2.3841876e-5 m). U_num at 50 ms = 1.004e-10 m (~0.00010 um). Verdict = RESOLVED_SIGN_AND_ABOVE_UNC at all three windows, and exploratory screen_10x = True (net is ~237000x U_num at 50 ms). E_grid32/E_grid21 ~ 0.25 (2nd-order-like grid convergence of net).
- mean_r_delta net at 5 / 20 / 50 ms: +0.19149 um / +3.05670 um / +11.87317 um (U_num = 4.00e-12 m). Verdict = RESOLVED_SIGN_AND_ABOVE_UNC (also passes 10x screen).
- Ratio net mean edge change / net mean radius change at 50 ms = 23.84188 / 11.87317 = 2.008. Centers separate by ~2x the radius growth so contact ratio q = d/(r_i+r_j) stays pinned near 1 (q within ~1 +/- 4e-6 in Stage A), i.e. uniform size expansion with internal contact balance, NOT particle-overlap or independent edge deformation.
- |V| (V_abs) net at 50 ms = +2.1083e-8 m^3 (= +21.083 mm^3, ~+0.143% of |V0| = 14731.4 mm^3; signed V is negative for X0 orientation so signed net V = -2.1083e-8 m^3). A_base net = +1.0326e-6 m^2 (resolved). Signed H net = -1.9467e-5 m meaning |H| magnitude increased by +19.467 um (H<0 orientation convention; |H| grows proportionally).
- Scale-free shape metrics: shape_dev_norm net = O(1e-16 to 1e-15) and e01_minus_e23 net = 0 to 5e-16 m (pure round-off), with H_over_base_edge net ~ 1e-16. Verdicts: UNRESOLVED_WITHIN_UNC or UNRESOLVED_SIGN_FLIP. Conclusion: 4S under uniform positive command undergoes RESOLVED pure global scaling (uniform expansion) and NO resolved shape change after removing translation/rotation/global scale.

R2 2S2D pos_const (mixed composition: resolved overall expansion PLUS small early directional shape change):
- mean_edge net at 5 / 20 / 50 ms: +0.38629 um / +6.7644 um / +26.2047 um (50 ms G3 2.62047e-5 m, U_num = 5.943e-11 m). Verdict = RESOLVED_SIGN_AND_ABOVE_UNC (also screen_10x = True). Slightly larger mean-edge swelling than 4S (+26.205 vs +23.842 um at 50 ms).
- mean_r_delta net at 50 ms = +12.9813 um (1.2981e-5 m, U_num = 3.80e-12 m, RESOLVED_SIGN_AND_ABOVE_UNC and screen_10x True). |V| net at 50 ms = +23.174 mm^3 (resolved).
- Directional edge difference e01_minus_e23 net at 5 / 20 / 50 ms (endpoint): -0.049879 um / -1.3416 um / -4.9348 um (50 ms G1/G2/G3 = -4.9337 / -4.9346 / -4.9348 um, U_num = 2.15e-10 m). Verdict = RESOLVED_SIGN_AND_ABOVE_UNC and screen_10x = True (~23x above U_num). Direction is negative (e01 - e23 decreases relative to off).
- Scale-free shape_dev_norm net at 5 / 20 / 50 ms = 2.4939e-7 / 6.7071e-6 / 2.4661e-5 (dimensionless Kabsch deviation after removing translation/rotation/uniform scale; 2.4661e-5 corresponds to ~1.23 um RMS at 50 mm edge scale), U_num = 1.07e-9, verdict = RESOLVED_SIGN_AND_ABOVE_UNC and screen_10x = True. So 2S2D produces a small but genuinely grid-resolved true shape change on top of swelling, unlike 4S.
- Note on symmetry: 2S2D placed as rows 0,1 = S and rows 2,3 = D on X0 is NOT point-inversion symmetric around center in D/S labels, so uniform swelling can couple weakly to shape. In contrast e01-e23 net sign flips in TIME over longer horizons (below).

## Odd-symmetry / opposite-sign drive check (neg_const UNOBSERVED)
- a008_odd_symmetry_residual.csv has 0 data rows because zero neg_const runs COMPLETED on any grid. pos + neg odd-symmetry could NOT be evaluated on completed pairs.
- Why neg_const fails to complete (OBSERVED partial diagnostics in a008_noncompleted_diagnostics.csv): over a 90 s wall cap the solver advanced only partial_t_last = 0.339-0.402 ms out of 50 ms (<0.81% of horizon; ~457-693 partial substeps) with k_min collapsing to 1.53e-7 s (and 7.63e-8 s on 2S2D G1), nf_depth_max 9-12, while q stayed pinned within 5e-8 above 1 (partial_q in [1.000000002, 1.000000052]) and d_min = 0.049999999999 m (~50 mm, far above core_d = 0.035 m). This proves the failure is a non-faulting micro-stepping trap at the q=1 C1 kink when negative u shrinks radii (q crosses 1 upward), NOT physical overlap, blow-up, or slow material response. Negative-drive physical deformation at 50 ms is therefore UNOBSERVED / UNRESOLVED (cannot answer R1/R2 negative reversal from constant drive).

## Section 8 staged durations (natural material timescales tau_S = 1.2 s, tau_D = 0.3 s)
- Prior analysis (sealed a002): 5 ms is only 0.00417 tau_S and 0.0167 tau_D; isolated particle response at u=0.15 has steady z_ss = 0.12 (S) and 0.0375 (D), and isolated z crossing at t_cross = 0.191157 s. Staged horizons tested: 0.05 s (Stage A), 0.2 s (H02, G1 and G2) and 1.2 s = 1.0 tau_S = 4 tau_D (H12, G1 only). Expected vs observed substep/wall plan precomputed in data/section8_horizon_plan.json; all planned H02 and H12 slots COMPLETED.
- H02 T = 0.2 s (G1 and G2 observed and mutually consistent to ~5 significant digits; G3 NOT run so formal 3-grid credibility verdict = UNOBSERVED_MISSING_GRID for every H02 row):
  - 4S net mean_edge at 200 ms endpoint: +105.76 um on both G1 (1.0576e-4 m) and G2 (1.0576e-4 m); net mean_r_delta +52.835 um on G1 and G2. Scale-free shape remains tiny (shape_dev_norm net G1 3.66e-11, G2 2.49e-13).
  - 2S2D net mean_edge at 200 ms endpoint: +105.91 um on G1 and G2 (nearly equal to 4S at 200 ms!); net mean_r_delta +52.86 um. Net e01_minus_e23 at 200 ms = -0.3342 um (G1) and -0.3454 um (G2) -- magnitude dropped from peak negative to near zero at t ~ 0.2 s.
  - H02 window peak_abs of 2S2D e01_minus_e23: G1 = -6.5905 um, G2 = -6.5913 um (consistent peak negative excursion ~ -6.59 um around t ~ 0.105 s within w200ms; still negative and resolved between G1 and G2).
- H12 T = 1.2 s (= tau_S = 4 tau_D, G1 ONLY exploratory -- formal 3-grid verdict UNOBSERVED_MISSING_GRID; all numbers here are single-grid G1 observations requiring G2/G3 verification):
  - 4S net mean_edge grows monotonically overall to +280.57 um at 0.6 s and +455.07 um at 1.2 s (mean edge expands by ~0.91% in net scale = 9.1014e-3; |V| net increases by ~405.90 mm^3). Net mean_r_delta at 1.2 s = +227.52 um. Scale-free shape_dev_norm stays small (~4.55e-7 at 1.2 s). Steady state at 1.2 s is NOT asserted without derivative test; 4S uniform expansion continues accumulating on the tau_S timescale.
  - 2S2D net mean_edge at 1.2 s G1 = +338.16 um (smaller than 4S +455.07 um at 1.2 s G1, reversing the 50 ms ordering where 2S2D was larger!).
  - MAJOR G1 OBSERVATION: 2S2D net e01_minus_e23 changes sign in time: negative -4.934 um at 0.05 s, negative peak ~-6.59 um around ~0.105 s, crosses zero near t = 0.2031 s (first zero interval after t=0), and becomes strongly positive: +15.20 um at 0.3 s, +36.19 um at 0.4 s, +86.64 um at 0.6 s, +233.84 um at 1.2 s G1. Scale-free shape_dev_norm net reaches 1.1614e-3 at 1.2 s G1 (~58 um Kabsch RMS at 50 mm edge scale). Direction of 2S2D net directional deformation reverses between short (<=0.2 s) and long (~0.2-1.2 s) horizons -- exactly what Section 8 warned could be missed by judging only a 5 ms window. Because H12 ran on G1 only, the positive long-time branch and zero-crossing time are SINGLE-GRID G1 EVIDENCE (3-grid net credibility UNOBSERVED_MISSING_GRID) and must be cross-checked on G2/G3 in a future authorized run.

## Honest limitations and unresolved items
1. Negative constant drive (neg_const) physical response: UNOBSERVED on all grids due to q=1 micro-stepping / Newton kink trap (5 WALL_TIMEOUT_ABORT in a008 + 1 solver FAILED in sealed a006).
2. T = 0.2 s formal 3-grid net credibility: UNOBSERVED_MISSING_GRID (G1 and G2 completed and agree, G3 not run).
3. T = 1.2 s long-horizon nets (including 2S2D sign reversal and +233.84 um e01-e23): single-grid G1 only; 3-grid net credibility UNOBSERVED_MISSING_GRID. No steady-state claim made.
4. Pulse, periodic, R3 and R4 five-composition results are in running sibling attempt a009, not in a008.
5. T010 historical failures (A2, A3, A5, A7, friction NOT_CONVERGED), T008 all_layer2_pass=False and T009-C NOT_CONVERGED remain unchanged.

## Reproduction
- cd runs/T011/a008 with PYTHONDONTWRITEBYTECODE=1, T008_ATTEMPT_ROOT set to this attempt dir, locked venv python -B: run src/run_a008.py then src/analyze_a008.py (note nominal_states/substeps file names and summary_core exist per completed run; fresh runs use exclusive writes so rerun in a fresh copy).
- Integrity: cd runs/T011/a008 && sha256sum -c SHA256SUMS.txt.
