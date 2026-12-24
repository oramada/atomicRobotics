# T012 Phase 4 Pre-Registration: Minimal Verification Experiments (Frozen Before Any Candidate Install or Run)

## 0. Freeze status, provenance and immutability

- Configuration file: `experiments/prereg_config.json` (version `T012-phase4-prereg-v2`), SHA-256 `7b88263334a18bddaa46e32a5225dd2ea6b093528caab92351d5324ecc22f155`.
- Machine-readable reference trajectories (continuous DOPRI5 reference, clean-room fixed-step RK4 on grids `k0` and `k0/2`, and clean-room adaptive RK4 step-doubling) are saved under `experiments/reference_trajectories/`.
- Phase 4 selection criteria remain untouched: `phase4_selection_criteria.json` SHA-256 `9af0b67f7b54469690070c1caebf6ece9728f9a7380a742393ffeb2288770191`, `phase4_selection_criteria.md` SHA-256 `a5c510361f223f6be9ab7993f0376ca31f72275ddd75b43bcbe04effc4bc5b4d`.
- Mechanically selected candidates (from `phase4_selection.json`): **LAMMPS, MuJoCo, Quadrants** (Track I `MuJoCo`, Track II `LAMMPS`, Track III `Quadrants`).
- **ZERO candidate simulator packages have been installed, downloaded in full, or run at the time of this freeze.** All calibration below uses only pure-Python standard-library equations implemented fresh from manuscript lines L526-L595 and L1155-L1199 (`scripts/ref_d_law_pure.py`). No `numpy`, no `scipy`, and no self-developed solver (`physicsN.py`, `engineN.py`) or `atomlab` code is imported.
- Initial states, material coefficient arrays `c` and broadcast signals are the ONLY items copied from prior parameter files (`provenance_initial_conditions_only` below), exactly as permitted by prompt VII.3. No self-developed trajectory, contact mode, neighbor list or solver output is shared with any candidate.

### Source hashes for initial-condition-only inputs
- `T010_params4p`: `runs\T010\a014\params\params4p.json` SHA-256 `01e5733864de663b0cdb9810ecd7837195721275abdd48a596535e499f3ca6b9`
- `T011_a008_params`: `runs\T011\a008\params\a008_params.json` SHA-256 `d44dc035a894118eef8ac4b1819153d40cd9d82705b5748b00b5a80d9c2f07b2`

## 1. Exact physical equations and frozen constants

Constants (identical for every candidate; SI-like dimensionless units of manuscript):

| Constant | Value | Constant | Value |
|---|---|---|---|
| `h` | 0.025 | `rho` | 8.0 |
| `lambda` | 0.12 | `K` | 20000.0 |
| `Gamma` | 0.25 | `delta` | 0.2 |
| `mu` | 0.65 | `epsilon` | 0.005 |
| `v_h = 4 pi h^3/3` | 6.5449846949787365e-05 | `m = rho v_h` | 0.00052359877559829892 |
| `I = 0.4 m h^2` (fixed) | 1.3089969389957476e-07 | `c_n = 0.5 h^2 sqrt(rho K)` | 0.12500000000000003 |
| `K h^3` | 0.31250000000000006 | core min distance `1.4h` | 0.034999999999999996 |
| base step cap `k0 = 0.01/32` | 0.0003125 | control tick | 0.01 |

Per-point coefficients `c_i = (b_i, chi_i, eta_i, kappa_i)`. Radii `r_i = h exp(lambda z_i)` (vary with `z_i`), while mass `m` and spin inertia `I` remain fixed (R06, R07).

**Pair conservative potential and force** (`s = r_i+r_j`, `q = d/s`, `d = |x_j-x_i|`, `normal = (x_j-x_i)/d`):
- `comp = max(1/q - 1, 0)`; `A(q) = 0.5 comp^2`; `A'(q) = -comp/q^2` (code symbol `a`).
- `t = clip((q-1)/delta, 0, 1)`; `B(q) = (1-t^2)^2`; `B'(q) = -4 t (1-t^2)/delta`.
- `U_ij = K h^3 A(q) - Gamma h^2 b_i b_j B(q)`; `dU_ij/dq = K h^3 A'(q) - Gamma h^2 b_i b_j B'(q)`.
- Conservative force on `i`: `f^c = (dU_ij/dq / s) * normal` (repulsive for `q<1` where `A'<0`; attractive for `1<q<1.2` where `-B'<0` so `-Gamma h^2 b b B' > 0` along `normal`; zero for `q>=1.2`). At `q=1`, `comp=0` and `t=0` give `B'(1)=0`, so conservative force is continuous and equals zero at `q=1`.

**Dissipative contact force (hard switch at `q=1`, R12/R13)**:
- Contact point `c_pt = x_i + (r_i/s)(x_j-x_i)`; lever arms `ai = c_pt - x_i = (r_i/s)(x_j-x_i)`, `aj = ai - (x_j-x_i)`.
- Surface slip `slip = (v_j + omega_j x aj) - (v_i + omega_i x ai)`, `wn = slip . normal`, `wt = slip - wn normal`.
- `N_ij = -K h^3 A'(q)/s` (normal compression magnitude). For `q < 1`: `damp = c_n min(wn, 0) normal + mu N_ij wt / sqrt(|wt|^2 + eps^2)`. For `q >= 1`: **`damp = 0` (both normal damping AND friction are switched off outside overlap, even when approaching)**.
- Total pair force on `i`: `f = f^c + damp`, on `j`: `-f`. Torques come ONLY from `damp`: `T_i = ai x damp`, `T_j = aj x (-damp)` (conservative force is parallel to lever arm so exerts zero torque).
- Contact dissipation power `D_c = slip . damp >= 0` (mechanical power contribution `-D_c`).
- **Consequence verified pre-freeze (pure equation analysis):** because normal viscous dashpot `c_n min(wn,0)` and friction are gated by `q<1`, the **total force vector `F` is discontinuous at `q=1` whenever `wn<0` or `wt != 0`**, with jump magnitude `~c_n |wn|` (order `0.09` force units at approach speeds `~0.7`, roughly 30x the cohesive force scale at `q~1`). Conservative force `f^c` itself is continuous.

**Internal `z` dynamics and broadcast drive (R08, R09)**:
- Internal potential `W = sum v_h kappa_i z_i^2 / 2`, so `partial W / partial z_i = v_h kappa_i z_i`.
- `partial U_total / partial z_i = v_h kappa_i z_i + sum_j (-lambda r_i q deriv_ij / s) + wall_partial_z` (gravity potential `U_g = -m g_vec . x_i` does not depend on `z`).
- Drive `p_i = v_h chi_i gamma_i u(t)`, scalar broadcast `u` (`|u|<=1`, `|u_dot|<=8`).
- `raw_rate = (p_i - partial U_total / partial z_i) / (v_h eta_i)`; projected rate `dz_i/dt = 0` if `(z_i >= 1 and raw_rate > 0)` or `(z_i <= -1 and raw_rate < 0)`, else `raw_rate`.

**Wall / external boundary interaction (L563 zero-affinity point-surface compression)**:
- Frozen wall plane `z_plane = 0`, inward unit normal `n_in = (0,0,1)`, signed center distance `d_c = dot(x_i - point, n_in)`, `q_w = d_c / r_i`.
- `U_wall = K h^3 A(q_w)` (NO cohesion `B` term). Conservative force on particle `F_wall_cons = -(K h^3 A'(q_w)/r_i) n_in`: for `q_w < 1` we have `A'(q_w) < 0`, so `-K h^3 A'/r_i > 0` and force acts along `+n_in` (inward normal pointing from wall into material half-space), pushing the particle away from the wall (repulsion); for `q_w >= 1`, `A' = 0` and conservative wall force is zero.
- `partial U_wall / partial z_i = -lambda q_w K h^3 A'(q_w)`.
- Normal from particle toward wall `normal_w = -n_in`, lever arm `a_w = -d_c n_in`, wall slip `slip_w = v_wall - (v_i + w_i x a_w)`; `damp_w` computed in exact pair form with normal magnitude `N_w = -K h^3 A'(q_w)/r_i` and `mu_wall = mu = 0.65`, active only for `q_w < 1`. Torque on particle `T_wall = a_w x damp_w`. Dissipation `D_c_wall = slip_w . damp_w`. Reaction force on wall `F_react_on_wall = -F_wall_on_particle`.

**Power / energy balance identity (L593)**:
- `E_mech = sum_i (m |v_i|^2 + I |w_i|^2)/2 + U_total` where `U_total = U_W + sum U_pair + sum U_wall + U_g`.
- `d E_mech / dt = sum p_i z_dot_i + P_ext - sum v_h eta_i z_dot_i^2 - D_c` (`P_ext = 0` for stationary walls). Equivalently `E_mech(t) - E_mech(0) = Q_drive_work - Q_resp_diss - Q_contact_diss + Q_ext`.

## 2. Clean-room reference, self-verification and pre-freeze calibration findings

Self-tests executed before freezing:
- Internal force Newton-3rd sum on 4-particle asymmetric spinning state: `1.834e-17` (< `1e-13`); total torque about origin: `1.611e-19` (< `1e-13`).
- E1a DOPRI5 `z(t)` vs closed-form analytic solution max error: `1.707e-12` (< `1e-10`).
- E1b saturation analytic `t_sat = 1.449120` vs DOPRI5 `z(t)` max difference: `1.727e-09` (< `1e-8`).
- Continuous reference = Dormand-Prince RK5(4) with cubic Hermite dense-output root bisection (48 bisections) splitting steps at `q_ij = 1`, `z_i = +-1`, `u(t)` kinks and all observation times; `rtol=1e-11, atol=1e-13, max_step=k0`. Self-convergence cross-check at `rtol=1e-9, atol=1e-11`: all cases `max_dx < 1e-5` and `max_dz < 1e-5` (`reference_self_convergence_all_pass = True`). Maximum reference power-balance residual relative to `s_e_scale`: `1.179e-08`.
- Total pure-Python calibration wall time: `13.38` s.

### Pre-freeze numerical findings on the clean D-law (NOT candidate results)

1. **Quiescent `neg_const` short window:** at `q=1, z=0, u=0` the D-law is an exact fixed point (`comp=0`, `B'(1)=0` -> `F=0`, `rate=0`). Over the first `T=0.02` of `neg_const` (`u` ramps from `0` to `-0.08` by `t=0.01`), `z` reaches only about `-0.00102` and positions change by `< 2e-14`. `E6_4S_neg_const` and `E6_2S_neg_const` are therefore kept as faithful reduced T011 seed diagnostics, and two genuine stress cases (`E6b_release_q078`, `E6c_contact_switch_T01`) were added pre-freeze.
2. **Coarse fixed-grid explicit steppers on hard-switch contact:** for `E3_dynamic_pair`, `E6c` and `E7` wall cases, fixed-step RK4 at `k0` and `k0/2` exhibits large non-monotone trajectory deviations vs continuous DOPRI5 (e.g. `E3` `err_x = 1.41e-3` at `k0`, `1.21e-4` at `k0/2`, rising to `6.2e-4` at `k0/4` due to smearing the `q=1` dissipative force jump). Consequently `10x clean-RK4 trajectory error` would give an unacceptably loose pass threshold (`~1.5 cm`). **S1 therefore verifies candidate plugins by identical-grid map equivalence** (same external RK4 loop and grid, candidate plugin force hook vs clean D-law force), and **adaptive mode verifies trajectory accuracy directly against continuous DOPRI5**.
3. **Adaptive RK4 step-doubling convergence:** with component-physical absolute floors (`x,z: 1e-11`, `v,w: 1e-10`, work integrals `q_*: 1e-9`) and `rel_tol=1e-5`, the clean adaptive reference completes all cases with `fault=None` (clean adaptive errors vs DOPRI5: `x` in `0` to `5.6e-6`, `z` in `0` to `~3.4e-7` for most cases, `E3` `err_x=1.45e-6`). Early prototype using uniform `1e-12` denominator stalled at `q_contact_diss ~ 5.6e-15` on IEEE-754 noise — fixed by physical absolute floors before freezing.
4. **`k0` is a step cap, not a sufficient fixed step:** these results directly illustrate why manuscript L1196 specifies adaptive local error screens, near-pair relative-motion screens and 16 extra bisections rather than naive fixed `k0` stepping through contact events.

## 3. Candidate plugin test interface contract (identical physics for all hosts)

Every candidate must expose a **single shared plugin force/state hook** used identically by Check A, S1, S2 and adaptive runs (no separate hard-coded shortcut for Check A):

```text
eval_dlaw(x, v, w, z, c, u, gravity, wall_enabled, wall_point, wall_normal_in, wall_vel, wall_mu)
  -> (F[N,3], T[N,3], dzdt[N], U_total, D_c, core_fault_flag, F_wall_react_on_wall[M,3])
```

- Forces exclude gravity field body force (`m*g_vec` is added by the integrator as `m*g` acceleration so `U_g` and gravity power balance consistently). `U_total` includes `W + pair + wall + U_g`. `dzdt` is projected (`z` bounds respected). `core_fault_flag` is True if any pair core separation `d < 1.4h = 0.035`.
- `c` is a per-particle 4-column array `(b, chi, eta, kappa)`; initial radii are never cached as fixed pair cutoffs (`r_i` recomputed from current `z_i` each evaluation — R06, R07, R11).
- Precision: `float64` everywhere (verified at preflight).

## 4. Solver methods under test (strictly separated and recorded in `solver_method` column)

| Label | Meaning | Pass/fail basis |
|---|---|---|
| Check A | Instantaneous plugin hook output on frozen static snapshots vs clean-room `compute_state` | Per-quantity `atol + rel_tol*abs(ref)` (table below); core guard snapshot must set fault/raise resolution error |
| S1 | Candidate plugin hook inside **external clean-room fixed-step RK4 loop** (host state arrays; MuJoCo built-in contacts OFF `contype=conaffinity=0`, LAMMPS custom hook/pair without native contact interference, Quadrants custom kernel state arrays) at `k = k0` and `k0/2` | Same-grid trajectory comparison against saved `clean_rk4_<grid>` records: `abs_dx <= 1e-08`, `abs_dz <= 1e-08`, relative `U` and `q_contact_diss` trajectory diff `<= 1e-8`. Also compared to analytic in Exp 1. Divergence vs continuous DOPRI5 reported alongside clean RK4 divergence (context, not separate S1 gate). |
| ADAPT | Adaptive RK4 step-doubling (`rel_tol=1e-5`, `k_max=k0`, 16-rejection cap -> `NUMERICAL_FAULT_16_BISECT`, `h<1e-13` -> `NUMERICAL_FAULT_MIN_STEP`, step-end `z` clamp) calling the candidate plugin hook | Completed runs compared directly to continuous DOPRI5 reference using frozen `ADAPT_*` tolerances below. Faults/timeouts recorded verbatim per Exp 6 rules. |
| S2 | **Host native stepping loop** with custom material plugin forces and native inertia/contact settings overridden to paper D-law (details per candidate below). | Exp 1 analytic thresholds; Check A; trajectory errors vs continuous DOPRI5 against frozen S2 tolerances with explicit `S2_k0_half_traj_discriminating` flag; reported momentum/energy diagnostics. |

### S2 native host stepping configurations (must override default physics that contradicts D-law)
- **MuJoCo S2:** XML model with 1 body per particle, fixed `<inertial mass=... diaginertia=...>` (fixed `m` and `I = 1.3089969389957476e-7`, NOT recomputed from changing interaction radius), 6-DOF joints (verified by unit impulse preflight), `opt.gravity` set per case, `opt.timestep = k`, `opt.integrator = mjINT_RK4`, `opt.density = 0`, all geom `contype=0 conaffinity=0`, `condim` irrelevant, joint `damping=0 frictionloss=0 armature=0`. D-law forces/torques applied via `mjcb_passive` callback (`qfrc_passive` accumulated and D-law `z` ODE state advanced by matching RK stages — if native `mj_step` cannot integrate auxiliary `z` ODE in lockstep without custom `mj_setState`/`mj_getState` RK staging, S2 is explicitly recorded as `host qpos/qvel native mj_step + external lockstep z RK` and its limitation stated; never claim pure native integration if `z` stepped externally). Unit impulse and torque mapping preflight must pass before S2 runs.
- **LAMMPS S2:** `pair_style` custom plugin (or pre-declared fallback `pair_style python` / ctypes callback) supplying pair `f` only; host translation integration via `fix nve` (NOT `fix nve/sphere` which uses `radius^2` inertia and recomputes inertia when radius changes); spin `omega` advanced with fixed `I` and `z` advanced with projected `rate` in an explicit custom fix/loop using the SAME `solver_method` recorded at `k = k0` and `k0/2`. LAMMPS internal atom neighbor list cutoff must cover `max r_i+r_j` over `1.2`: set explicit neighbor skin and rebuild every step (`neigh_modify every 1 delay 0 check no`, `comm_modify cutoff ...`) so varying `z` never invalidates pair list (R11, R26); host neighbor list used ONLY to enumerate pairs for candidate plugin, never supplied from self-dev code.
- **Quadrants S2:** custom `@kernel` velocity-Verlet / explicit midpoint step advancing `x, v, w, z` fields (`f64`) inside Quadrants runtime on CPU arch (`ti.arch.x64` / quadrants equivalent CPU backend; verify GPU/CUDA absence — only CPU backend used on this host), `I` fixed constant, pair loop via O(N^2) kernel for `N<=4` (for `N` small, all-pairs sum inside kernel proves exact D-law without neighbor approximation; O(N^2) vs neighbor-list cost scaling discussed separately for R22/R24/R26).

## 5. Experiment 1 — Single-point response and saturation (R03, R08, R09)

Isolated single point (`N=1`), gravity off, no wall. `u(t)` piecewise linear with slope magnitude `<= 8`. Analytic solution `z' + (kappa/eta) z = (chi/eta) u` integrated exactly segment-by-segment (`z_eq = chi u_inf / kappa`), with projection clamp at `z = 1` (verified `t_sat` by bisection on unclamped analytic formula).

| Case | `c = (b, chi, eta, kappa)` | `u` points `(t, u)` | `T` | `t_sat` |
|---|---|---|---|---|
| `E1a_interior` | `[0.5, 0.8, 1.2, 1.0]` | `[[0.0, 0.0], [0.025, 0.2]]` | 1.2 | N/A |
| `E1b_saturation` | `[0.5, 1.0, 1.0, 0.5]` | `[[0.0, 0.0], [0.125, 1.0]]` | 1.95 | 1.4491198713574973 |

Frozen Exp 1 acceptance (applied separately to S1 and S2, with `solver_method` recorded):
- `max_t |z_cand(t) - z_analytic(t)| <= 2e-4`.
- `max_t |r_cand(t) - r_analytic(t)| / r_analytic(t) <= 3e-5` where `r = h exp(lambda z)`.
- `z` bound violation `max(0, |z| - 1)` `<= 1e-12`.
- For `E1b_saturation`, plateau check on all `t_obs >= sat_plateau_min_t = 1.45`: `|z - 1| <= 1e-9`.
- Energy residual `E_W - E_W(0) - (q_p_work - q_resp_diss)` relative to `max(|E_W-E_W(0)| peak, q_abs_work_end + q_resp_diss_end, s_e_scale, 1e-8)` `<= 1e-3` (if candidate hook does not expose quadrature integrals directly, integrator accumulates trapezoidal `p*dzdt` and `v_h eta dzdt^2` from hook outputs and this is stated in `solver_method`).

Pre-freeze clean integrator achievability check (proves thresholds are not impossible for a correct integrator):
- `E1a_interior`: clean RK4 at `k0` `err_z = 4.455e-15`; clean midpoint at `k0` `err_z = 1.757e-09` (both << `2e-4`).
- `E1b_saturation`: clean RK4 at `k0` `err_z = 4.807e-14`; clean midpoint at `k0` `err_z = 2.868e-05` (both << `2e-4`).

## 6. Experiment 2 — Instantaneous force law snapshots (Check A: R03, R04, R05, R06, R10, R11, R12, R13, R14, R15, R16, R27)

- Pair static snapshots: **27** snapshots covering homogeneous/heterogeneous materials, non-uniform `z`, `q` across `[0.72 .. 1.35]` including boundary pairs `q = 1.0` vs `0.999` (`q = 1.000001`, `0.999999` etc.), friction/spin velocity states, and 1 core-fault guard snapshot at `d = 0.0325 < 1.4h = 0.035`.
- Wall static snapshots: **6** wall heights `d_c` spanning `q_w > 1` (zero force outside overlap) and `q_w < 1` (compression + friction).
- Each snapshot evaluated via candidate plugin `eval_dlaw` hook with NO time stepping (and cross-checked that S1/S2 step loop calls the identical underlying function).

| Quantity | abs_tol | rel_tol |
|---|---|---|
| `U` | 1e-11 | 1e-11 |
| `F` (each component) | 1e-10 | 1e-11 |
| `T` (each component) | 1e-13 | 1e-11 |
| `dzdt` | 1e-10 | 1e-11 |
| `D_c` | 1e-10 | 1e-10 |
| wall reaction symmetry `|F_react + F_wall| <= 1e-12` | 1e-12 | 0.0 |

Criterion: For each non-guard snapshot: abs(err) <= atol + rel_tol*abs(ref_value). Momentum pair/torque identity internal check. On expect_core_fault snapshot: host must report core fault (flag true or raise resolution exception) -> PASS guard; silent acceptance without fault flag = FAIL guard. In addition, pair sum of forces `|sum F|` and internal torque balance on non-wall snapshots must satisfy `<= 1e-13`.

## 7. Experiments 3, 4, 5, 7 — Dynamic Type-1 verification cases and permutation audit

- **Exp 3 (passive 2-body collision, R04–R15, R18, R19):** `E3_dynamic_pair`, `N=2` at `x = +-0.030` (`q=1.2` exact cutoff edge), `v` approaching at `0.35` with transverse components and spins `[0,0,6]`/`[0,0,-4]`, `u=0`, gravity off, `T=0.3`, `t_obs` every `0.0025` (integer multiples of `k0`).
- **Exp 4 (driven heterogeneous pair crossing cohesion/contact, R03–R15, R09, R19):** `E4_driven_pair`, heterogeneous `c` (`mat_s` and `mat_d`), start at `q=1.06` (`x=+-0.0265`) inside cohesive well, bidirectional `u` ramps at `|u_dot| = 8` (`|u|<=0.6`), `T=0.5`, `t_obs` every `0.005`.
- **Exp 5 (T010 standard 3-/4-particle mission states extended + permutation audit, R01–R03, R11, R15, R25, R27):** `E5_COST_N3_ext005`, `E5_Q1_ext005`, `E5_Q3_ext005` from `T010/a014/params/params4p.json` initial states extended to `T=0.05` (observations every `0.005`), plus `E5_Q1_perm_ext005` with fixed label permutation `[1,0,3,2]` applied to positions, velocities, spins, `z`, `c` and `gamma`.
  - Permutation invariance check: map candidate trajectory of permuted case back by inverse permutation and compare to candidate unpermuted case on the same `solver_method` and grid. Frozen `permutation_Linf_max_S1` = **1e-06** (calibrated from clean RK4 label-permutation difference at `k0/2` x 10, floor `1e-6`). Applied to S1 and ADAPT runs; for S2 native host sum orders, measured permutation deviation is recorded and also compared to this bound.
- **Exp 7 (driven point against stationary wall, R08, R12–R14, R16, R19):** `E7a_wall_grav0` (`gravity=[0,0,0]`) and `E7b_wall_grav1` (`gravity=[0,0,-1]`, dimensionless `g=1` per L480/L1199 context), initial `x_z = 0.02375` (`q_w = 0.95` initial wall compression), tangential velocity `0.08`, spin `[0,-3,0]`, `u` ramp `0 -> 0.4 -> 0.4 -> 0` at slope `+-8` over `T = 0.4` (`t_obs` every `0.005`). Wall force/torque/`rate`/`U` also tested statically in Check A snapshots. For wall cases, momentum is NOT conserved (`check_momentum_1e6=False`, external wall impulse acts on particle); energy balance includes `D_c_wall`.

Frozen dynamic tolerances per case (all generated mechanically from calibration; `s_e_scale` stored in `prereg_config.json`):

| Case | Exp | S2 x tol (k0 / k0/2) vs DOPRI5 | S2 z tol (k0 / k0/2) vs DOPRI5 | S2 disc. at k0/2 | ADAPT x / z tol vs DOPRI5 | ADAPT E rel max | `s_e_scale` |
|---|---|---|---|---|---|---|---|
| `E1a_interior` | 1 | 1.000e-03 / 3.000e-04 | 5.026e-03 / 5.026e-03 | True | 2.000e-04 / 5.000e-05 | 1.000e-03 | 1.763e-06 |
| `E1b_saturation` | 1 | 1.000e-03 / 3.000e-04 | 0.05 / 0.05 | True | 2.000e-04 / 5.000e-05 | 1.000e-03 | 1.119e-04 |
| `E3_dynamic_pair` | 3 | 4.300e-03 / 3.300e-03 | 0.019 / 0.019 | False | 2.000e-04 / 1.200e-04 | 1.000e-03 | 1.716e-04 |
| `E4_driven_pair` | 4 | 1.000e-03 / 3.000e-04 | 2.400e-03 / 2.400e-03 | True | 2.000e-04 / 5.000e-05 | 1.000e-03 | 4.965e-05 |
| `E5_COST_N3_ext005` | 5 | 1.000e-03 / 3.000e-04 | 1.149e-03 / 1.149e-03 | True | 2.000e-04 / 5.000e-05 | 1.000e-03 | 8.005e-04 |
| `E5_Q1_ext005` | 5 | 1.000e-03 / 3.000e-04 | 1.421e-03 / 1.421e-03 | True | 2.000e-04 / 5.000e-05 | 1.000e-03 | 1.639e-03 |
| `E5_Q3_ext005` | 5 | 1.000e-03 / 3.000e-04 | 1.264e-03 / 1.264e-03 | True | 2.000e-04 / 5.000e-05 | 1.000e-03 | 1.597e-03 |
| `E5_Q1_perm_ext005` | 5 | 1.000e-03 / 3.000e-04 | 1.421e-03 / 1.421e-03 | True | 2.000e-04 / 5.000e-05 | 1.000e-03 | 1.639e-03 |
| `E6_4S_neg_const` | 6 | 1.000e-03 / 3.000e-04 | 2.000e-04 / 2.000e-04 | True | 2.000e-04 / 5.000e-05 | 1.000e-03 | 2.344e-04 |
| `E6_2S_neg_const` | 6 | 1.000e-03 / 3.000e-04 | 2.000e-04 / 2.000e-04 | True | 2.000e-04 / 5.000e-05 | 1.000e-03 | 3.907e-05 |
| `E6b_release_q078` | 6 | 1.300e-03 / 3.000e-04 | 3.851e-03 / 3.851e-03 | True | 2.000e-04 / 5.000e-05 | 1.000e-03 | 0.01316 |
| `E6c_contact_switch_T01` | 6 | 4.300e-03 / 3.300e-03 | 0.019 / 0.019 | False | 2.000e-04 / 6.400e-05 | 1.000e-03 | 1.585e-04 |
| `E7a_wall_grav0` | 7 | 0.19 / 0.034 | 1.443e-03 / 1.443e-03 | False | 2.000e-04 / 5.000e-05 | 1.000e-03 | 4.757e-04 |
| `E7b_wall_grav1` | 7 | 0.19 / 0.034 | 1.443e-03 / 1.443e-03 | False | 2.000e-04 / 5.000e-05 | 1.000e-03 | 4.881e-04 |

Interpretation rules (pre-declared):
- `S2_k0_half_traj_discriminating = True` means clean-room RK4 and midpoint-Verlet discretization errors at `k0/2` are small enough that the S2 trajectory gate against continuous DOPRI5 is a **meaningful Type-1 physics discriminator**.
- `S2_k0_half_traj_discriminating = False` (cases `E3`, `E6c`, `E7a`, `E7b`) means fixed-grid coarse explicit stepping itself has large phase/truncation error at `k0/2` (due to the `q=1` dissipative jump or steep initial wall transient). For these cases, physics correctness verdict rests on **Check A + S1 identical-grid equivalence + ADAPT continuous-reference trajectory accuracy**, and S2 trajectory deviation is reported transparently alongside clean-room discretization envelopes without being misread as either proof or disproof of plugin physics.
- Momentum drift is reported for all closed-system cases (`gravity=0`, no wall): `dP = |P(t)-P(0)| / max(|P(0)|, sum m|v(0)|, 1e-8)`, `dL` similarly about origin. Paper L1199 benchmark (`<=1e-6` momentum drift, `<=1e-3` energy residual) is reported explicitly, and S2 measured drift is also compared to calibrated `P_drift_rel_max_S2` / `L_drift_rel_max_S2`. For S1 (RK4 non-symplectic fixed step), drift is reported and compared against clean-room RK4 drift at the same grid (not expected to meet symplectic `1e-6` guarantees — explicitly separated per prompt V fairness).

## 8. Experiment 6 — Adaptive step-size, numerical fault and wall-timeout robustness (R20, L1196)

Cases: `E6_4S_neg_const` (exact 4S `X0` and `neg_const` from `T011/a008/params/a008_params.json`, `T=0.02` reduced from 0.05), `E6_2S_neg_const` (2-body `q=1` rest + `neg_const`), `E6b_release_q078` (initial deep overlap `q=0.78`, `d=0.039 > 1.4h=0.035`, rest start, violent rebound), `E6c_contact_switch_T01` (`E3`-like hard-switch cohesive contact for `T=0.1`).

Frozen per-case OS hard wall caps and `ADAPT` tolerances:

| Case | T | Fixed mode wall cap (s) | Adaptive mode wall cap (s) | ADAPT x tol | ADAPT z tol | Clean adaptive k_min | Clean adaptive accepted / rejected |
|---|---|---|---|---|---|---|---|
| `E6_4S_neg_const` | 0.02 | 45.0 | 30.0 | 2.000e-04 | 5.000e-05 | 3.125e-04 | 64 / 0 |
| `E6_2S_neg_const` | 0.02 | 30.0 | 20.0 | 2.000e-04 | 5.000e-05 | 3.125e-04 | 64 / 0 |
| `E6b_release_q078` | 0.02 | 30.0 | 20.0 | 2.000e-04 | 5.000e-05 | 7.813e-05 | 66 / 2 |
| `E6c_contact_switch_T01` | 0.1 | 30.0 | 20.0 | 2.000e-04 | 6.400e-05 | 5.967e-11 | 587 / 100 |

Fixed mode details:
- External fixed-step RK4 calling candidate plugin hook at `k in {k0, k0/2, k0/4}` (observation times are multiples of `4*k0` so all three grids land exactly on `t_obs`).
- PASS criteria at `k0` and `k0/2`: completes within `wall_cap_fixed_s`; all values finite; trajectory matches clean-room RK4 on identical grid within `1e-8`; `core_fault` false unless `min_d < 1.4h` (then must be flagged). `k0/4` recorded and compared to clean `k0/4` reference. Divergence vs DOPRI5 reported for context.

Adaptive mode details:
- Controller formula and acceptance norm exactly as specified in `numerical_rules.adaptive_method` (`rel_tol=1e-5`, `k_max=k0`, 16-rejection cap, `h_min=1e-13`, growth factor 1.5 when `est < 0.25*rel_tol`).
- PASS for `COMPLETED`: trajectory vs continuous DOPRI5 within `ADAPT` x/z tolerances, energy relative residual vs `s_e_scale` `<= ADAPT_energy_rel_residual_max`, `z` bound violation `<= 1e-12`, no unflagged core fault.
- Diagnostic outcomes `NUMERICAL_FAULT_16_BISECT`, `NUMERICAL_FAULT_MIN_STEP`, `CORE_FAULT_GUARD`, `WALL_TIMEOUT_ABORT` are valid recorded outcomes, never hidden by relaxing tolerances and rerunning. Clean reference achieved `COMPLETED` on all 4 cases (table above); a candidate reaching a numerical fault or timeout on a clean case is graded as a robustness/interface finding and discussed explicitly (e.g. Python callback overhead vs controller stall).

## 9. Type-2 exploratory comparison (strictly separated, never counts as verifying paper physics)

Prompt V separates Type-1 (same equations, different implementation — what Check A, S1, S2-custom-D-law, ADAPT test) from Type-2 (different approximate physical model). We run ONE clearly labeled Type-2 exploratory comparison per engine where meaningful (e.g. MuJoCo native contact/solref-impedance contact enabled with default Hertz/elastic solver, or LAMMPS standard `pair_style lj/cut` / granular Hertz contact instead of D-law) ONLY to quantify how far default physics differs from the manuscript's D-law.
- Tag on all output rows and reports: `TYPE2_EXPLORATORY_DOES_NOT_VERIFY_PAPER_PHYSICS`.
- Type-2 results NEVER upgrade any R-row grade, NEVER substitute for Check A/S1/ADAPT, and are reported in a separate table/section.

## 10. Hard timeout, subprocess containment, heartbeat and reproducibility rules

- Harness spawns each candidate run in a dedicated child process (`subprocess.Popen(..., creationflags=subprocess.CREATE_NEW_PROCESS_GROUP)`), with a private working directory `runs/T012/a001/runs_out/<candidate>/<run_id>/`.
- OS hard wall clock enforced via `Popen.wait(timeout=wall_cap_s)`. On timeout, harness runs `taskkill /PID <child_pid> /F /T` via `subprocess.run` **strictly on the child PID spawned by this harness**, verifies termination via `poll()`, marks `WALL_TIMEOUT_ABORT` and records wall time and partial heartbeat.
- Containment guarantee: the harness NEVER runs `taskkill` by image name (never `taskkill /IM python.exe`), NEVER touches PIDs of T011 workers, the ledger recorder (`ledger.py serve`), or WorkBuddy host processes. A PID allowlist (child PIDs created by the current harness instance) is checked before issuing `taskkill`.
- Heartbeat: child writes one compact JSON line per accepted step (adaptive mode) or per `N_obs` block (fixed mode) to `heartbeat.jsonl` and calls `flush()` + `os.fsync` every heartbeat batch. Fields: `t`, `h` (or `k`), `k_next`, `k_min`, `accepted`, `rejected`, `min_d`, `core_fault`, `elapsed_wall_s`. On hard kill the parent parses all complete JSONL lines to recover exact `t_last`, `k_min`, step counts.
- Budgets and concurrency (frozen): `max_concurrent_candidate_children = 1` (serial candidate runs to avoid CPU/RAM contention with concurrently running **T011** on this 14-core host); cumulative candidate run wall cap `3600` s; cumulative install + plugin compile wall cap `3600` s.
- Phase 6 performance restriction (prompt VI): because T011 is actively using the same CPU/RAM during this review, wall-clock timing of small mini-runs is recorded with a contemporaneous load snapshot (CPU utilization, free RAM) and treated as **indicative cost observation under load, NOT an uncontrolled formal performance claim**. Separation of install time, compile time, model build/IO time and pure compute loop time is enforced via explicit `perf_counter` timers around each phase; median and spread (IQR / min-max) reported over repeated runs where repeated runs are permitted by budget (`n_rep` pre-declared per run type: Exp 2 batch `n=5` timing repetitions for compute loop after warm-up, dynamic runs timed once in physics pass and up to `n=3` timing repeats only if cumulative budget allows — count of repeats fixed in harness config before running). Small `N<=4` runtimes are NEVER extrapolated to large-scale mission claims (scale claims stay labeled ESTIMATE or UNKNOWN).
- Order of experiments and stop rules (prompt IV): experiments executed in order **Exp 1 -> Exp 2 -> Exp 3 -> Exp 4 -> Exp 5 -> Exp 6 -> Exp 7** for each candidate that installs and passes preflight (or per-experiment progression — exact schedule: complete candidate lifecycle in the 1..7 order, only advancing past a structural hard failure where later experiments depend on that structure).
  - If a candidate fails **preflight** (library cannot load on native Windows without forbidden external runtime; precision not `float64`; missing mandatory hook capability) -> record preflight failure evidence and mark subsequent dependent experiments `NOT TESTED` with reason (never mark `PASS` or fake a result).
  - If **Exp 1 or Check A (Exp 2)** shows a **candidate-structural** limitation (cannot represent `z`-dependent pair force/cutoff or fixed inertia with external spin torque without replacing `simulate()` or disabling native stepping, OR engine cannot be driven by custom pair force law), subsequent dynamic experiments for that candidate are stopped **only for that structural cause**, with minimal reproducible failure evidence preserved and `NOT TESTED (structural block: ...)` recorded. Pure numeric threshold failure on an implementable hook is recorded as FAIL for that test and remaining tests continue so independent evidence is collected.
  - Any experiment not executed for any reason is explicitly labeled `NOT TESTED` (never left blank, never inferred).

## 11. Requirement-to-test traceability map

| Requirement group | R IDs | Primary Phase 4 evidence | Still NOT formally verified by mini-runs (explicitly deferred / literature+code audit) |
|---|---|---|---|
| Point material & internal state | R03, R07, R08, R09 | Exp 1 analytic `z`, Check A `rate`/`U`, driven Exp 4/5/7 | Spatial property shuffle optimizers, `psi` Q-law extensions |
| Pair potential & varying radius | R04, R05, R06 | Check A across `q` range, S1 same-grid trajectories, ADAPT trajectories | Anisotropic `r_i(n)` variant beyond isotropic D-law |
| Contact formation / break / no bonds | R10, R11 | Check A `q=1.000001` vs `0.999999` cutoff, dynamic Exp 3/4, neighbor cutoff rebuild audit | Long-horizon large-N topology statistics |
| Damping, friction, spin torque | R12, R13, R14 | Check A `F`, `T`, `D_c` with spin/tangential slip; Exp 3/4/7 dynamics | None for formula itself; native solver behavior only S2 |
| Multi-contact & geometry boundaries | R15, R16, R17 | Simultaneous all-pair sum Check A (4-body `Q1` etc.), wall snapshots & Exp 7; moving wall specified analytically for API audit | Corridor with apertures, non-spherical instruments full scenes |
| Momentum & energy accounting | R18, R19 | Power-balance residual, `P`/`L` drift metrics vs L1199 benchmarks | Exact `1e-6` / `1e-3` L1199 closure belongs to paper's implicit midpoint integrators, not generic explicit RK4 |
| Adaptive step & event handling | R20 | Exp 6 fixed & adaptive wall-cap/16-bisect/heartbeat stress tests | Exact coupled implicit midpoint + discrete energy gradient with `1e-8` Newton residual |
| Two independent integrators | R21 | Separate audit in `phase5_fairness.md` and Phase 7 route analysis | **NOT TESTED by these mini-runs** (cannot be satisfied by one solver at two time steps) |
| Shape freedom & arbitrary 3D layouts | R01, R02 | Architecture/interface audit + acceptance of arbitrary frozen `x0` arrays (N=1,2,3,4 irregular) | Full morphogenesis optimizer loop |
| Batch / external control / parallel / scale | R22, R23, R24, R26 | Python hook interface, per-tick `u` control loop API, CPU threading/backend observation, neighbor cutoff coverage check | Large-scale throughput (T011 load prevents uncontrolled benchmarking; small-N not extrapolated) |
| Reproducibility & invariance | R25, R27 | `E5_Q1_perm_ext005` label permutation test, deterministic seeds/configs, raw data + SHA256 manifest | Full multi-seed statistical campaign |

---
Generated mechanically by `scripts/generate_phase4_docs.py` from `prereg_config.json` (SHA-256 `7b88263334a18bddaa46e32a5225dd2ea6b093528caab92351d5324ecc22f155`). Frozen prior to any simulator installation or execution.
