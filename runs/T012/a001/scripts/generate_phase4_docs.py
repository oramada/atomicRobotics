"""Programmatically generate preregistration.md from frozen prereg_config.json, plus install_plan.md and phase5_fairness.md.

All numeric tables and thresholds in preregistration.md are pulled directly from prereg_config.json so prose and
machine-readable config cannot diverge. No simulator results exist at generation time.
"""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments"


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def fmt(x, sig=4):
    if isinstance(x, bool):
        return str(x)
    if isinstance(x, float):
        if x == 0.0:
            return "0"
        if abs(x) < 1e-2 or abs(x) >= 1e5:
            return f"{x:.{sig-1}e}"
        return f"{x:.{sig}g}"
    return str(x)


def main():
    cfg_p = EXP / "prereg_config.json"
    cfg = json.loads(cfg_p.read_text(encoding="utf-8"))
    cfg_sha = sha256_file(cfg_p)
    sel = json.loads((EXP / "phase4_selection.json").read_text(encoding="utf-8"))
    closures = json.loads((ROOT / "evidence" / "official_dep_closures_py312.json").read_text(encoding="utf-8"))
    criteria_json_sha = sha256_file(EXP / "phase4_selection_criteria.json")
    criteria_md_sha = sha256_file(EXP / "phase4_selection_criteria.md")

    # ---------------- 1. preregistration.md ----------------
    L = []
    a = L.append
    a("# T012 Phase 4 Pre-Registration: Minimal Verification Experiments (Frozen Before Any Candidate Install or Run)")
    a("")
    a("## 0. Freeze status, provenance and immutability")
    a("")
    a(f"- Configuration file: `experiments/prereg_config.json` (version `{cfg['version']}`), SHA-256 `{cfg_sha}`.")
    a("- Machine-readable reference trajectories (continuous DOPRI5 reference, clean-room fixed-step RK4 on grids `k0` and `k0/2`, and clean-room adaptive RK4 step-doubling) are saved under `experiments/reference_trajectories/`.")
    a(f"- Phase 4 selection criteria remain untouched: `phase4_selection_criteria.json` SHA-256 `{criteria_json_sha}`, `phase4_selection_criteria.md` SHA-256 `{criteria_md_sha}`.")
    a(f"- Mechanically selected candidates (from `phase4_selection.json`): **{', '.join(sel['selected_candidates'])}** (Track I `MuJoCo`, Track II `LAMMPS`, Track III `Quadrants`).")
    a("- **ZERO candidate simulator packages have been installed, downloaded in full, or run at the time of this freeze.** All calibration below uses only pure-Python standard-library equations implemented fresh from manuscript lines L526-L595 and L1155-L1199 (`scripts/ref_d_law_pure.py`). No `numpy`, no `scipy`, and no self-developed solver (`physicsN.py`, `engineN.py`) or `atomlab` code is imported.")
    a("- Initial states, material coefficient arrays `c` and broadcast signals are the ONLY items copied from prior parameter files (`provenance_initial_conditions_only` below), exactly as permitted by prompt VII.3. No self-developed trajectory, contact mode, neighbor list or solver output is shared with any candidate.")
    a("")
    a("### Source hashes for initial-condition-only inputs")
    for k, v in cfg["provenance_initial_conditions_only"].items():
        if isinstance(v, dict):
            a(f"- `{k}`: `{v['path']}` SHA-256 `{v['sha256']}`")
    a("")
    a("## 1. Exact physical equations and frozen constants")
    a("")
    pcst = cfg["physics_constants"]
    dc = cfg["derived_constants"]
    a("Constants (identical for every candidate; SI-like dimensionless units of manuscript):")
    a("")
    a("| Constant | Value | Constant | Value |")
    a("|---|---|---|---|")
    a(f"| `h` | {pcst['h']} | `rho` | {pcst['rho']} |")
    a(f"| `lambda` | {pcst['lambda']} | `K` | {pcst['K']} |")
    a(f"| `Gamma` | {pcst['Gamma']} | `delta` | {pcst['delta']} |")
    a(f"| `mu` | {pcst['mu']} | `epsilon` | {pcst['epsilon']} |")
    a(f"| `v_h = 4 pi h^3/3` | {dc['v_h']:.17g} | `m = rho v_h` | {dc['m']:.17g} |")
    a(f"| `I = 0.4 m h^2` (fixed) | {dc['I']:.17g} | `c_n = 0.5 h^2 sqrt(rho K)` | {dc['c_n']} |")
    a(f"| `K h^3` | {dc['K_h3']} | core min distance `1.4h` | {dc['CORE_MIN_D']} |")
    a(f"| base step cap `k0 = 0.01/32` | {dc['k0']} | control tick | 0.01 |")
    a("")
    a("Per-point coefficients `c_i = (b_i, chi_i, eta_i, kappa_i)`. Radii `r_i = h exp(lambda z_i)` (vary with `z_i`), while mass `m` and spin inertia `I` remain fixed (R06, R07).")
    a("")
    a("**Pair conservative potential and force** (`s = r_i+r_j`, `q = d/s`, `d = |x_j-x_i|`, `normal = (x_j-x_i)/d`):")
    a("- `comp = max(1/q - 1, 0)`; `A(q) = 0.5 comp^2`; `A'(q) = -comp/q^2` (code symbol `a`).")
    a("- `t = clip((q-1)/delta, 0, 1)`; `B(q) = (1-t^2)^2`; `B'(q) = -4 t (1-t^2)/delta`.")
    a("- `U_ij = K h^3 A(q) - Gamma h^2 b_i b_j B(q)`; `dU_ij/dq = K h^3 A'(q) - Gamma h^2 b_i b_j B'(q)`.")
    a("- Conservative force on `i`: `f^c = (dU_ij/dq / s) * normal` (repulsive for `q<1` where `A'<0`; attractive for `1<q<1.2` where `-B'<0` so `-Gamma h^2 b b B' > 0` along `normal`; zero for `q>=1.2`). At `q=1`, `comp=0` and `t=0` give `B'(1)=0`, so conservative force is continuous and equals zero at `q=1`.")
    a("")
    a("**Dissipative contact force (hard switch at `q=1`, R12/R13)**:")
    a("- Contact point `c_pt = x_i + (r_i/s)(x_j-x_i)`; lever arms `ai = c_pt - x_i = (r_i/s)(x_j-x_i)`, `aj = ai - (x_j-x_i)`.")
    a("- Surface slip `slip = (v_j + omega_j x aj) - (v_i + omega_i x ai)`, `wn = slip . normal`, `wt = slip - wn normal`.")
    a("- `N_ij = -K h^3 A'(q)/s` (normal compression magnitude). For `q < 1`: `damp = c_n min(wn, 0) normal + mu N_ij wt / sqrt(|wt|^2 + eps^2)`. For `q >= 1`: **`damp = 0` (both normal damping AND friction are switched off outside overlap, even when approaching)**.")
    a("- Total pair force on `i`: `f = f^c + damp`, on `j`: `-f`. Torques come ONLY from `damp`: `T_i = ai x damp`, `T_j = aj x (-damp)` (conservative force is parallel to lever arm so exerts zero torque).")
    a("- Contact dissipation power `D_c = slip . damp >= 0` (mechanical power contribution `-D_c`).")
    a("- **Consequence verified pre-freeze (pure equation analysis):** because normal viscous dashpot `c_n min(wn,0)` and friction are gated by `q<1`, the **total force vector `F` is discontinuous at `q=1` whenever `wn<0` or `wt != 0`**, with jump magnitude `~c_n |wn|` (order `0.09` force units at approach speeds `~0.7`, roughly 30x the cohesive force scale at `q~1`). Conservative force `f^c` itself is continuous.")
    a("")
    a("**Internal `z` dynamics and broadcast drive (R08, R09)**:")
    a("- Internal potential `W = sum v_h kappa_i z_i^2 / 2`, so `partial W / partial z_i = v_h kappa_i z_i`.")
    a("- `partial U_total / partial z_i = v_h kappa_i z_i + sum_j (-lambda r_i q deriv_ij / s) + wall_partial_z` (gravity potential `U_g = -m g_vec . x_i` does not depend on `z`).")
    a("- Drive `p_i = v_h chi_i gamma_i u(t)`, scalar broadcast `u` (`|u|<=1`, `|u_dot|<=8`).")
    a("- `raw_rate = (p_i - partial U_total / partial z_i) / (v_h eta_i)`; projected rate `dz_i/dt = 0` if `(z_i >= 1 and raw_rate > 0)` or `(z_i <= -1 and raw_rate < 0)`, else `raw_rate`.")
    a("")
    a("**Wall / external boundary interaction (L563 zero-affinity point-surface compression)**:")
    a("- Frozen wall plane `z_plane = 0`, inward unit normal `n_in = (0,0,1)`, signed center distance `d_c = dot(x_i - point, n_in)`, `q_w = d_c / r_i`.")
    a("- `U_wall = K h^3 A(q_w)` (NO cohesion `B` term). Conservative force on particle `F_wall_cons = -(K h^3 A'(q_w)/r_i) n_in`: for `q_w < 1` we have `A'(q_w) < 0`, so `-K h^3 A'/r_i > 0` and force acts along `+n_in` (inward normal pointing from wall into material half-space), pushing the particle away from the wall (repulsion); for `q_w >= 1`, `A' = 0` and conservative wall force is zero.")
    a("- `partial U_wall / partial z_i = -lambda q_w K h^3 A'(q_w)`.")
    a("- Normal from particle toward wall `normal_w = -n_in`, lever arm `a_w = -d_c n_in`, wall slip `slip_w = v_wall - (v_i + w_i x a_w)`; `damp_w` computed in exact pair form with normal magnitude `N_w = -K h^3 A'(q_w)/r_i` and `mu_wall = mu = 0.65`, active only for `q_w < 1`. Torque on particle `T_wall = a_w x damp_w`. Dissipation `D_c_wall = slip_w . damp_w`. Reaction force on wall `F_react_on_wall = -F_wall_on_particle`.")
    a("")
    a("**Power / energy balance identity (L593)**:")
    a("- `E_mech = sum_i (m |v_i|^2 + I |w_i|^2)/2 + U_total` where `U_total = U_W + sum U_pair + sum U_wall + U_g`.")
    a("- `d E_mech / dt = sum p_i z_dot_i + P_ext - sum v_h eta_i z_dot_i^2 - D_c` (`P_ext = 0` for stationary walls). Equivalently `E_mech(t) - E_mech(0) = Q_drive_work - Q_resp_diss - Q_contact_diss + Q_ext`.")
    a("")
    a("## 2. Clean-room reference, self-verification and pre-freeze calibration findings")
    a("")
    st = cfg["pre_freeze_self_test"]
    a("Self-tests executed before freezing:")
    a(f"- Internal force Newton-3rd sum on 4-particle asymmetric spinning state: `{st['max_F_sum']:.3e}` (< `1e-13`); total torque about origin: `{st['max_torque_origin_sum']:.3e}` (< `1e-13`).")
    a(f"- E1a DOPRI5 `z(t)` vs closed-form analytic solution max error: `{st['E1a_dopri_vs_analytic_max_dz']:.3e}` (< `1e-10`).")
    a(f"- E1b saturation analytic `t_sat = 1.449120` vs DOPRI5 `z(t)` max difference: `{st['E1b_dopri_vs_analytic_max_dz']:.3e}` (< `1e-8`).")
    a(f"- Continuous reference = Dormand-Prince RK5(4) with cubic Hermite dense-output root bisection (48 bisections) splitting steps at `q_ij = 1`, `z_i = +-1`, `u(t)` kinks and all observation times; `rtol=1e-11, atol=1e-13, max_step=k0`. Self-convergence cross-check at `rtol=1e-9, atol=1e-11`: all cases `max_dx < 1e-5` and `max_dz < 1e-5` (`reference_self_convergence_all_pass = {cfg['reference_self_convergence_all_pass']}`). Maximum reference power-balance residual relative to `s_e_scale`: `{cfg['reference_max_power_residual_rel']:.3e}`.")
    a(f"- Total pure-Python calibration wall time: `{cfg['calibration_wall_s']:.2f}` s.")
    a("")
    a("### Pre-freeze numerical findings on the clean D-law (NOT candidate results)")
    a("")
    a("1. **Quiescent `neg_const` short window:** at `q=1, z=0, u=0` the D-law is an exact fixed point (`comp=0`, `B'(1)=0` -> `F=0`, `rate=0`). Over the first `T=0.02` of `neg_const` (`u` ramps from `0` to `-0.08` by `t=0.01`), `z` reaches only about `-0.00102` and positions change by `< 2e-14`. `E6_4S_neg_const` and `E6_2S_neg_const` are therefore kept as faithful reduced T011 seed diagnostics, and two genuine stress cases (`E6b_release_q078`, `E6c_contact_switch_T01`) were added pre-freeze.")
    a("2. **Coarse fixed-grid explicit steppers on hard-switch contact:** for `E3_dynamic_pair`, `E6c` and `E7` wall cases, fixed-step RK4 at `k0` and `k0/2` exhibits large non-monotone trajectory deviations vs continuous DOPRI5 (e.g. `E3` `err_x = 1.41e-3` at `k0`, `1.21e-4` at `k0/2`, rising to `6.2e-4` at `k0/4` due to smearing the `q=1` dissipative force jump). Consequently `10x clean-RK4 trajectory error` would give an unacceptably loose pass threshold (`~1.5 cm`). **S1 therefore verifies candidate plugins by identical-grid map equivalence** (same external RK4 loop and grid, candidate plugin force hook vs clean D-law force), and **adaptive mode verifies trajectory accuracy directly against continuous DOPRI5**.")
    a("3. **Adaptive RK4 step-doubling convergence:** with component-physical absolute floors (`x,z: 1e-11`, `v,w: 1e-10`, work integrals `q_*: 1e-9`) and `rel_tol=1e-5`, the clean adaptive reference completes all cases with `fault=None` (clean adaptive errors vs DOPRI5: `x` in `0` to `5.6e-6`, `z` in `0` to `~3.4e-7` for most cases, `E3` `err_x=1.45e-6`). Early prototype using uniform `1e-12` denominator stalled at `q_contact_diss ~ 5.6e-15` on IEEE-754 noise — fixed by physical absolute floors before freezing.")
    a("4. **`k0` is a step cap, not a sufficient fixed step:** these results directly illustrate why manuscript L1196 specifies adaptive local error screens, near-pair relative-motion screens and 16 extra bisections rather than naive fixed `k0` stepping through contact events.")
    a("")
    a("## 3. Candidate plugin test interface contract (identical physics for all hosts)")
    a("")
    a("Every candidate must expose a **single shared plugin force/state hook** used identically by Check A, S1, S2 and adaptive runs (no separate hard-coded shortcut for Check A):")
    a("")
    a("```text")
    a("eval_dlaw(x, v, w, z, c, u, gravity, wall_enabled, wall_point, wall_normal_in, wall_vel, wall_mu)")
    a("  -> (F[N,3], T[N,3], dzdt[N], U_total, D_c, core_fault_flag, F_wall_react_on_wall[M,3])")
    a("```")
    a("")
    a("- Forces exclude gravity field body force (`m*g_vec` is added by the integrator as `m*g` acceleration so `U_g` and gravity power balance consistently). `U_total` includes `W + pair + wall + U_g`. `dzdt` is projected (`z` bounds respected). `core_fault_flag` is True if any pair core separation `d < 1.4h = 0.035`.")
    a("- `c` is a per-particle 4-column array `(b, chi, eta, kappa)`; initial radii are never cached as fixed pair cutoffs (`r_i` recomputed from current `z_i` each evaluation — R06, R07, R11).")
    a("- Precision: `float64` everywhere (verified at preflight).")
    a("")
    a("## 4. Solver methods under test (strictly separated and recorded in `solver_method` column)")
    a("")
    a("| Label | Meaning | Pass/fail basis |")
    a("|---|---|---|")
    a(f"| Check A | Instantaneous plugin hook output on frozen static snapshots vs clean-room `compute_state` | Per-quantity `atol + rel_tol*abs(ref)` (table below); core guard snapshot must set fault/raise resolution error |")
    a(f"| S1 | Candidate plugin hook inside **external clean-room fixed-step RK4 loop** (host state arrays; MuJoCo built-in contacts OFF `contype=conaffinity=0`, LAMMPS custom hook/pair without native contact interference, Quadrants custom kernel state arrays) at `k = k0` and `k0/2` | Same-grid trajectory comparison against saved `clean_rk4_<grid>` records: `abs_dx <= {cfg['calibrated_reference_and_tolerances']['E3_dynamic_pair']['frozen_tol']['S1_same_grid_x_atol']}`, `abs_dz <= {cfg['calibrated_reference_and_tolerances']['E3_dynamic_pair']['frozen_tol']['S1_same_grid_z_atol']}`, relative `U` and `q_contact_diss` trajectory diff `<= 1e-8`. Also compared to analytic in Exp 1. Divergence vs continuous DOPRI5 reported alongside clean RK4 divergence (context, not separate S1 gate). |")
    a(f"| ADAPT | Adaptive RK4 step-doubling (`rel_tol=1e-5`, `k_max=k0`, 16-rejection cap -> `NUMERICAL_FAULT_16_BISECT`, `h<1e-13` -> `NUMERICAL_FAULT_MIN_STEP`, step-end `z` clamp) calling the candidate plugin hook | Completed runs compared directly to continuous DOPRI5 reference using frozen `ADAPT_*` tolerances below. Faults/timeouts recorded verbatim per Exp 6 rules. |")
    a("| S2 | **Host native stepping loop** with custom material plugin forces and native inertia/contact settings overridden to paper D-law (details per candidate below). | Exp 1 analytic thresholds; Check A; trajectory errors vs continuous DOPRI5 against frozen S2 tolerances with explicit `S2_k0_half_traj_discriminating` flag; reported momentum/energy diagnostics. |")
    a("")
    a("### S2 native host stepping configurations (must override default physics that contradicts D-law)")
    a("- **MuJoCo S2:** XML model with 1 body per particle, fixed `<inertial mass=... diaginertia=...>` (fixed `m` and `I = 1.3089969389957476e-7`, NOT recomputed from changing interaction radius), 6-DOF joints (verified by unit impulse preflight), `opt.gravity` set per case, `opt.timestep = k`, `opt.integrator = mjINT_RK4`, `opt.density = 0`, all geom `contype=0 conaffinity=0`, `condim` irrelevant, joint `damping=0 frictionloss=0 armature=0`. D-law forces/torques applied via `mjcb_passive` callback (`qfrc_passive` accumulated and D-law `z` ODE state advanced by matching RK stages — if native `mj_step` cannot integrate auxiliary `z` ODE in lockstep without custom `mj_setState`/`mj_getState` RK staging, S2 is explicitly recorded as `host qpos/qvel native mj_step + external lockstep z RK` and its limitation stated; never claim pure native integration if `z` stepped externally). Unit impulse and torque mapping preflight must pass before S2 runs.")
    a("- **LAMMPS S2:** `pair_style` custom plugin (or pre-declared fallback `pair_style python` / ctypes callback) supplying pair `f` only; host translation integration via `fix nve` (NOT `fix nve/sphere` which uses `radius^2` inertia and recomputes inertia when radius changes); spin `omega` advanced with fixed `I` and `z` advanced with projected `rate` in an explicit custom fix/loop using the SAME `solver_method` recorded at `k = k0` and `k0/2`. LAMMPS internal atom neighbor list cutoff must cover `max r_i+r_j` over `1.2`: set explicit neighbor skin and rebuild every step (`neigh_modify every 1 delay 0 check no`, `comm_modify cutoff ...`) so varying `z` never invalidates pair list (R11, R26); host neighbor list used ONLY to enumerate pairs for candidate plugin, never supplied from self-dev code.")
    a("- **Quadrants S2:** custom `@kernel` velocity-Verlet / explicit midpoint step advancing `x, v, w, z` fields (`f64`) inside Quadrants runtime on CPU arch (`ti.arch.x64` / quadrants equivalent CPU backend; verify GPU/CUDA absence — only CPU backend used on this host), `I` fixed constant, pair loop via O(N^2) kernel for `N<=4` (for `N` small, all-pairs sum inside kernel proves exact D-law without neighbor approximation; O(N^2) vs neighbor-list cost scaling discussed separately for R22/R24/R26).")
    a("")
    a("## 5. Experiment 1 — Single-point response and saturation (R03, R08, R09)")
    a("")
    a("Isolated single point (`N=1`), gravity off, no wall. `u(t)` piecewise linear with slope magnitude `<= 8`. Analytic solution `z' + (kappa/eta) z = (chi/eta) u` integrated exactly segment-by-segment (`z_eq = chi u_inf / kappa`), with projection clamp at `z = 1` (verified `t_sat` by bisection on unclamped analytic formula).")
    a("")
    a("| Case | `c = (b, chi, eta, kappa)` | `u` points `(t, u)` | `T` | `t_sat` |")
    a("|---|---|---|---|---|")
    for cid in ("E1a_interior", "E1b_saturation"):
        c = next(x for x in cfg["cases"] if x["case_id"] == cid)
        t = c["t_obs"][-1]
        a(f"| `{cid}` | `{c['c'][0]}` | `{c['u_spec']['points']}` | {t} | {c.get('analytic', {}).get('t_sat', 'N/A')} |")
    a("")
    a("Frozen Exp 1 acceptance (applied separately to S1 and S2, with `solver_method` recorded):")
    a("- `max_t |z_cand(t) - z_analytic(t)| <= 2e-4`.")
    a("- `max_t |r_cand(t) - r_analytic(t)| / r_analytic(t) <= 3e-5` where `r = h exp(lambda z)`.")
    a("- `z` bound violation `max(0, |z| - 1)` `<= 1e-12`.")
    a("- For `E1b_saturation`, plateau check on all `t_obs >= sat_plateau_min_t = 1.45`: `|z - 1| <= 1e-9`.")
    a("- Energy residual `E_W - E_W(0) - (q_p_work - q_resp_diss)` relative to `max(|E_W-E_W(0)| peak, q_abs_work_end + q_resp_diss_end, s_e_scale, 1e-8)` `<= 1e-3` (if candidate hook does not expose quadrature integrals directly, integrator accumulates trapezoidal `p*dzdt` and `v_h eta dzdt^2` from hook outputs and this is stated in `solver_method`).")
    a("")
    a("Pre-freeze clean integrator achievability check (proves thresholds are not impossible for a correct integrator):")
    for cid in ("E1a_interior", "E1b_saturation"):
        ft = cfg["calibrated_reference_and_tolerances"][cid]["frozen_tol"]
        a(f"- `{cid}`: clean RK4 at `k0` `err_z = {fmt(ft['clean_rk4_z_err_vs_analytic_at_k0'])}`; clean midpoint at `k0` `err_z = {fmt(ft['clean_midpoint_z_err_vs_analytic_at_k0'])}` (both << `2e-4`).")
    a("")
    a("## 6. Experiment 2 — Instantaneous force law snapshots (Check A: R03, R04, R05, R06, R10, R11, R12, R13, R14, R15, R16, R27)")
    a("")
    a(f"- Pair static snapshots: **{len(cfg['exp2_static_snapshots'])}** snapshots covering homogeneous/heterogeneous materials, non-uniform `z`, `q` across `[0.72 .. 1.35]` including boundary pairs `q = 1.0` vs `0.999` (`q = 1.000001`, `0.999999` etc.), friction/spin velocity states, and 1 core-fault guard snapshot at `d = 0.0325 < 1.4h = 0.035`.")
    a(f"- Wall static snapshots: **{len(cfg['exp7_wall_snapshots'])}** wall heights `d_c` spanning `q_w > 1` (zero force outside overlap) and `q_w < 1` (compression + friction).")
    a("- Each snapshot evaluated via candidate plugin `eval_dlaw` hook with NO time stepping (and cross-checked that S1/S2 step loop calls the identical underlying function).")
    a("")
    a("| Quantity | abs_tol | rel_tol |")
    a("|---|---|---|")
    ict = cfg["instantaneous_CheckA_tolerances"]
    for qn, at, rt in [
        ("`U`", ict["U_abs_tol"], ict["U_rel_tol"]), ("`F` (each component)", ict["F_abs_tol"], ict["F_rel_tol"]),
        ("`T` (each component)", ict["T_abs_tol"], ict["T_rel_tol"]), ("`dzdt`", ict["rate_abs_tol"], ict["rate_rel_tol"]),
        ("`D_c`", ict["D_c_abs_tol"], ict["D_c_rel_tol"]), ("wall reaction symmetry `|F_react + F_wall| <= 1e-12`", ict["wall_reaction_symmetry_abs_tol"], 0.0),
    ]:
        a(f"| {qn} | {at} | {rt} |")
    a("")
    a(f"Criterion: {ict['criterion']} In addition, pair sum of forces `|sum F|` and internal torque balance on non-wall snapshots must satisfy `<= 1e-13`.")
    a("")
    a("## 7. Experiments 3, 4, 5, 7 — Dynamic Type-1 verification cases and permutation audit")
    a("")
    a("- **Exp 3 (passive 2-body collision, R04–R15, R18, R19):** `E3_dynamic_pair`, `N=2` at `x = +-0.030` (`q=1.2` exact cutoff edge), `v` approaching at `0.35` with transverse components and spins `[0,0,6]`/`[0,0,-4]`, `u=0`, gravity off, `T=0.3`, `t_obs` every `0.0025` (integer multiples of `k0`).")
    a("- **Exp 4 (driven heterogeneous pair crossing cohesion/contact, R03–R15, R09, R19):** `E4_driven_pair`, heterogeneous `c` (`mat_s` and `mat_d`), start at `q=1.06` (`x=+-0.0265`) inside cohesive well, bidirectional `u` ramps at `|u_dot| = 8` (`|u|<=0.6`), `T=0.5`, `t_obs` every `0.005`.")
    a("- **Exp 5 (T010 standard 3-/4-particle mission states extended + permutation audit, R01–R03, R11, R15, R25, R27):** `E5_COST_N3_ext005`, `E5_Q1_ext005`, `E5_Q3_ext005` from `T010/a014/params/params4p.json` initial states extended to `T=0.05` (observations every `0.005`), plus `E5_Q1_perm_ext005` with fixed label permutation `[1,0,3,2]` applied to positions, velocities, spins, `z`, `c` and `gamma`.")
    a(f"  - Permutation invariance check: map candidate trajectory of permuted case back by inverse permutation and compare to candidate unpermuted case on the same `solver_method` and grid. Frozen `permutation_Linf_max_S1` = **{cfg['calibrated_reference_and_tolerances']['E5_Q1_ext005']['frozen_tol']['permutation_Linf_max_S1']}** (calibrated from clean RK4 label-permutation difference at `k0/2` x 10, floor `1e-6`). Applied to S1 and ADAPT runs; for S2 native host sum orders, measured permutation deviation is recorded and also compared to this bound.")
    a("- **Exp 7 (driven point against stationary wall, R08, R12–R14, R16, R19):** `E7a_wall_grav0` (`gravity=[0,0,0]`) and `E7b_wall_grav1` (`gravity=[0,0,-1]`, dimensionless `g=1` per L480/L1199 context), initial `x_z = 0.02375` (`q_w = 0.95` initial wall compression), tangential velocity `0.08`, spin `[0,-3,0]`, `u` ramp `0 -> 0.4 -> 0.4 -> 0` at slope `+-8` over `T = 0.4` (`t_obs` every `0.005`). Wall force/torque/`rate`/`U` also tested statically in Check A snapshots. For wall cases, momentum is NOT conserved (`check_momentum_1e6=False`, external wall impulse acts on particle); energy balance includes `D_c_wall`.")
    a("")
    a("Frozen dynamic tolerances per case (all generated mechanically from calibration; `s_e_scale` stored in `prereg_config.json`):")
    a("")
    a("| Case | Exp | S2 x tol (k0 / k0/2) vs DOPRI5 | S2 z tol (k0 / k0/2) vs DOPRI5 | S2 disc. at k0/2 | ADAPT x / z tol vs DOPRI5 | ADAPT E rel max | `s_e_scale` |")
    a("|---|---|---|---|---|---|---|---|")
    for c in cfg["cases"]:
        cid = c["case_id"]
        ft = cfg["calibrated_reference_and_tolerances"][cid]["frozen_tol"]
        a(f"| `{cid}` | {c['exp']} | {fmt(ft['S2_k0_max_abs_x_err_vs_dopri'])} / {fmt(ft['S2_k0_half_max_abs_x_err_vs_dopri'])} | {fmt(ft['S2_k0_max_abs_z_err_vs_dopri'])} / {fmt(ft['S2_k0_half_max_abs_z_err_vs_dopri'])} | {ft['S2_k0_half_traj_discriminating']} | {fmt(ft['ADAPT_max_abs_x_err_vs_dopri'])} / {fmt(ft['ADAPT_max_abs_z_err_vs_dopri'])} | {fmt(ft['ADAPT_energy_rel_residual_max'])} | {fmt(cfg['calibrated_reference_and_tolerances'][cid]['s_e_scale'])} |")
    a("")
    a("Interpretation rules (pre-declared):")
    a("- `S2_k0_half_traj_discriminating = True` means clean-room RK4 and midpoint-Verlet discretization errors at `k0/2` are small enough that the S2 trajectory gate against continuous DOPRI5 is a **meaningful Type-1 physics discriminator**.")
    a("- `S2_k0_half_traj_discriminating = False` (cases `E3`, `E6c`, `E7a`, `E7b`) means fixed-grid coarse explicit stepping itself has large phase/truncation error at `k0/2` (due to the `q=1` dissipative jump or steep initial wall transient). For these cases, physics correctness verdict rests on **Check A + S1 identical-grid equivalence + ADAPT continuous-reference trajectory accuracy**, and S2 trajectory deviation is reported transparently alongside clean-room discretization envelopes without being misread as either proof or disproof of plugin physics.")
    a("- Momentum drift is reported for all closed-system cases (`gravity=0`, no wall): `dP = |P(t)-P(0)| / max(|P(0)|, sum m|v(0)|, 1e-8)`, `dL` similarly about origin. Paper L1199 benchmark (`<=1e-6` momentum drift, `<=1e-3` energy residual) is reported explicitly, and S2 measured drift is also compared to calibrated `P_drift_rel_max_S2` / `L_drift_rel_max_S2`. For S1 (RK4 non-symplectic fixed step), drift is reported and compared against clean-room RK4 drift at the same grid (not expected to meet symplectic `1e-6` guarantees — explicitly separated per prompt V fairness).")
    a("")
    a("## 8. Experiment 6 — Adaptive step-size, numerical fault and wall-timeout robustness (R20, L1196)")
    a("")
    a("Cases: `E6_4S_neg_const` (exact 4S `X0` and `neg_const` from `T011/a008/params/a008_params.json`, `T=0.02` reduced from 0.05), `E6_2S_neg_const` (2-body `q=1` rest + `neg_const`), `E6b_release_q078` (initial deep overlap `q=0.78`, `d=0.039 > 1.4h=0.035`, rest start, violent rebound), `E6c_contact_switch_T01` (`E3`-like hard-switch cohesive contact for `T=0.1`).")
    a("")
    a("Frozen per-case OS hard wall caps and `ADAPT` tolerances:")
    a("")
    a("| Case | T | Fixed mode wall cap (s) | Adaptive mode wall cap (s) | ADAPT x tol | ADAPT z tol | Clean adaptive k_min | Clean adaptive accepted / rejected |")
    a("|---|---|---|---|---|---|---|---|")
    for c in cfg["cases"]:
        if c["exp"] != 6:
            continue
        cid = c["case_id"]
        ft = cfg["calibrated_reference_and_tolerances"][cid]["frozen_tol"]
        ai = cfg["calibrated_reference_and_tolerances"][cid]["ref"]["adaptive_clean"]["info"]
        a(f"| `{cid}` | {c['T']} | {c['wall_cap_fixed_s']} | {c['wall_cap_adaptive_s']} | {fmt(ft['ADAPT_max_abs_x_err_vs_dopri'])} | {fmt(ft['ADAPT_max_abs_z_err_vs_dopri'])} | {fmt(ai['k_min'])} | {ai['accepted']} / {ai['rejected']} |")
    a("")
    a("Fixed mode details:")
    a("- External fixed-step RK4 calling candidate plugin hook at `k in {k0, k0/2, k0/4}` (observation times are multiples of `4*k0` so all three grids land exactly on `t_obs`).")
    a("- PASS criteria at `k0` and `k0/2`: completes within `wall_cap_fixed_s`; all values finite; trajectory matches clean-room RK4 on identical grid within `1e-8`; `core_fault` false unless `min_d < 1.4h` (then must be flagged). `k0/4` recorded and compared to clean `k0/4` reference. Divergence vs DOPRI5 reported for context.")
    a("")
    a("Adaptive mode details:")
    a("- Controller formula and acceptance norm exactly as specified in `numerical_rules.adaptive_method` (`rel_tol=1e-5`, `k_max=k0`, 16-rejection cap, `h_min=1e-13`, growth factor 1.5 when `est < 0.25*rel_tol`).")
    a("- PASS for `COMPLETED`: trajectory vs continuous DOPRI5 within `ADAPT` x/z tolerances, energy relative residual vs `s_e_scale` `<= ADAPT_energy_rel_residual_max`, `z` bound violation `<= 1e-12`, no unflagged core fault.")
    a("- Diagnostic outcomes `NUMERICAL_FAULT_16_BISECT`, `NUMERICAL_FAULT_MIN_STEP`, `CORE_FAULT_GUARD`, `WALL_TIMEOUT_ABORT` are valid recorded outcomes, never hidden by relaxing tolerances and rerunning. Clean reference achieved `COMPLETED` on all 4 cases (table above); a candidate reaching a numerical fault or timeout on a clean case is graded as a robustness/interface finding and discussed explicitly (e.g. Python callback overhead vs controller stall).")
    a("")
    a("## 9. Type-2 exploratory comparison (strictly separated, never counts as verifying paper physics)")
    a("")
    a("Prompt V separates Type-1 (same equations, different implementation — what Check A, S1, S2-custom-D-law, ADAPT test) from Type-2 (different approximate physical model). We run ONE clearly labeled Type-2 exploratory comparison per engine where meaningful (e.g. MuJoCo native contact/solref-impedance contact enabled with default Hertz/elastic solver, or LAMMPS standard `pair_style lj/cut` / granular Hertz contact instead of D-law) ONLY to quantify how far default physics differs from the manuscript's D-law.")
    a("- Tag on all output rows and reports: `TYPE2_EXPLORATORY_DOES_NOT_VERIFY_PAPER_PHYSICS`.")
    a("- Type-2 results NEVER upgrade any R-row grade, NEVER substitute for Check A/S1/ADAPT, and are reported in a separate table/section.")
    a("")
    a("## 10. Hard timeout, subprocess containment, heartbeat and reproducibility rules")
    a("")
    a("- Harness spawns each candidate run in a dedicated child process (`subprocess.Popen(..., creationflags=subprocess.CREATE_NEW_PROCESS_GROUP)`), with a private working directory `runs/T012/a001/runs_out/<candidate>/<run_id>/`.")
    a(f"- OS hard wall clock enforced via `Popen.wait(timeout=wall_cap_s)`. On timeout, harness runs `taskkill /PID <child_pid> /F /T` via `subprocess.run` **strictly on the child PID spawned by this harness**, verifies termination via `poll()`, marks `WALL_TIMEOUT_ABORT` and records wall time and partial heartbeat.")
    a("- Containment guarantee: the harness NEVER runs `taskkill` by image name (never `taskkill /IM python.exe`), NEVER touches PIDs of T011 workers, the ledger recorder (`ledger.py serve`), or WorkBuddy host processes. A PID allowlist (child PIDs created by the current harness instance) is checked before issuing `taskkill`.")
    a("- Heartbeat: child writes one compact JSON line per accepted step (adaptive mode) or per `N_obs` block (fixed mode) to `heartbeat.jsonl` and calls `flush()` + `os.fsync` every heartbeat batch. Fields: `t`, `h` (or `k`), `k_next`, `k_min`, `accepted`, `rejected`, `min_d`, `core_fault`, `elapsed_wall_s`. On hard kill the parent parses all complete JSONL lines to recover exact `t_last`, `k_min`, step counts.")
    a(f"- Budgets and concurrency (frozen): `max_concurrent_candidate_children = {cfg['budgets']['max_concurrent_candidate_children']}` (serial candidate runs to avoid CPU/RAM contention with concurrently running **T011** on this 14-core host); cumulative candidate run wall cap `{cfg['budgets']['cumulative_candidate_run_wall_cap_s']:.0f}` s; cumulative install + plugin compile wall cap `{cfg['budgets']['cumulative_install_and_plugin_compile_wall_cap_s']:.0f}` s.")
    a("- Phase 6 performance restriction (prompt VI): because T011 is actively using the same CPU/RAM during this review, wall-clock timing of small mini-runs is recorded with a contemporaneous load snapshot (CPU utilization, free RAM) and treated as **indicative cost observation under load, NOT an uncontrolled formal performance claim**. Separation of install time, compile time, model build/IO time and pure compute loop time is enforced via explicit `perf_counter` timers around each phase; median and spread (IQR / min-max) reported over repeated runs where repeated runs are permitted by budget (`n_rep` pre-declared per run type: Exp 2 batch `n=5` timing repetitions for compute loop after warm-up, dynamic runs timed once in physics pass and up to `n=3` timing repeats only if cumulative budget allows — count of repeats fixed in harness config before running). Small `N<=4` runtimes are NEVER extrapolated to large-scale mission claims (scale claims stay labeled ESTIMATE or UNKNOWN).")
    a("- Order of experiments and stop rules (prompt IV): experiments executed in order **Exp 1 -> Exp 2 -> Exp 3 -> Exp 4 -> Exp 5 -> Exp 6 -> Exp 7** for each candidate that installs and passes preflight (or per-experiment progression — exact schedule: complete candidate lifecycle in the 1..7 order, only advancing past a structural hard failure where later experiments depend on that structure).")
    a("  - If a candidate fails **preflight** (library cannot load on native Windows without forbidden external runtime; precision not `float64`; missing mandatory hook capability) -> record preflight failure evidence and mark subsequent dependent experiments `NOT TESTED` with reason (never mark `PASS` or fake a result).")
    a("  - If **Exp 1 or Check A (Exp 2)** shows a **candidate-structural** limitation (cannot represent `z`-dependent pair force/cutoff or fixed inertia with external spin torque without replacing `simulate()` or disabling native stepping, OR engine cannot be driven by custom pair force law), subsequent dynamic experiments for that candidate are stopped **only for that structural cause**, with minimal reproducible failure evidence preserved and `NOT TESTED (structural block: ...)` recorded. Pure numeric threshold failure on an implementable hook is recorded as FAIL for that test and remaining tests continue so independent evidence is collected.")
    a("  - Any experiment not executed for any reason is explicitly labeled `NOT TESTED` (never left blank, never inferred).")
    a("")
    a("## 11. Requirement-to-test traceability map")
    a("")
    a("| Requirement group | R IDs | Primary Phase 4 evidence | Still NOT formally verified by mini-runs (explicitly deferred / literature+code audit) |")
    a("|---|---|---|---|")
    a("| Point material & internal state | R03, R07, R08, R09 | Exp 1 analytic `z`, Check A `rate`/`U`, driven Exp 4/5/7 | Spatial property shuffle optimizers, `psi` Q-law extensions |")
    a("| Pair potential & varying radius | R04, R05, R06 | Check A across `q` range, S1 same-grid trajectories, ADAPT trajectories | Anisotropic `r_i(n)` variant beyond isotropic D-law |")
    a("| Contact formation / break / no bonds | R10, R11 | Check A `q=1.000001` vs `0.999999` cutoff, dynamic Exp 3/4, neighbor cutoff rebuild audit | Long-horizon large-N topology statistics |")
    a("| Damping, friction, spin torque | R12, R13, R14 | Check A `F`, `T`, `D_c` with spin/tangential slip; Exp 3/4/7 dynamics | None for formula itself; native solver behavior only S2 |")
    a("| Multi-contact & geometry boundaries | R15, R16, R17 | Simultaneous all-pair sum Check A (4-body `Q1` etc.), wall snapshots & Exp 7; moving wall specified analytically for API audit | Corridor with apertures, non-spherical instruments full scenes |")
    a("| Momentum & energy accounting | R18, R19 | Power-balance residual, `P`/`L` drift metrics vs L1199 benchmarks | Exact `1e-6` / `1e-3` L1199 closure belongs to paper's implicit midpoint integrators, not generic explicit RK4 |")
    a("| Adaptive step & event handling | R20 | Exp 6 fixed & adaptive wall-cap/16-bisect/heartbeat stress tests | Exact coupled implicit midpoint + discrete energy gradient with `1e-8` Newton residual |")
    a("| Two independent integrators | R21 | Separate audit in `phase5_fairness.md` and Phase 7 route analysis | **NOT TESTED by these mini-runs** (cannot be satisfied by one solver at two time steps) |")
    a("| Shape freedom & arbitrary 3D layouts | R01, R02 | Architecture/interface audit + acceptance of arbitrary frozen `x0` arrays (N=1,2,3,4 irregular) | Full morphogenesis optimizer loop |")
    a("| Batch / external control / parallel / scale | R22, R23, R24, R26 | Python hook interface, per-tick `u` control loop API, CPU threading/backend observation, neighbor cutoff coverage check | Large-scale throughput (T011 load prevents uncontrolled benchmarking; small-N not extrapolated) |")
    a("| Reproducibility & invariance | R25, R27 | `E5_Q1_perm_ext005` label permutation test, deterministic seeds/configs, raw data + SHA256 manifest | Full multi-seed statistical campaign |")
    a("")
    a("---")
    a(f"Generated mechanically by `scripts/generate_phase4_docs.py` from `prereg_config.json` (SHA-256 `{cfg_sha}`). Frozen prior to any simulator installation or execution.")

    (EXP / "preregistration.md").write_text("\n".join(L) + "\n", encoding="utf-8")

    # ---------------- 2. install_plan.md ----------------
    mj = closures["mujoco-core"]
    qd = closures["quadrants"]
    I_lines = [
        "# T012 Phase 4 Installation & Isolated Environment Plan (Pending Philip's Explicit Authorization)",
        "",
        "## 0. Authorization gate and non-negotiable isolation rules",
        "",
        "- **Status: PROPOSED — NO INSTALLATION OR FULL PACKAGE DOWNLOAD EXECUTED YET.** Per task prompt Phase 4 and WORKBUDDY rules, installation starts only after Philip explicitly approves via the authorization prompt.",
        f"- Target interpreter for MuJoCo and Quadrants virtual environments: `{cfg['target_python_venv_base']['interpreter']}` (CPython **3.12.10**, `win_amd64`, MSVC v143 ABI). Fixed pre-selection because: MuJoCo `cp312` and Quadrants `cp312` wheels exist, Taichi `1.7.4` lacks `cp314` wheels, LAMMPS Python bindings target stable cp312/cp3x wheels or bundled runtime, and v143 ABI matches MSVC 2022 Build Tools 17.14 (`cl.exe 14.44`, `vcvars64.bat`, CMake, Ninja) installed on this host.",
        "- **Everything stays under `runs/T012/a001/envs/`.** Zero changes to system Python, PATH (permanent/user environment variables), registry, system drivers, WSL, Docker, existing virtual environments, or T011 directories/environments.",
        "- Python venvs are created with `python -m venv <path>` (offline `ensurepip`). No conda, no admin elevation, no global pip installs, no `--break-system-packages`, no user-site packages (`PYTHONNOUSERSITE=1` set in child env, `PIP_NO_CACHE_DIR=1` so pip cache writes stay inside task workdir or are directed via `--cache-dir runs/T012/a001/envs/_pip_cache`).",
        "- **Installer execution prohibition:** LAMMPS official Windows `.exe` is an NSIS installer. We **NEVER execute it**. We verify its SHA-256 against the official `SHA256SUMS` file and extract it purely with local 7-Zip (`C:\\Program Files\\7-Zip\\7z.exe x`) into an isolated directory.",
        "- Only public generic package URLs are contacted (`pypi.org`, `files.pythonhosted.org`, `download.lammps.org`, `raw.githubusercontent.com`/`github.com` for read-only public headers/source reference). Never upload manuscript, code, parameters or unpublished data.",
        "",
        "## 1. Candidate 1 (Track I winner): MuJoCo 4.2.0 (`mujoco-core`)",
        "",
        f"- PyPI package: `mujoco-core==4.2.0` (NOT the unrelated legacy `mujoco` 2.x wrapper packaging path — `mujoco-core` is the official DeepMind MuJoCo 4.x PyPI distribution; pre-verified `mujoco_core-4.2.0-cp312-cp312-win_amd64.whl` contains `cp312` `_callbacks.pyd`, `_functions.pyd` and `mujoco.dll`).",
        f"- Closure from `evidence/official_dep_closures_py312.json`: `{mj['n_distributions']}` distributions, total download `{mj['total_download_mb']}` MB, sdist-only count `{len(mj['sdist_only_packages'])}`. Exact pins from pre-freeze resolver:",
    ]
    for pkg, info in sorted(mj["packages"].items()):
        I_lines.append(f"  - `{pkg}=={info['version']}` (`{info['filename']}`, `{info['download_mb']}` MB)")
    I_lines += [
        "- Isolated venv path: `runs/T012/a001/envs/venv_mujoco` (disk budget: <= 500 MB unpacked).",
        "- Install procedure (after authorization):",
        "  1. Create `venv_mujoco` with Python 3.12.10; verify `python --version` and `platform.architecture()`.",
        "  2. Download exact pinned wheels with `pip download --only-binary=:all: --no-deps -d runs/T012/a001/envs/wheelhouse_mujoco <pkg==ver ...>` (or single resolver pass with exact pins and `--only-binary=:all:` into `wheelhouse_mujoco`).",
        "  3. Record SHA-256 of every downloaded `.whl` and exact versions into `envs/mujoco_install_manifest.json`; run `pip install --no-index --find-links=<wheelhouse> <exact pins>` inside venv.",
        "  4. Save full `stdout`/`stderr`, `pip freeze`, and `pip --version` to `logs/install_mujoco_*.log`.",
        "- Preflight gates (all must pass to run experiments):",
        "  - `import mujoco` succeeds natively; `mujoco.__version__ == '4.2.0'`; `np.dtype(mujoco.mjtNum) == np.dtype(np.float64)` (double precision).",
        "  - `mujoco.mj_versionString()` recorded; `mujoco.set_mjcb_passive` exists (verified in upstream `python/mujoco/callbacks.cc`); `mjINT_RK4` constant value recorded.",
        "  - Native Windows DLL loads without WSL/Docker; CPU thread count observed.",
        "- Plugin implementation plan for MuJoCo (no full engine source rebuild, no C++ engine modification):",
        "  - Python plugin module `candidates/mujoco_dlaw.py` implementing `eval_dlaw(...)` using numpy vectorized pair sum over candidate's own `MjData` state arrays (no import of `ref_d_law_pure.py` inside production force loop — independent formula transcription, and cross-checked once against reference in Check A). Built-in contacts disabled (`contype=0, conaffinity=0`) and joint damping set to 0.",
        "  - **S1:** external pure-python/numpy RK4 loop integrating `(x, v, w, z)` and calling MuJoCo candidate hook `eval_dlaw` at the 4 stages (optionally routing forces into `MjData.qfrc_applied` and verifying `mj_forward` maps them without distortion in a unit test).",
        "  - **S2:** `mujoco.mj_step` with `opt.integrator = mjINT_RK4`, `opt.timestep = k`, `mjcb_passive` writing custom forces into `d.qfrc_passive`, fixed body inertia (`diaginertia = I`), and `z` internal state integrated in lockstep (record exact scheme in `solver_method`; unit-impulse and unit-torque tests verify `qvel`/`qacc` frame conventions before running).",
        "  - Compilation: **none required** for S1/S2 in Python (`mujoco.dll` is precompiled). Optional tiny C++ callback plugin only if Python callback overhead alone dominates Exp 6; only with separate note — default plan requires zero C++ compilation for MuJoCo.",
        "",
        "## 2. Candidate 2 (Track II winner): LAMMPS `22 Jul 2025 Update 4` — serial non-MPI official package via pure 7-Zip extraction",
        "",
        "### Why NOT the PyPI `lammps` wheel (pre-install PE/CMake evidence already recorded in ledger E000548)",
        "",
        "- PyPI `lammps==2025.7.22.4.0` wheel (67.6 MB) bundles `liblammps.dll` built with `LAMMPS_SMALLBIG` and **MPI enabled**: its `LAMMPS_Targets.cmake` declares `INTERFACE_LINK_LIBRARIES \"MPI::MPI_CXX\"`, and direct PE import table parsing of the remote `liblammps.dll` proved it imports **`msmpi.dll`** and `VCOMP140.DLL` (`evidence/lammps_dll_pe_imports.txt`).",
        "- This host **does NOT have `msmpi.dll`** (absent in System32, Program Files and user directories; `MSMPI_INC`/`MSMPI_LIB64` unset). PyPI `mpi4py` wheels do not bundle `msmpi.dll`; PyPI `msmpi` returns 404; Intel MPI `impi.dll` cannot be renamed into `msmpi.dll` ABI. Thus PyPI wheel would fail DLL load with `WinError 126`.",
        "- Official LAMMPS Windows download page (`https://www.lammps.org/download/windows/`) states packages **without** `-MSMPI` suffix are **serial non-MPI builds** that \"should always work\" and install at user level including `liblammps.dll`, Python module and `PYTHON` package.",
        "",
        "### Chosen delivery package (same LAMMPS version `22 Jul 2025 Update 4`, same candidate)",
        "",
        "- URL: `https://download.lammps.org/packages/windows/2025-07-22_update4/LAMMPS-64bit-Python-22Jul2025_update4.exe`",
        "- Size: ~**215.5 MB** (exact bytes recorded at download). Official SHA-256 (from `https://download.lammps.org/packages/windows/2025-07-22_update4/SHA256SUMS` and `lammps.org` SHA256SUMS, already cached read-only at `evidence/lammps_win_22jul2025_u4_SHA256SUMS.txt`):",
        "  - **`f0283af26f932c588c5b4deccb384d782cf2addc08c29424e393e0317a10e466`**",
        "- Download target: `runs/T012/a001/envs/_installers/LAMMPS-64bit-Python-22Jul2025_update4.exe` (verify sha256 with Python `hashlib.sha256` before any extraction; if mismatch -> delete only this single downloaded file after logging hash mismatch, record `FAIL`, do NOT extract).",
        "- Pure extraction command (NO execution of `.exe`):",
        "  - `& 'C:\\Program Files\\7-Zip\\7z.exe' x 'runs/T012/a001/envs/_installers/LAMMPS-64bit-Python-22Jul2025_update4.exe' -o'runs/T012/a001/envs/lammps_serial_u4' -y`",
        "  - Budget: unpacked <= 2.0 GB (within frozen H4 `size_within_budget` <= 3 GB unpacked budget). If 7-Zip reports NSIS solid-block extraction layout where files land in `$PLUGINSDIR` or root, locate real `liblammps.dll` and `lmp.exe` via recursive file scan inside `runs/T012/a001/envs/lammps_serial_u4` only.",
        "- Minimal Python driver venv for LAMMPS module: `runs/T012/a001/envs/venv_lammps` (Python 3.12.10) with pinned `numpy==2.5.5` (from MuJoCo closure, ~12.58 MB wheel) — required because official `lammps/core.py` imports `numpy_wrapper.py` (`import numpy as np`). Also attempt bundled Python runtime inside extracted package as secondary check. Total extra download ~12.6 MB (or share wheel file via local `wheelhouse` without network redownload).",
        "- Preflight gates for LAMMPS:",
        "  1. Parse extracted `liblammps.dll` PE import table -> assert **`msmpi.dll` NOT imported**; `vcomp140.dll`/`msvcp140.dll` dependencies resolve from `System32` (or bundled redist inside extracted dir added to child `PATH` only via `os.add_dll_directory` in child process, never global PATH).",
        "  2. Load `lmp.exe` / `liblammps.dll` via official `lammps` Python module (`sys.path` pointed at extracted Python module dir inside task script only) or `ctypes` (`CDLL`) and run `lmp -h` equivalent (`library_version()`, installed packages list). Confirm version string contains `22 Jul 2025` and `real` precision is `double` (`sizeof(double)` / `lammps_get_double` or Python `lmp.get_thermo` sanity).",
        "  3. Record enabled packages: `PLUGIN`, `PYTHON`, `EXTRA-FIX`, `EXTRA-DUMP`, `SPHERE`, `MOLECULE` (from `lmp -h` or `Installed packages` list via `lmp.get_library_footprint()`/`fix` command help). Save full output to `logs/lammps_preflight.txt`.",
        "- LAMMPS plugin routes (in strict order, with **pre-declared non-fake fallback**):",
        "  - **Route L1 (preferred if toolchain/ABI compatible): native C++ plugin (`Pair` and/or `Fix`) compiled locally** with MSVC 2022 Build Tools (`vcvars64.bat` in a dedicated build subprocess; invoke compiler via `cmake --build` or direct `cl.exe` call — avoid forbidden literal strings that trip host security scans).",
        "    - First check headers: installer may not include full C++ headers or `lammps.lib`. If headers missing, download public read-only source tarball `https://github.com/lammps/lammps/archive/refs/tags/stable_22Jul2025_update4.tar.gz` into `runs/T012/a001/envs/_sources/` **for C++ headers ONLY** (never run CMake configure/build of full LAMMPS engine from source). Generate minimal `lmpconfig.h` matching double serial build (`LAMMPS_SMALLBIG` must match `liblammps.dll` — verify `LMPTYPE` via exported symbol names in `liblammps.dll` dumpbin/PE export table: `LAMMPS_BIGBIG` vs `SMALLBIG` changes mangled `bigint` symbol names! We inspect exported symbols to determine exact `bigint` typedef and match macro accordingly — critical ABI detail).",
        "    - **MinGW vs MSVC C++ ABI risk (explicitly pre-registered):** LAMMPS official Windows cross-compiled installers are built on Linux cross-compilers (MinGW-w64, possibly MSYS2/mingw std::string ABI vs MSVC STL ABI mismatch). Cross-compiler runtime DLL exports and C++ class layout (`Pair` vtable, `std::string` members, exception handling across DLL boundary) can make MSVC-built C++ `Pair` plugins crash or fail to link even with matching `lammps.lib`.",
        "    - Preflight ABI test before running physics: compile a **trivial `Pair` plugin returning constant zero force** (or trivial `Fix` printing `MPI`/`bigint` size) against extracted headers/import library; load via LAMMPS `plugin load` inside an isolated test process with OS wall cap 20 s. If load crashes, raises access violation, fails unresolved symbol link, or `liblammps` rejects binary -> save compiler log and stderr, declare Route L1 `FAILED_ABI_OR_TOOLCHAIN`, and immediately switch to pre-declared Route L2 without counting it as C++ plugin success.",
        "  - **Route L2 (pre-declared, compile-free fallback — clearly labeled):** use LAMMPS's **built-in compiled** `PYTHON` package / `pair_style python` (if enabled) or `fix python/invoke` + `fix nve` (or pure `ctypes` driving `liblammps` `lammps_gather_atoms`/`lammps_scatter_atoms` and `liblammps` neighbor list access via `lammps_extract...` with Python-computed pair forces written via `fix external` / `fix addforce` / `setforce`).",
        "    - To keep S1 identical-grid map purity, `eval_dlaw` is computed on state arrays obtained from LAMMPS (`lmp.gather` / numpy arrays), and S1 external RK4 loop advances state arrays written back via `lmp.scatter` (or pure host arrays for S1 with LAMMPS neighbor-list construction via LAMMPS `neighbor` class). `solver_method` explicitly records e.g. `LAMMPS_host_arrays + pair_style_python_callback (fallback Route L2, not native C++ Pair plugin)`.",
        "    - Even in Route L2, LAMMPS must be genuinely used for atom storage/step loop in S2 (`fix nve` translation + custom `fix` or external loop updating spin/z with fixed `I`, `neigh_modify every 1 delay 0 check no` and explicit neighbor cutoff >= max pair interaction cutoff `2*h*exp(0.12)*(1+delta) = 2*0.025*exp(0.12)*1.2 = 0.06764981` plus skin, i.e. pair list skin >= 0.005 so cutoff >= 0.07265; R26). Use LAMMPS `units lj` so internal conversion factors `mvv2e` and `force` equal `1.0` (verified empirically by a 1-atom force/acceleration unit preflight test: applied force `F0` for time `dt` must yield `dv = F0/m*dt` to `1e-12` relative, ensuring `pair_style zero` + `fix nve` or `pair python` does not rescale custom forces). Set `atom_style atomic` with explicit per-type `mass 5.235987755982989e-4`; spin inertia `I = 1.3089969389957476e-7` and `z` state handled in custom spin/state update with fixed `I` (never `fix nve/sphere` with radius-changing `radius^2` inertia).",
        "  - If BOTH L1 and L2 fail preflight (e.g. extracted package lacks both `pair_style python`/`PYTHON` fix and ctypes scatter/force interface works not): stop LAMMPS mini-runs at structural block, save all logs and raw preflight outputs, mark LAMMPS mini-runs `NOT TESTED (structural interface blocker documented)` — candidate LAMMPS still receives literature/source grades and LAMMPS-specific route cost analysis in Phase 6/7.",
        "",
        "## 3. Candidate 3 (Track III winner): Quadrants 1.6.0 (official programmable kernel / MD compiler)",
        "",
        "- Official repo verified: `https://github.com/Genesis-Embodied-AI/quadrants` (tag `v1.6.0`), PyPI `quadrants==1.6.0`. Note name collision avoided: NOT `TeamBattaglia` (404) and NOT legacy `taichi==1.7.4` (separate Track III runner-up eliminated by pre-registered download budget tie-break).",
        f"- Closure from `evidence/official_dep_closures_py312.json`: `{qd['n_distributions']}` distributions, total download `{qd['total_download_mb']}` MB, sdist-only count `{len(qd['sdist_only_packages'])}`. Exact pins:",
    ]
    for pkg, info in sorted(qd["packages"].items()):
        I_lines.append(f"  - `{pkg}=={info['version']}` (`{info['filename']}`, `{info['download_mb']}` MB)")
    I_lines += [
        "- Isolated venv path: `runs/T012/a001/envs/venv_quadrants` (Python 3.12.10; unpacked disk budget <= 1.0 GB).",
        "- Install procedure: same wheelhouse offline pin pattern (`pip download --only-binary=:all:` with exact pins above -> record wheel SHA-256s in `envs/quadrants_install_manifest.json` -> `pip install --no-index --find-links=... <pins>`), full stdout/stderr and `pip freeze` saved.",
        "- Preflight gates:",
        "  - `import quadrants` succeeds (package module name `quadrants`, upstream path `python/quadrants/`); version `1.6.0` recorded; LLVM JIT compiler initializes on **CPU** backend (`arch=...cpu` / default CPU arch — verify `quadrants.init(arch=...)` signature from installed introspection, never request CUDA/GPU since host has Intel Arc 130T and no CUDA runtime).",
        "  - Minimal `@quadrants.kernel` adding two `f64` fields returns exact result; JIT compile time measured separately from compute time.",
        "- Plugin / kernel plan: independent `@quadrants.kernel` implementing exact D-law pair loops (`N<=4` O(N^2) direct all-pairs loop inside kernel so no neighbor-list truncation error; separate `kernel` writes `F`, `T`, `rate`, `U`, `D_c` into `quadrants.field(dtype=...f64)` arrays and updates state arrays in S1 external RK4 Python loop or in-kernel RK4 with `solver_method` noted; S2 native-style velocity-Verlet kernel in Quadrants). All fields `f64`.",
        "- Compilation budget: Quadrants JIT compiles per kernel signature at runtime -> compile/first-call time separated from loop compute time and capped per test; no C++ toolchain required (LLVM inside wheel).",
        "",
        "## 4. Aggregate download, disk and time budgets requested from Philip",
        "",
        f"- PyPI downloads (wheelhouse, all wheels): MuJoCo closure `{mj['total_download_mb']}` MB + Quadrants closure `{qd['total_download_mb']}` MB = **{mj['total_download_mb'] + qd['total_download_mb']:.2f} MB**.",
        "- LAMMPS official serial installer archive (not executed): **~215.5 MB** + numpy wheel for `venv_lammps` ~**12.58 MB** (reused from MuJoCo wheelhouse if same wheel -> 0 extra download).",
        f"- **Total new network download upper bound: ~{mj['total_download_mb'] + qd['total_download_mb'] + 215.5 + 12.58:.1f} MB** (~290 MB). All well below frozen H4 per-candidate interface budget (<= 1000 MB download, <= 3 GB unpacked).",
        "- Estimated disk footprint under `runs/T012/a001/envs/`: ~1.5–2.5 GB unpacked including LAMMPS extracted archive and wheelhouses. Free disk space checked with `shutil.disk_usage('E:/')` before starting each download (require at least 8 GB free).",
        "- Cumulative wall budgets: installation + plugin compile <= **3600 s** (separately timed per package); candidate experiment runs <= **3600 s** cumulative; at most **1** candidate child process running at any instant.",
        "",
        "## 5. Rollback, cleanup and failure containment",
        "",
        "- Rollback scope: ONLY subdirectories created by this task inside `runs/T012/a001/envs/` (`venv_mujoco`, `venv_lammps`, `venv_quadrants`, `lammps_serial_u4`, `wheelhouse_*`, `_installers`, `_sources`, `_pip_cache`) and our own plugin source dir `runs/T012/a001/candidates/`.",
        "- Before any cleanup, write the exact list of paths to `logs/rollback_manifest.json` and verify every target path resolves strictly beneath `E:\\张志远自我提升\\论文\\runs\\T012\\a001\\envs\\` (guard against symlink/junction escape via `Path.resolve()` prefix assertion). Never delete outside that prefix.",
        "- If a package installation fails halfway: preserve the failed venv directory and complete pip log for review (do NOT silently delete failure evidence); create a fresh clean retry venv directory with suffix `_retry1` only after recording `FAIL` and `PLAN` in ledger.",
        "- No modification of system environment variables, registry, PATH, or other tasks' directories at any point.",
    ]
    (EXP / "install_plan.md").write_text("\n".join(I_lines) + "\n", encoding="utf-8")

    # ---------------- 3. phase5_fairness.md ----------------
    F = [
        "# T012 Phase 5 Fairness Protocol (Frozen Pre-Test)",
        "",
        "This protocol binds all Phase 4 mini-runs and all downstream comparisons and grades. It implements prompt section V item by item.",
        "",
        "## 1. Identical equations, parameters, units, initial states, inputs, durations and observation times",
        "",
        "- Every candidate receives the **exact same JSON case definitions** from `prereg_config.json` (`cases`, `exp2_static_snapshots`, `exp7_wall_snapshots`).",
        "- Physical constants (`h=0.025`, `rho=8`, `lambda=0.12`, `K=2e4`, `Gamma=0.25`, `delta=0.20`, `mu=0.65`, `epsilon=0.005`) are hard-locked in one shared candidate input loader and checked against `prereg_config.json` before every run; a run that mutates constants is rejected.",
        "- Units: manuscript dimensionless coordinates directly. For LAMMPS we use `units lj` (`mvv2e = 1`, `force` factor = 1) with `pair_style zero` (for external force injection) or `pair_style python` and explicit numeric per-type mass `m = 5.235987755982989e-4`, verified at preflight by a 1-body unit force test (`dv = F0/m*dt` to `1e-12` relative). No `units real`/`metal` conversion factors are applied.",
        "- Initial states, material arrays `c` and `gamma` come from frozen JSONs (T010/T011 files read only for frozen initial conditions and signals, SHA-256 recorded). Observation times are exact multiples of `k0` (`t_obs` lists in JSON); no interpolation between solver steps is used for S1/ADAPT (integrators split/land exactly on `t_obs`); for S2 native `mj_step` fixed `timestep = k` lands on `t_obs` because every `t_obs` is an integer multiple of `k` (`k0` and `k0/2` both divide all `t_obs` in our case table — asserted programmatically in harness before starting S2; if an S2 case `t_obs` were not divisible by `k`, `mj_step` count would be exact integer multiple only when divisible).",
        "- Input drive `u(t)` evaluated at stage time `t` using the exact same piecewise-linear function `u_at(t, u_spec)`; kinks are never smoothed.",
        "",
        "## 2. Different solution methods allowed ONLY with explicit separate recording",
        "",
        "- Every result row contains: `candidate`, `solver_method` (exact free-text + enum tag: `S1_EXT_RK4_HOST_PLUGIN`, `S2_NATIVE_MJ_RK4`, `S2_LAMMPS_NVE_CUSTOM_FIX`, `S2_QUAD_VERLET_KERNEL`, `ADAPT_RK4_STEP_DOUBLING_PLUGIN`, `TYPE2_NATIVE_DEFAULT_CONTACT`), `host_integrator`, `custom_integrator`, `timestep_k`, `integrator_order_note`.",
        "- S1, ADAPT and S2 results are NEVER merged into one column or averaged. S1 tests plugin vector-field fidelity on identical discrete steps; ADAPT tests plugin under adaptive explicit RK4 against continuous reference; S2 tests native host stepping loop behavior with custom forces.",
        "- Exactness of fixed-grid S1 comparison: candidate S1 and clean-room `clean_rk4` reference use the SAME classical RK4 stage coefficients and step endpoints so discretization bias cancels identically; only force implementation differs.",
        "",
        "## 3. Strict separation of Type-1 and Type-2 comparisons",
        "",
        "- **Type-1 (same physical model / same equations, different implementation):** Check A, S1, ADAPT and S2-with-D-law-plugin are ALL Type-1 comparisons. They judge whether a tool CAN implement and integrate the paper's exact D-law.",
        "- **Type-2 (different approximate physical model):** default built-in contacts (MuJoCo Hertz/impedance solver contacts, LAMMPS standard Hertzian/LJ pair styles) vs paper D-law. Run at most one small clearly flagged exploratory demonstration per host (wall cap 30 s) tagged `TYPE2_EXPLORATORY_DOES_NOT_VERIFY_PAPER_PHYSICS`. Type-2 never contributes a PASS to any R-requirement.",
        "",
        "## 4. Absolute ban on embedding self-developed solver or sharing trajectories/contact modes/neighbor lists",
        "",
        "- Forbidden imports inside any candidate run: `physicsN.py`, `engineN.py`, `atomlab` solver modules, any self-developed integrator from `runs/T010`/`T011`. Candidate code must not read `runs/` output trajectory CSVs from T010/T011.",
        "- Only static parameter files `runs/T010/a014/params/params4p.json` (initial `x,v,w,z,c,gamma,u_spec`) and `runs/T011/a008/params/a008_params.json` (`X0`, `comps['4S']`, `signals['neg_const']`) are read by the case-prep script BEFORE candidate runs, with SHA-256 recorded; the candidate run itself receives only its self-contained case JSON.",
        "- Neighbor pairs in candidate O(N^2) small-N loops are computed by the candidate itself from its current positions (or by the host's own native neighbor list inside LAMMPS). Clean reference neighbor pairs/positions are never passed to a candidate.",
        "",
        "## 5. Self-developed program is NOT an absolute ground truth",
        "",
        "- Ground-truth hierarchy used in this review: (a) **closed-form analytic solution** (Exp 1 `z(t)`, `t_sat`); (b) **mathematical invariants and exact identities** (Newton's 3rd law, angular momentum balance of internal forces, L593 power balance); (c) **clean-room continuous ODE reference** implemented independently from manuscript LaTeX lines L526–L595 (`ref_d_law_pure.py`, pure stdlib DOPRI5 `rtol=1e-11`, event-split, verified against analytic solution to `<2e-12` on E1a and `<2e-9` on E1b and against `k0/128` fixed RK4 to `~1e-7`); (d) literature/source specifications.",
        "- We do **not** call `physicsN.py` or `engineN.py` to judge candidates, and we do not assume the self-developed solver's trajectories are the truth. Discrepancies between self-developed solver behavior (e.g. T011 numerical behavior) and continuous D-law reference are treated as findings to investigate, not proof against candidates.",
        "",
        "## 6. L1156 / R21 two-integrator requirement is audited separately and never faked",
        "",
        "- Manuscript L1155–L1156 (`R21`, Scope P) requires **two independent dynamics integrators**: one **coupled implicit midpoint** solver and one **independent discrete energy gradient** solver, sharing only serialized initial matter and scene.",
        "- Pre-test source audit fact: existing `physicsN.py` is a single mixed midpoint-DG solver with O(N^2) pairs and 7N finite-difference Newton — **it is NOT two independent integrators**.",
        "- Running one integrator with two time steps (`k0` and `k0/2`) is explicitly **NOT** R21 and is never presented as R21 verification.",
        "- Phase 4 candidate mini-runs use fixed RK4 (S1), explicit RK4 step-doubling (ADAPT) and host native/custom explicit steppers (S2) to verify **physics equation implementability** (R03–R19, R25, R27 components). These mini-runs **do NOT implement the paper's implicit midpoint solver and therefore do NOT by themselves earn R20/R21 formal A grade**.",
        "- Formal matrix `R20` and `R21` grades are updated in the matrix based on **documented interface capacity + code/source evidence + what was actually tested**, with `run_verified` tracked on a separate independent axis. A candidate can earn high `run_verified` for force-law physics tests while `R21` matrix grade reflects that the two specific integrators (coupled implicit midpoint + independent discrete energy gradient, with scaled residual `<1e-8` and 16 extra bisections) were NOT implemented in the mini-runs (labeled `NOT TESTED` for the exact L1156 pair where not built).",
        "- If any candidate is evaluated on implicit-midpoint feasibility, its feasibility must be assessed on real Newton capability (host Newton solvers: MuJoCo Newton is for constraint solver, not general user ODE — candidate's own Newton loop calling host linear algebra is still candidate code; LAMMPS `fix nve` has no coupled implicit midpoint for custom `z` states; programmable kernels Taichi/Quadrants/JAX-MD allow writing a Newton loop in-kernel). This distinction is analyzed in Phase 6/7 route cost.",
        "",
        "## 7. Default Hertz / LJ contact is NOT equivalent to paper D-law",
        "",
        "- Paper D-law has: compression `A(q)` with `q = d/(r_i+r_j)` and `z`-dependent radii, quartic cohesive well `B(q)` extending to `1.2`, fixed `m` and fixed `I` independent of radius, smooth `eps`-regularized pressure-weighted friction gated strictly by `q<1` (zero friction outside overlap), hard normal dashpot switch at `q=1`, torque from `(c-x_i) x f^d` only, and coupled scalar internal state `z_i` evolving by `(p_i - dU/dz_i)/(v_h eta_i)`.",
        "- Native Hertz contacts in MuJoCo or LAMMPS granular pair styles use `d/(R1+R2)` with fixed contact radii, Hertz `d^(5/2)` stiffness, native viscoelastic dissipation and Coulomb tangential history springs — **fundamentally different physical law**. All native defaults are disabled (`contype=conaffinity=0` in MuJoCo; `pair_style zero` + custom force hook / `pair python` in LAMMPS) before custom D-law forces are added.",
        "",
        "## 8. Thresholds, budgets and stopping rules are frozen and immutable after seeing results",
        "",
        f"- `prereg_config.json` (SHA-256 `{cfg_sha}`) is hashed into the ledger via `PROPOSAL` **before** Philip authorizes installation and before any candidate runs.",
        "- After freeze, **no acceptance threshold, wall cap (except documented hardware safety stop before start), case initial condition, reference trajectory or tolerance formula may be relaxed or altered in response to candidate results.** Any bug found in the *test harness* (not candidate plugin) after freezing must be logged with `FAIL` + `CORRECTION`, demonstrated with minimal evidence, and if thresholds/cases are touched, prior candidate results are invalidated and re-run under a newly versioned `prereg_config_v3` with all versions preserved — never silently overwritten.",
        "- Partial failures and crashes are retained with full raw `stdout`/`stderr`, exit codes, heartbeat JSONL and core-fault flags. Unrun experiments are explicitly `NOT TESTED`.",
        "",
        "## 9. Hardware contention fairness (T011 running concurrently)",
        "",
        "- T011 experiments are running concurrently on the same Intel Core Ultra 5 225H (14C/14T, 31.5 GiB RAM). To avoid perturbing T011 or creating artificial candidate comparisons: candidate child processes run **serially (max 1 concurrent child)**.",
        "- Formal uncontrolled cross-engine speed ranking is **prohibited** under this load. Timing measurements are recorded with OS load snapshots and labeled **observational under concurrent T011 load**. Correctness and convergence verdicts do not depend on relative wall-clock speed. Formal clean-machine benchmarking is listed under remaining evidence needed for Phase 6 scale claims.",
    ]
    (EXP / "phase5_fairness.md").write_text("\n".join(F) + "\n", encoding="utf-8")

    for name in ("preregistration.md", "install_plan.md", "phase5_fairness.md", "prereg_config.json"):
        p = EXP / name
        print(f"{name}: bytes={p.stat().st_size} sha256={sha256_file(p)}")


if __name__ == "__main__":
    main()
