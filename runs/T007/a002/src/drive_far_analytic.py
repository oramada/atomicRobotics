"""T007 a001 Part 4: independent drive_far analytic and geometric analysis.

Independence: does NOT import T006 dg_solver or author material/substrates.
Derives single-particle ODE closed form, exact antiderivative of drive power,
rigorous non-interaction geometric proof, sign-change times, exact positive and
negative drive work under three definitions, and compares against T006 raw CSV.

Closed-form solution for eta*z' + kappa*z = chi*gamma*A*sin(w*t), z(0)=z0:
  alpha = kappa/eta, F0 = chi*gamma*A/eta, S = v_h*chi*gamma*A, w = 2*pi/period
  C = F0*alpha/(alpha^2+w^2), D = -F0*w/(alpha^2+w^2), E = z0 - D
  z(t)  = C*sin(wt) + D*cos(wt) + E*exp(-alpha*t)
  z'(t) = C*w*cos(wt) - D*w*sin(wt) - alpha*E*exp(-alpha*t)
Power P(t) = p(t)*z'(t) with p(t) = S*sin(wt).
Exact antiderivative raw_F(t) of P(t) (raw_F(0) is a constant offset that cancels in
interval differences raw_F(b) - raw_F(a)):
  raw_F(t) = 0.5*S*C*sin(wt)^2
             - S*D*w*(t/2 - sin(2*w*t)/(4*w))
             - S*alpha*E*(-exp(-alpha*t)*(alpha*sin(w*t) + w*cos(w*t))/(alpha^2 + w^2))
All integrals below use exact differences raw_F(b) - raw_F(a).
"""
import sys
sys.dont_write_bytecode = True

import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common_a002 import T006_ROOT, write_csv_x, write_json_x


def load_json_ro(path):
    with open(path, "r", encoding="ascii") as fh:
        return json.load(fh)


def main():
    tdir = T006_ROOT / "data" / "trajectories"
    cases_doc = load_json_ro(T006_ROOT / "params" / "cases.json")
    pr = load_json_ro(T006_ROOT / "params" / "t006_params.json")
    p = pr["physics"]
    case = next(c for c in cases_doc["cases"] if c["id"] == "drive_far")
    p4cfg_path = Path(__file__).resolve().parent.parent / "params" / "a002_part4_params.json"
    p4cfg = load_json_ro(p4cfg_path)["part4"]

    h = float(p["h"])
    lam = float(p["lambda"])
    kappa_delta = float(p["delta"])
    vol = 4.0 * math.pi * h ** 3 / 3.0
    amp = float(case["u_spec"]["amp"])
    per = float(case["u_spec"]["period"])
    T = float(case["T"])
    omega = 2.0 * math.pi / per
    gamma = [float(g) for g in case["gamma"]]
    c = case["c"]
    z_init = [float(z) for z in case["initial_state"]["z"]]
    st = case["initial_state"]

    def u_cmd(t):
        return amp * np.sin(omega * t)

    # ---------- 1. Rigorous geometric non-interaction proof ----------
    Zstar = []
    for i in range(2):
        chi_i = float(c[i][1])
        eta_i = float(c[i][2])
        kap_i = float(c[i][3])
        g_i = gamma[i]
        z_bound_drive = abs(chi_i * g_i * amp) / kap_i
        Zstar.append(max(abs(z_init[i]), z_bound_drive))
    r_max = [h * math.exp(lam * Zstar[i]) for i in range(2)]
    s_max = r_max[0] + r_max[1]
    d_cut_max = (1.0 + kappa_delta) * s_max
    x0_arr = np.array(st["x"][0], dtype=float)
    x1_arr = np.array(st["x"][1], dtype=float)
    v0_arr = np.array(st["v"][0], dtype=float)
    v1_arr = np.array(st["v"][1], dtype=float)
    a_vec = x1_arr - x0_arr
    w_vec = v1_arr - v0_arr
    d0 = float(np.linalg.norm(a_vec))
    a_dot_w = float(np.dot(a_vec, w_vec))
    q0 = d0 / (h * (math.exp(lam * z_init[0]) + math.exp(lam * z_init[1])))
    q_min_analytic_lower = d0 / s_max
    # d_lin^2(t) = ||a||^2 + 2*(a.w)*t + ||w||^2*t^2, derivative = 2*(a.w) + 2*||w||^2*t >= 0 for t>=0 since a.w>0
    geom_proof = dict(
        method="invariant interval bound on z ODE + no-first-crossing bootstrap with exact straight-line ballistic motion while q>=1+delta",
        why_no_forces_above_cutoff="For q>=1: comp=max(0,1/q-1)=0 so A(q)=A'(q)=0, N_ij=0 (zero tangential friction), and (q<1) indicator=0 (zero normal damping). For q>=1+delta B(q)=B'(q)=0, so f_c=0 and grad_z U_pair=0.",
        Z_star_bounds=Zstar, z_init=z_init, r_max=r_max, s_max=s_max, d_cut_max=d_cut_max,
        d0=d0, a_dot_w_rel=a_dot_w, w_rel_norm=float(np.linalg.norm(w_vec)),
        d_lin_min_over_t_ge_0=d0, q0=q0, q_min_analytic_lower_bound=q_min_analytic_lower,
        margin_m=d0 - d_cut_max, ratio_d0_over_dcutmax=d0 / d_cut_max,
        proven_non_interaction_for_all_t_ge_0=bool(a_dot_w > 0.0 and d0 > d_cut_max and q_min_analytic_lower > 1.0 + kappa_delta and max(abs(z) for z in z_init) <= max(Zstar)),
    )

    # ---------- 2. Closed form z and z_dot ----------
    coeff = []
    for i in range(2):
        chi_i, eta_i, kap_i = float(c[i][1]), float(c[i][2]), float(c[i][3])
        alpha = kap_i / eta_i
        F0 = chi_i * gamma[i] * amp / eta_i
        C = F0 * alpha / (alpha ** 2 + omega ** 2)
        D = -F0 * omega / (alpha ** 2 + omega ** 2)
        E = z_init[i] - D
        S = vol * chi_i * gamma[i] * amp
        coeff.append(dict(alpha=alpha, F0=F0, C=C, D=D, E=E, S=S, chi=chi_i, eta=eta_i, kappa=kap_i, gamma=gamma[i]))

    def z_ex(i, t):
        cf = coeff[i]
        return cf["C"] * np.sin(omega * t) + cf["D"] * np.cos(omega * t) + cf["E"] * np.exp(-cf["alpha"] * t)

    def dz_ex(i, t):
        cf = coeff[i]
        return (cf["C"] * omega * np.cos(omega * t) - cf["D"] * omega * np.sin(omega * t)
                - cf["alpha"] * cf["E"] * np.exp(-cf["alpha"] * t))

    def p_gen(i, t):
        # generalized drive force v_h*chi*gamma*u(t) with u(t)=amp*sin(omega*t) (same as vol*chi*gamma*amp*sin)
        return coeff[i]["S"] * np.sin(omega * t)

    def P_i(i, t):
        return p_gen(i, t) * dz_ex(i, t)

    def P_tot(t):
        return P_i(0, t) + P_i(1, t)

    def raw_F(i, t):
        cf = coeff[i]
        a = cf["alpha"]
        C, D, E, S = cf["C"], cf["D"], cf["E"], cf["S"]
        term1 = 0.5 * S * C * np.sin(omega * t) ** 2
        term2 = -S * D * omega * (0.5 * t - np.sin(2.0 * omega * t) / (4.0 * omega))
        term3 = -S * a * E * (-np.exp(-a * t) * (a * np.sin(omega * t) + omega * np.cos(omega * t)) / (a * a + omega * omega))
        return term1 + term2 + term3

    # ODE residual check on 10001 points
    tg = np.linspace(0.0, T, 10001)
    ode_res_max = []
    for i in range(2):
        r_ode = coeff[i]["eta"] * dz_ex(i, tg) + coeff[i]["kappa"] * z_ex(i, tg) - coeff[i]["chi"] * coeff[i]["gamma"] * u_cmd(tg)
        ode_res_max.append(float(np.max(np.abs(r_ode))))
    z_init_err = [abs(float(z_ex(i, 0.0)) - z_init[i]) for i in range(2)]

    # DOP853 independent ODE integration cross-check
    ivp_max_z_diff = []
    ivp_max_dz_diff = []
    for i in range(2):
        chi_i, eta_i, kap_i = coeff[i]["chi"], coeff[i]["eta"], coeff[i]["kappa"]
        sol = solve_ivp(lambda t, y, ii=i: (chi_i * coeff[ii]["gamma"] * amp * math.sin(omega * t) - kap_i * y[0]) / eta_i,
                        (0.0, T), [z_init[i]], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
        assert sol.success, sol.message
        zs_ivp = sol.sol(tg)[0]
        z_ex_arr = np.asarray(z_ex(i, tg), dtype=float)
        ivp_max_z_diff.append(float(np.max(np.abs(zs_ivp - z_ex_arr))))
        dz_ivp = np.array([(chi_i * coeff[i]["gamma"] * amp * math.sin(omega * float(t)) - kap_i * float(zz)) / eta_i
                           for t, zz in zip(tg, zs_ivp)])
        ivp_max_dz_diff.append(float(np.max(np.abs(dz_ivp - np.asarray(dz_ex(i, tg))))))

    # Antiderivative vs quad check on 500 uniform subintervals
    quad_interval_err = []
    for ksub in range(500):
        ta = T * ksub / 500.0
        tb = T * (ksub + 1) / 500.0
        for i in range(2):
            iv, _ = quad(lambda tt: float(P_i(i, tt)), ta, tb, epsabs=1e-32, epsrel=1e-13, limit=200)
            fa = float(raw_F(i, tb) - raw_F(i, ta))
            quad_interval_err.append(abs(fa - iv))
    max_quad_interval_err = max(quad_interval_err)

    # Informational 5-point stencil derivative residual of raw_F
    hfd = 1e-5
    ts_st = np.linspace(1e-3, T - 1e-3, 1000)
    dF_err = []
    for i in range(2):
        for t0s in ts_st:
            dF5 = (-float(raw_F(i, t0s + 2 * hfd)) + 8.0 * float(raw_F(i, t0s + hfd)) - 8.0 * float(raw_F(i, t0s - hfd)) + float(raw_F(i, t0s - 2 * hfd))) / (12.0 * hfd)
            dF_err.append(abs(dF5 - float(P_i(i, t0s))))

    # ---------- 3. Sign-change times and exact integrals ----------
    def find_roots_and_intervals(func):
        N = int(p4cfg["root_scan_intervals"])
        ts = np.linspace(0.0, T, N + 1)
        vals = [float(func(float(t))) for t in ts]
        interior_roots = []
        for j in range(1, N - 1):
            v0, v1 = vals[j], vals[j + 1]
            if v0 == 0.0:
                interior_roots.append(float(ts[j]))
            elif (v0 < 0.0 < v1) or (v1 < 0.0 < v0):
                r = brentq(lambda tt: float(func(tt)), float(ts[j]), float(ts[j + 1]),
                           xtol=p4cfg["brentq_xtol"], rtol=p4cfg["brentq_rtol"])
                interior_roots.append(float(r))
        # deduplicate roots close together
        roots_u = []
        for r in sorted(interior_roots):
            if not roots_u or abs(r - roots_u[-1]) > 1e-10:
                roots_u.append(r)
        part = [0.0] + roots_u + [T]
        intervals = []
        for k in range(len(part) - 1):
            a_t, b_t = part[k], part[k + 1]
            if b_t - a_t <= 0.0:
                continue
            mid = 0.5 * (a_t + b_t)
            sgn = 1 if float(func(mid)) > 0.0 else -1
            # exact antiderivative not available for sum via raw_F? yes raw_F0+raw_F1 is exact antiderivative of P_tot
            intervals.append(dict(t_left=a_t, t_right=b_t, sign=sgn, width=b_t - a_t, func_mid=float(func(mid))))
        return roots_u, part, intervals

    roots_tot, part_tot, iv_tot = find_roots_and_intervals(P_tot)
    roots_p0, _, iv_p0 = find_roots_and_intervals(lambda t: P_i(0, t))
    roots_p1, _, iv_p1 = find_roots_and_intervals(lambda t: P_i(1, t))

    # exact continuous M1 via F_tot = raw_F(0)+raw_F(1)
    W_pos_cont_M1, W_neg_cont_M1 = 0.0, 0.0
    W_pos_quad_M1, W_neg_quad_M1 = 0.0, 0.0
    M1_intervals_detail = []
    for iv in iv_tot:
        a_t, b_t, sgn = iv["t_left"], iv["t_right"], iv["sign"]
        dF = float(raw_F(0, b_t) + raw_F(1, b_t) - raw_F(0, a_t) - raw_F(1, a_t))
        iq, _ = quad(lambda tt: float(P_tot(tt)), a_t, b_t, epsabs=1e-32, epsrel=1e-13, limit=200)
        if sgn > 0:
            W_pos_cont_M1 += dF
            W_pos_quad_M1 += iq
        else:
            W_neg_cont_M1 += dF
            W_neg_quad_M1 += iq
        M1_intervals_detail.append(dict(t_left=a_t, t_right=b_t, power_sign=sgn, work_antideriv=dF, work_quad=iq,
                                        work_abs_err=abs(dF - iq)))
    cont_M1_vs_quad_diff = abs((W_pos_cont_M1 + W_neg_cont_M1) - (W_pos_quad_M1 + W_neg_quad_M1)) + max([abs(r["work_abs_err"]) for r in M1_intervals_detail] + [0.0])

    # M2 per-particle separate negative / positive integrals via raw_F(i)
    W_pos_cont_M2, W_neg_cont_M2 = 0.0, 0.0
    per_part_M2 = []
    for i, ivs in ((0, iv_p0), (1, iv_p1)):
        wp_i, wn_i = 0.0, 0.0
        wpq_i, wnq_i = 0.0, 0.0
        for iv in ivs:
            a_t, b_t, sgn = iv["t_left"], iv["t_right"], iv["sign"]
            dF = float(raw_F(i, b_t) - raw_F(i, a_t))
            iq, _ = quad(lambda tt, ii=i: float(P_i(ii, tt)), a_t, b_t, epsabs=1e-32, epsrel=1e-13, limit=200)
            assert abs(dF - iq) < 1e-20, (i, a_t, b_t, dF, iq)
            if sgn > 0:
                wp_i += dF
                wpq_i += iq
            else:
                wn_i += dF
                wnq_i += iq
        W_pos_cont_M2 += wp_i
        W_neg_cont_M2 += wn_i
        per_part_M2.append(dict(particle=i, W_pos=wp_i, W_neg=wn_i, W_pos_quad=wpq_i, W_neg_quad=wnq_i,
                                roots=roots_p0 if i == 0 else roots_p1))

    # Continuous signed total, energy balance identity check
    W_drive_cont_total = W_pos_cont_M1 + W_neg_cont_M1
    W_pot_0 = sum(vol * coeff[i]["kappa"] * z_init[i] ** 2 / 2.0 for i in range(2))
    zT0, zT1 = float(z_ex(0, T)), float(z_ex(1, T))
    W_pot_T = vol * coeff[0]["kappa"] * zT0 ** 2 / 2.0 + vol * coeff[1]["kappa"] * zT1 ** 2 / 2.0
    D_resp_cont = sum(quad(lambda tt, ii=i: vol * coeff[ii]["eta"] * float(dz_ex(ii, tt)) ** 2,
                           0.0, T, epsabs=1e-30, epsrel=1e-13, limit=1000)[0] for i in range(2))
    energy_identity_cont_gap = W_drive_cont_total - ((W_pot_T - W_pot_0) + D_resp_cont)

    # ---------- 4. Exact-z discrete T006-convention negative work ----------
    exact_z_discrete = {}
    for k in (0.004, 0.002, 0.001):
        n_steps = int(round(T / k))
        assert abs(n_steps * k - T) < 1e-12
        w_subs = []
        for j in range(n_steps):
            t_s = j * k
            t_e = (j + 1) * k
            t_m = (j + 0.5) * k
            # match T006 u_fn expression for sin: amp * math.sin(2.0*math.pi*t/per)
            u_m = amp * math.sin(2.0 * math.pi * t_m / per)
            pb0 = vol * float(c[0][1]) * gamma[0] * u_m
            pb1 = vol * float(c[1][1]) * gamma[1] * u_m
            wd = pb0 * (float(z_ex(0, t_e)) - float(z_ex(0, t_s))) + pb1 * (float(z_ex(1, t_e)) - float(z_ex(1, t_s)))
            w_subs.append(wd)
        w_arr = np.array(w_subs, dtype=float)
        w_pos = float(np.sum(w_arr[w_arr > 0.0]))
        w_neg = float(np.sum(w_arr[w_arr < 0.0]))
        exact_z_discrete[repr(k)] = dict(k=k, n_steps=n_steps, W_pos=w_pos, W_neg=w_neg, W_tot=w_pos + w_neg)

    # ---------- 5. Compare with T006 raw files (read-only) ----------
    t006_cmp = {}
    for tag, dt_nom in (("drive_far_dt1", 0.004), ("drive_far_dt2", 0.002), ("drive_far_dt3", 0.001)):
        with open(tdir / f"{tag}_substeps.csv", "r", encoding="ascii", newline="") as fh:
            subs = list(csv.DictReader(fh))
        w_csv = np.array([float(r["W_drive"]) for r in subs], dtype=float)
        w_pos_c = float(np.sum(w_csv[w_csv > 0.0]))
        w_neg_c = float(np.sum(w_csv[w_csv < 0.0]))
        w_tot_c = float(np.sum(w_csv))
        m_json = load_json_ro(tdir / f"{tag}_metrics.json")
        d_resp_c = sum(float(r["D_resp"]) for r in subs)
        d_con_c = sum(float(r["D_contact_total"]) for r in subs)
        q_min_sub = min(min(float(r["q_pre"]), float(r["q_stage"]), float(r["q_post"])) for r in subs)

        with open(tdir / f"{tag}_trajectory.csv", "r", encoding="ascii", newline="") as fh:
            tr = list(csv.DictReader(fh))
        d_nodes = [float(r["d"]) for r in tr]
        q_nodes = [float(r["q"]) for r in tr]
        upair_abs_max = max(abs(float(r["U_pair"])) for r in tr)
        z_err_nodes = [max(abs(float(r["z0"]) - float(z_ex(0, float(r["t"])))),
                           abs(float(r["z1"]) - float(z_ex(1, float(r["t"]))))) for r in tr]
        exz = exact_z_discrete[repr(dt_nom)]
        Wn_c = W_neg_cont_M1
        rel_vs_exz = abs(w_neg_c - exz["W_neg"]) / abs(exz["W_neg"])
        rel_vs_cont = abs(w_neg_c - Wn_c) / abs(Wn_c)
        t006_cmp[tag] = dict(
            dt_nom=dt_nom, n_substeps=len(subs), n_substeps_expected=int(round(T / dt_nom)),
            W_pos_csv_sum=w_pos_c, W_neg_csv_sum=w_neg_c, W_tot_csv_sum=w_tot_c,
            metrics_w_pos=float(m_json["w_drive_pos_sum"]), metrics_w_neg=float(m_json["w_drive_neg_sum"]),
            metrics_abs_diff_pos=abs(w_pos_c - float(m_json["w_drive_pos_sum"])),
            metrics_abs_diff_neg=abs(w_neg_c - float(m_json["w_drive_neg_sum"])),
            D_resp_csv_sum=d_resp_c, D_contact_csv_sum=d_con_c,
            q_min_substeps=q_min_sub, d_min_nodes=min(d_nodes), q_min_nodes=min(q_nodes),
            U_pair_abs_max_nodes=upair_abs_max, z_node_vs_exact_max_err=max(z_err_nodes),
            exact_z_discrete_W_neg=exz["W_neg"], exact_z_discrete_W_pos=exz["W_pos"],
            rel_diff_Wneg_vs_exact_z_discrete=rel_vs_exz,
            rel_diff_Wneg_vs_continuous_M1=rel_vs_cont,
            abs_diff_Wneg_vs_continuous_M1=w_neg_c - Wn_c,
            pass_wneg_vs_exz_rel_2pct=bool(rel_vs_exz < p4cfg["t006_wneg_vs_exact_z_discrete_rel_tol"]),
            pass_wneg_vs_cont_rel_2pct=bool(rel_vs_cont < p4cfg["t006_wneg_vs_continuous_rel_tol"]),
            frozen_gate_neg_lt_minus1e8_passed=bool(w_neg_c < -1e-8),
            frozen_gate_kept_failed=bool(not (w_neg_c < -1e-8)),
        )

    checks = dict(
        ode_resid_pass=all(v < p4cfg["z_ode_resid_max_tol"] for v in ode_res_max),
        dop853_pass=all(v < p4cfg["dop853_max_diff_tol"] for v in ivp_max_z_diff),
        antiderivative_quad_pass=all(e < p4cfg["antiderivative_quad_interval_abs_tol"] for e in quad_interval_err) and cont_M1_vs_quad_diff < p4cfg["continuous_vs_quad_abs_tol"],
        continuous_energy_identity_pass=abs(energy_identity_cont_gap) < p4cfg["continuous_energy_identity_abs_tol"],
        t006_csv_vs_metrics_pass=all(v["metrics_abs_diff_neg"] < p4cfg["t006_csv_vs_metrics_abs_tol"] and v["metrics_abs_diff_pos"] < p4cfg["t006_csv_vs_metrics_abs_tol"] for v in t006_cmp.values()),
        t006_wneg_vs_exz_pass=all(v["pass_wneg_vs_exz_rel_2pct"] for v in t006_cmp.values()),
        t006_wneg_vs_cont_pass=all(v["pass_wneg_vs_cont_rel_2pct"] for v in t006_cmp.values()),
        geometric_proof_pass=geom_proof["proven_non_interaction_for_all_t_ge_0"],
    )
    all_pass = all(checks.values())

    out = dict(
        independence_statement="No T006 solver or author material/substrates imports used. Pure closed-form derivation plus scipy DOP853, brentq and quad cross-checks. T006 raw files read only at comparison stage.",
        parameters=dict(h=h, lambda_=lam, delta=kappa_delta, vol=vol, amp=amp, period=per, T=T, omega=omega,
                        gamma=gamma, c=c, z_init=z_init),
        geometric_proof=geom_proof,
        ode_coefficients=coeff,
        z_final_exact=[zT0, zT1],
        checks=checks, all_diagnostic_checks_pass=all_pass,
        errors=dict(ode_resid_max=ode_res_max, z_init_abs_err=z_init_err, dop853_max_z_diff=ivp_max_z_diff,
                    dop853_max_dz_diff=ivp_max_dz_diff, antiderivative_vs_quad_max_abs_err=max_quad_interval_err,
                    cont_M1_vs_quad_max_abs_err=cont_M1_vs_quad_diff,
                    five_point_derivative_info_max= max(dF_err),
                    energy_identity_cont_gap=energy_identity_cont_gap),
        sign_changes=dict(
            P_tot_interior_roots=roots_tot, P_tot_root_count=len(roots_tot),
            P_tot_sign_intervals=M1_intervals_detail,
            P0_interior_roots=roots_p0, P1_interior_roots=roots_p1),
        continuous_work=dict(
            M1_def="negative/positive part of SUMMED power P_tot integrated over time",
            M1_W_pos=W_pos_cont_M1, M1_W_neg=W_neg_cont_M1, M1_W_tot=W_drive_cont_total,
            M2_def="each particle's negative/positive power integrated separately then summed",
            M2_W_pos=W_pos_cont_M2, M2_W_neg=W_neg_cont_M2, M2_per_particle=per_part_M2,
            W_pot_0=W_pot_0, W_pot_T=W_pot_T, D_resp_cont=D_resp_cont,
            M2_minus_M1_neg=W_neg_cont_M2 - W_neg_cont_M1,
            M2_over_M1_neg_ratio=W_neg_cont_M2 / W_neg_cont_M1),
        exact_z_discrete=exact_z_discrete,
        t006_comparison=t006_cmp,
        verdict_inputs=dict(
            threshold_magnitude_ratio_M2_over_M1=abs(W_neg_cont_M2) / abs(W_neg_cont_M1),
            threshold_over_exact_M1_abs=1e-8 / abs(W_neg_cont_M1),
            threshold_over_exact_M2_abs=1e-8 / abs(W_neg_cont_M2),
        ),
    )
    write_json_x("data/part4_drive_far_analytic.json", out)

    rows = []
    for k in ("0.004", "0.002", "0.001"):
        exz = exact_z_discrete[k]
        rows.append(dict(source=f"exact_z_discrete_k{k}", W_pos=exz["W_pos"], W_neg=exz["W_neg"],
                         W_tot=exz["W_tot"], rel_diff_vs_cont_M1=abs(exz["W_neg"] - W_neg_cont_M1) / abs(W_neg_cont_M1)))
    for tag in ("drive_far_dt1", "drive_far_dt2", "drive_far_dt3"):
        v = t006_cmp[tag]
        rows.append(dict(source=f"t006_{tag}", W_pos=v["W_pos_csv_sum"], W_neg=v["W_neg_csv_sum"],
                         W_tot=v["W_tot_csv_sum"], rel_diff_vs_cont_M1=v["rel_diff_Wneg_vs_continuous_M1"]))
    rows.append(dict(source="continuous_M1_negative_of_summed_power", W_pos=W_pos_cont_M1, W_neg=W_neg_cont_M1,
                     W_tot=W_drive_cont_total, rel_diff_vs_cont_M1=0.0))
    rows.append(dict(source="continuous_M2_sum_of_per_particle_negatives", W_pos=W_pos_cont_M2, W_neg=W_neg_cont_M2,
                     W_tot=W_pos_cont_M2 + W_neg_cont_M2, rel_diff_vs_cont_M1=(W_neg_cont_M2 - W_neg_cont_M1) / abs(W_neg_cont_M1)))
    write_csv_x("data/part4_work_comparison.csv",
                ["source", "W_pos", "W_neg", "W_tot", "rel_diff_vs_cont_M1"], rows)
    print("Part 4 written. all_checks_pass=", all_pass)
    print("M1 W_neg cont =", repr(W_neg_cont_M1), "M2 W_neg cont =", repr(W_neg_cont_M2))
    print("M1 W_pos cont =", repr(W_pos_cont_M1), "cont energy gap =", repr(energy_identity_cont_gap))
    print("P_tot roots =", roots_tot)
    for tag, v in t006_cmp.items():
        print(tag, "W_neg=", repr(v["W_neg_csv_sum"]), "rel_vs_cont=", v["rel_diff_Wneg_vs_continuous_M1"],
              "rel_vs_exz=", v["rel_diff_Wneg_vs_exact_z_discrete"], "z_err=", v["z_node_vs_exact_max_err"])
    return 0 if all_pass else 3


if __name__ == "__main__":
    raise SystemExit(main())
