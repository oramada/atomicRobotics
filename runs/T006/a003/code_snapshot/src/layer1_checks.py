"""Layer 1: frozen single-step discrete work identity and stage contact power checks.

Runs BEFORE any trajectory. Expected discrete-gradient work values come from the
independent stdlib reference endpoint potential difference and independent 3D
vector algebra (never from atomlab). Author material.internal and substrates.potential
are used ONLY as cross-check comparators, per task instructions.
"""
import sys
sys.dont_write_bytecode = True

import csv
import math
import os
import numpy as np

from common_paths import attempt_root, add_author_imports, load_json, write_json_x, write_text_x
import ref_pair
from dg_solver import discrete_grad_pair, stage_contact

add_author_imports()
from atomlab.material import internal as author_internal  # noqa: E402
from atomlab.substrates import potential as author_potential  # noqa: E402


def vsub(a, b):
    return [a[i] - b[i] for i in range(3)]


def vadd(a, b):
    return [a[i] + b[i] for i in range(3)]


def vscale(a, s):
    return [a[i] * s for i in range(3)]


def vdot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def vcross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def vnorm(a):
    return math.sqrt(vdot(a, a))


def ref_contact_independent(x0, x1, z0, z1, v0, v1, w0, w1, c, p):
    """Pure Python math contact reference on particle 0 from manuscript lines 543-565."""
    h = p["h"]
    r0 = h * math.exp(p["lambda"] * z0)
    r1 = h * math.exp(p["lambda"] * z1)
    s = r0 + r1
    dx = vsub(x1, x0)
    d = vnorm(dx)
    n = vscale(dx, 1.0 / d)
    q = d / s
    cp = vadd(x0, vscale(dx, r0 / s))
    ai = vsub(cp, x0)
    aj = vsub(cp, x1)
    slip = vsub(vadd(v1, vcross(w1, aj)), vadd(v0, vcross(w0, ai)))
    wn = vdot(slip, n)
    wt = vsub(slip, vscale(n, wn))
    wt_norm = vnorm(wt)
    comp = max(0.0, 1.0 / q - 1.0)
    ap = -comp / (q * q) if q < 1.0 else 0.0
    n_load = p["K"] * h ** 3 * (-ap) / s
    cn = 0.5 * h * h * math.sqrt(p["rho"] * p["K"])
    fn_mag = cn * max(0.0, -wn) if q < 1.0 else 0.0
    fn_vec = vscale(n, -fn_mag)  # force on particle 0 from normal damping
    ft_coeff = p["mu"] * n_load / math.sqrt(wt_norm * wt_norm + p["epsilon"] ** 2)
    ft_vec = vscale(wt, ft_coeff)
    fd = vadd(fn_vec, ft_vec)
    t0 = vcross(ai, fd)
    t1 = vcross(aj, vscale(fd, -1.0))
    dc_n = cn * (max(0.0, -wn) ** 2) * (1.0 if q < 1.0 else 0.0)
    dc_t = p["mu"] * n_load * wt_norm * wt_norm / math.sqrt(wt_norm * wt_norm + p["epsilon"] ** 2)
    p_mech = (vdot(fd, v0) + vdot(vscale(fd, -1.0), v1)
              + vdot(t0, w0) + vdot(t1, w1))
    return dict(fd=fd, t0=t0, t1=t1, slip=slip, wn=wn, wt_norm=wt_norm, q=q,
                loss=vdot(slip, fd), dc_n_pow=dc_n, dc_t_pow=dc_t, p_mech=p_mech,
                c_pt=cp, d=d)


def main():
    root = attempt_root()
    pr = load_json("params/t006_params.json")
    l1 = load_json("params/layer1_states.json")
    p = pr["physics"]
    settings = pr["solver"]
    g = pr["gates"]["layer1"]

    gate_rows = []
    state_rows = []
    limit_rows = []

    def add_gate(state_id, name, value, limit, comp, passed):
        gate_rows.append(dict(state_id=state_id, gate_name=name, value=repr(float(value)),
                              limit=str(limit), comparator=comp, passed=bool(passed)))

    # analytic gradient cross-check of solver_grad vs ref_pair.grad_u away from kinks
    for d_test, q_note in ((1.06 * 0.05, "cohesive"), (0.94 * 0.05, "repulsive")):
        gm_s = ref_pair.grad_u(d_test, 0.03, -0.02, 0.8, 0.6, p)
        from dg_solver import solver_grad
        gs = solver_grad(d_test, 0.03, -0.02, 0.8, 0.6, p)
        max_gdiff = max(abs(gm_s[i] - gs[i]) for i in range(3))
        add_gate("analytic_gradient_crosscheck", f"grad_match_{q_note}", max_gdiff, 1e-13, "<=", max_gdiff <= 1e-13)

    for st in l1["states"]:
        sid = st["id"]
        b0, b1 = st["b0"], st["b1"]
        x0m, x1m = np.array(st["x0m"], float), np.array(st["x1m"], float)
        x0p, x1p = np.array(st["x0p"], float), np.array(st["x1p"], float)
        am = x1m - x0m
        ap = x1p - x0p
        d_minus = float(np.linalg.norm(am))
        d_plus = float(np.linalg.norm(ap))
        z0m, z0p, z1m, z1p = st["z0m"], st["z0p"], st["z1m"], st["z1p"]
        assert min(d_minus, d_plus) >= 1.4 * p["h"]

        dg = discrete_grad_pair(d_minus, d_plus, z0m, z0p, z1m, z1p, b0, b1, p, settings)
        G = dg["g"]
        delta = np.array([d_plus - d_minus, z0p - z0m, z1p - z1m], float)
        u_minus_ref_std = ref_pair.u_pair(d_minus, z0m, z1m, b0, b1, p)
        u_plus_ref_std = ref_pair.u_pair(d_plus, z0p, z1p, b0, b1, p)
        du_ref = u_plus_ref_std - u_minus_ref_std
        b_arr = np.array([b0, b1], float)
        u_m_auth = author_potential("dilation", am, np.array([z0m, z1m]), b_arr, p)
        u_p_auth = author_potential("dilation", ap, np.array([z0p, z1p]), b_arr, p)
        du_author_sub = u_p_auth - u_m_auth
        sub_err = abs(du_author_sub - du_ref)
        add_gate(sid, "substrates_u_match", sub_err, g["substrates_u_abs"] + g["substrates_rel"] * abs(du_ref),
                 "<=", sub_err <= g["substrates_u_abs"] + g["substrates_rel"] * abs(du_ref))

        inner_err = abs(float(np.dot(G, delta)) - du_ref)
        inner_lim = g["work_inner_atol"] + g["work_inner_rtol"] * abs(du_ref)
        add_gate(sid, "dg_inner_work_identity", inner_err, inner_lim, "<=", inner_err <= inner_lim)

        # independent n_bar and forces (pure python math)
        n_bar_ref = [0.5 * (ap[i] + am[i]) * 2.0 / (d_plus + d_minus) for i in range(3)]
        # simpler exact: (ap+am)/(d_plus+d_minus)
        n_bar_ref = [(float(ap[i]) + float(am[i])) / (d_plus + d_minus) for i in range(3)]
        da = [float(ap[i] - am[i]) for i in range(3)]
        nbar_id_err = abs(vdot(n_bar_ref, da) - (d_plus - d_minus))
        add_gate(sid, "n_bar_inner_identity", nbar_id_err, g["n_bar_identity_atol"], "<=",
                 nbar_id_err <= g["n_bar_identity_atol"])

        fc0_ref = vscale(n_bar_ref, float(G[0]))
        fc1_ref = vscale(fc0_ref, -1.0)
        ar_err = vnorm(vadd(fc0_ref, fc1_ref))
        add_gate(sid, "action_reaction", ar_err, g["action_reaction_atol"], "<=",
                 ar_err <= g["action_reaction_atol"])

        dx0 = x0p - x0m
        dx1 = x1p - x1m
        w_cart = vdot(fc0_ref, [float(v) for v in dx0]) + vdot(fc1_ref, [float(v) for v in dx1])
        w_z = -float(G[1]) * (z0p - z0m) - float(G[2]) * (z1p - z1m)
        cart_err = abs((w_cart + w_z) + du_ref)
        add_gate(sid, "cartesian_plus_z_work_equals_neg_dU", cart_err, g["cartesian_work_atol"], "<=",
                 cart_err <= g["cartesian_work_atol"])

        mid_sep = [0.5 * ((float(x1m[i]) + float(x1p[i])) - (float(x0m[i]) + float(x0p[i]))) for i in range(3)]
        f_cross = vcross(fc0_ref, mid_sep)
        f_norm = vnorm(fc0_ref)
        ms_norm = vnorm(mid_sep)
        dir_err = vnorm(f_cross) / (f_norm * ms_norm) if f_norm > 0.0 and ms_norm > 0.0 else (0.0 if f_norm == 0.0 else 1.0)
        add_gate(sid, "central_force_parallel_midpoint_sep", dir_err, g["central_direction_rel_atol"], "<=",
                 dir_err <= g["central_direction_rel_atol"])

        zero_inc_ok = True
        if sid == "L1_zero_increment":
            zero_inc_ok = (dg["branch"] == "continuous_limit" and float(np.max(np.abs(delta))) == 0.0
                           and float(np.max(np.abs(G - dg["grad_mid"]))) == 0.0 and du_ref == 0.0)
            add_gate(sid, "zero_increment_exact_limit_branch", 0.0 if zero_inc_ok else 1.0, 0.0, "==",
                     zero_inc_ok)

        # Stage contact: solver function vs independent reference and author kernel
        x0b = [0.5 * (st["x0m"][i] + st["x0p"][i]) for i in range(3)]
        x1b = [0.5 * (st["x1m"][i] + st["x1p"][i]) for i in range(3)]
        zb0, zb1 = 0.5 * (z0m + z0p), 0.5 * (z1m + z1p)
        vb0, vb1 = st["vb0"], st["vb1"]
        wb0, wb1 = st["wb0"], st["wb1"]
        c = st["c"]
        sc = stage_contact(np.array(x0b), np.array(x1b), zb0, zb1, np.array(vb0), np.array(vb1),
                           np.array(wb0), np.array(wb1), c, p, True)
        rfc = ref_contact_independent(x0b, x1b, zb0, zb1, vb0, vb1, wb0, wb1, c, p)

        power_pair_err = abs(rfc["p_mech"] + (rfc["dc_n_pow"] + rfc["dc_t_pow"]))
        solver_dc_err = abs((sc["dc_n_pow"] + sc["dc_t_pow"]) - (rfc["dc_n_pow"] + rfc["dc_t_pow"]))
        stage_pow_err = max(power_pair_err, solver_dc_err)
        add_gate(sid, "stage_contact_power_consistency", stage_pow_err, g["stage_power_balance_abs"], "<=",
                 stage_pow_err <= g["stage_power_balance_abs"])

        x_arr = np.array([x0b, x1b], float)
        v_arr = np.array([vb0, vb1], float)
        w_arr = np.array([wb0, wb1], float)
        z_arr = np.array([zb0, zb1], float)
        c_arr = np.array(c, float)
        gam_arr = np.array(st["gamma"], float)
        out_m = author_internal(x_arr, v_arr, w_arr, z_arr, c_arr, st["u_stage"], gam_arr, p)
        out_s = author_internal(x_arr, np.zeros((2, 3)), np.zeros((2, 3)), z_arr, c_arr, st["u_stage"], gam_arr, p)
        fd_auth_0 = out_m["force"][0] - out_s["force"][0]
        fd_auth_1 = out_m["force"][1] - out_s["force"][1]
        auth_f_err = max(float(np.linalg.norm(fd_auth_0 - np.array(rfc["fd"]))),
                         float(np.linalg.norm(fd_auth_1 - np.array(vscale(rfc["fd"], -1.0)))),
                         float(np.linalg.norm(np.array(sc["f_d"]) - np.array(rfc["fd"]))))
        auth_f_lim = g["author_contact_abs"] + g["author_contact_rel"] * vnorm(rfc["fd"])
        add_gate(sid, "author_contact_force_vs_ref", auth_f_err, auth_f_lim, "<=", auth_f_err <= auth_f_lim)

        t_auth_err = max(float(np.linalg.norm(out_m["moment"][0] - np.array(rfc["t0"]))),
                         float(np.linalg.norm(out_m["moment"][1] - np.array(rfc["t1"]))))
        add_gate(sid, "author_contact_moment_vs_ref", t_auth_err, auth_f_lim, "<=", t_auth_err <= auth_f_lim)
        loss_err = abs(float(out_m["loss"]) - rfc["loss"])
        add_gate(sid, "author_loss_vs_ref", loss_err, auth_f_lim, "<=", loss_err <= auth_f_lim)

        w_pot_ref = ref_pair.w_pair_total(zb0, zb1, c[0][3], c[1][3], p)
        u_pair_ref_s = ref_pair.u_pair(rfc["d"], zb0, zb1, b0, b1, p)
        eng_err = abs(float(out_m["energy"]) - (w_pot_ref + u_pair_ref_s))
        add_gate(sid, "author_stage_energy_vs_ref", eng_err,
                 g["substrates_u_abs"] + g["substrates_rel"] * abs(w_pot_ref + u_pair_ref_s), "<=",
                 eng_err <= g["substrates_u_abs"] + g["substrates_rel"] * abs(w_pot_ref + u_pair_ref_s))

        state_rows.append(dict(
            state_id=sid, group=st["group"], d_minus=repr(d_minus), d_plus=repr(d_plus),
            q_minus=repr(d_minus / (p["h"] * (math.exp(p["lambda"] * z0m) + math.exp(p["lambda"] * z1m)))),
            q_stage=repr(rfc["q"]), delta_d=repr(float(delta[0])), du_ref=repr(du_ref),
            dg_branch=dg["branch"], den=repr(float(dg["den"])),
            work_inner_err=repr(inner_err), cart_work_err=repr(cart_err), nbar_err=repr(nbar_id_err),
            central_dir_err=repr(dir_err), action_reaction_err=repr(ar_err),
            stage_power_pair_err=repr(power_pair_err), author_f_err=repr(auth_f_err),
            author_loss_err=repr(loss_err), nbar_norm_minus_1=repr(math.sqrt(vdot(n_bar_ref, n_bar_ref)) - 1.0),
        ))

    # Continuous limit sequence
    ls = l1["limit_specs"]
    u_dir = ls["u_dir"]
    u_perp = ls["perp_dir"]
    tilt = ls["tilt"]
    u_plus = [math.cos(tilt) * u_dir[i] + math.sin(tilt) * u_perp[i] for i in range(3)]
    c_mid = ls["x_mid_center"]
    b0_l, b1_l = ls["b"]
    errs = []
    scales = ls["scales"]
    assert scales == g["limit_expected_scales"], "limit scales mismatch frozen gate spec"
    for sc_val in scales:
        dd = sc_val * ls["dd_base"]
        dm, dp = ls["d_bar"] - 0.5 * dd, ls["d_bar"] + 0.5 * dd
        z0m, z0p = ls["z0_bar"] - 0.5 * sc_val * ls["dz0_base"], ls["z0_bar"] + 0.5 * sc_val * ls["dz0_base"]
        z1m, z1p = ls["z1_bar"] - 0.5 * sc_val * ls["dz1_base"], ls["z1_bar"] + 0.5 * sc_val * ls["dz1_base"]
        am = [dm * u_dir[i] for i in range(3)]
        ap = [dp * u_plus[i] for i in range(3)]
        x0m = [c_mid[i] - 0.5 * am[i] for i in range(3)]
        x1m = [c_mid[i] + 0.5 * am[i] for i in range(3)]
        x0p = [c_mid[i] - 0.5 * ap[i] for i in range(3)]
        x1p = [c_mid[i] + 0.5 * ap[i] for i in range(3)]
        d_mg = float(np.linalg.norm(np.array(x1m) - np.array(x0m)))
        d_pg = float(np.linalg.norm(np.array(x1p) - np.array(x0p)))
        dg = discrete_grad_pair(d_mg, d_pg, z0m, z0p, z1m, z1p, b0_l, b1_l, p, settings)
        yb = dg["y_bar"]
        g_ref = ref_pair.grad_u(yb[0], yb[1], yb[2], b0_l, b1_l, p)
        G = dg["g"]
        abs_errs = [abs(float(G[i]) - g_ref[i]) for i in range(3)]
        e_max = max(abs_errs)
        g_ref_max = max(abs(v) for v in g_ref)
        errs.append(e_max)
        limit_rows.append(dict(scale=repr(float(sc_val)), d_minus=repr(d_mg), d_plus=repr(d_pg),
                              e_abs_max=repr(e_max), e_rel_max=repr(e_max / g_ref_max),
                              err_gd=repr(abs_errs[0]), err_gz0=repr(abs_errs[1]), err_gz1=repr(abs_errs[2]),
                              g_ref_gd=repr(g_ref[0]), g_dg_gd=repr(float(G[0]))))

    monotone = all(errs[i] > errs[i + 1] for i in range(len(errs) - 1))
    mono_req = bool(g["limit_monotone_strict"])
    add_gate("limit_sequence", "limit_error_strict_monotone", 1.0 if monotone else 0.0, 1.0, "==",
             (monotone if mono_req else True))
    ratio = errs[-1] / errs[0] if errs[0] > 0.0 else float("inf")
    add_gate("limit_sequence", "limit_error_ratio_last_over_first", ratio,
             g["limit_error_ratio_max_last_over_first"], "<=",
             ratio <= g["limit_error_ratio_max_last_over_first"])

    n_pass = sum(1 for r in gate_rows if r["passed"])
    all_pass = (n_pass == len(gate_rows))
    max_work_inner = max(float(r["work_inner_err"]) for r in state_rows)
    max_cart = max(float(r["cart_work_err"]) for r in state_rows)
    summary = dict(
        program_label=pr["program_label"], all_pass=all_pass,
        n_gates=len(gate_rows), n_gates_passed=n_pass,
        n_states=len(l1["states"]), n_limit_scales=len(scales),
        max_work_inner_err=max_work_inner, max_cart_work_err=max_cart,
        max_nbar_err=max(float(r["nbar_err"]) for r in state_rows),
        max_action_reaction_err=max(float(r["action_reaction_err"]) for r in state_rows),
        max_central_dir_err=max(float(r["central_dir_err"]) for r in state_rows),
        max_stage_power_err=max(float(r["stage_power_pair_err"]) for r in state_rows),
        max_author_force_err=max(float(r["author_f_err"]) for r in state_rows),
        max_author_loss_err=max(float(r["author_loss_err"]) for r in state_rows),
        limit_errors=errs, limit_ratio_last_over_first=ratio, limit_monotone=monotone,
        first_failed_gate=(next((dict(state_id=r["state_id"], gate_name=r["gate_name"],
                                      value=r["value"], limit=r["limit"])
                                  for r in gate_rows if not r["passed"]), None)),
    )

    for name, rows in (("data/layer1_gates.csv", gate_rows),
                       ("data/layer1_state_details.csv", state_rows),
                       ("data/layer1_limit_sequence.csv", limit_rows)):
        fields = list(rows[0].keys())
        lines = []
        import io
        buf = io.StringIO()
        wr = csv.DictWriter(buf, fieldnames=fields, lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)
        rel = name
        from common_paths import write_text_x as wtx
        wtx(rel, buf.getvalue())

    write_json_x("data/layer1_summary.json", summary)
    print("Layer 1 gates passed:", n_pass, "/", len(gate_rows), "all_pass:", all_pass)
    print("limit errors:", errs, "ratio:", ratio)
    if summary["first_failed_gate"]:
        print("first failed gate:", summary["first_failed_gate"])
    return 0 if all_pass else 2


if __name__ == "__main__":
    sys.exit(main())
