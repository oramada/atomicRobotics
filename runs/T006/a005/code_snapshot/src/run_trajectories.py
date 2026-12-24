"""Layer 2: run frozen Layer 2 trajectories (3 halved dt grids per case) and gates.

Refuses to run unless Layer 1 summary exists with all_pass=True. Writes all outputs
exclusively ('x' create mode) inside data/. Never relaxes a frozen threshold.
"""
import sys
sys.dont_write_bytecode = True

import csv
import io
import math
import os
import numpy as np

from common_paths import attempt_root, add_author_imports, load_json, write_json_x, write_text_x
from dg_solver import integrate_case, make_runtime_case, node_quantities

add_author_imports()
from atomlab.material import internal as author_internal  # noqa: E402


def read_csv_rows(path):
    with open(path, "r", encoding="ascii", newline="") as fh:
        return list(csv.DictReader(fh))


def write_csv_x(rel, fields, rows):
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=fields, lineterminator="\n")
    w.writeheader()
    for r in rows:
        clean = {}
        for f in fields:
            v = r.get(f, "")
            if isinstance(v, bool):
                clean[f] = "True" if v else "False"
            elif v is None:
                clean[f] = ""
            else:
                clean[f] = v
        w.writerow(clean)
    write_text_x(rel, buf.getvalue())


def fval(row, key):
    return float(row[key])


def classify_failure(gate_name, run_info=None):
    if gate_name == "run_completed":
        fr = (run_info or {}).get("failure_reason") or "incomplete"
        return "hard_fault_or_nonlinear_failure: " + str(fr)
    if gate_name in ("newton_scaled_resid_max", "newton_iters_max"):
        return "nonlinear_solver_accuracy"
    if gate_name in ("norm_energy_identity_rel", "manuscript_1e3_energy_check",
                     "max_abs_R_disc_sub", "max_pairing_resid_abs"):
        return "discrete_energy_or_pairing_residual"
    if gate_name in ("momentum_drift_rel", "angular_drift_rel"):
        return "momentum_or_angular_conservation"
    if gate_name in ("z_abs_max", "min_d_min", "undriven_energy_increase_max"):
        return "state_domain_or_undriven_energy_guard"
    if gate_name in ("k_omega_max", "k_lambda_max", "pred_rel_motion_max_m", "actual_rel_motion_max_m"):
        return "manuscript_local_time_grid_screen"
    if gate_name.startswith("case:"):
        return "case_specific_physical_behavior"
    if gate_name.startswith("author_"):
        return "author_kernel_vs_diagnostic_step_crosscheck"
    if gate_name.startswith("conv_") or gate_name.startswith("free_exact_"):
        return "trajectory_step_or_exact_solution_convergence"
    return "ledger_or_harness_consistency"


def main():
    root = attempt_root()
    pr = load_json("params/t006_params.json")
    cases_doc = load_json("params/cases.json")
    cases = {c["id"]: c for c in cases_doc["cases"]}
    expected_ids = ["free", "cons_ctrl", "norm_app", "tan_spin", "enter", "exit", "drive_far", "drive_near"]
    assert set(cases.keys()) == set(expected_ids), "case ids mismatch frozen expectations"
    assert len(cases_doc["cases"]) == 8

    l1_path = root / "data" / "layer1_summary.json"
    if not l1_path.is_file():
        print("REFUSE to run trajectories: Layer 1 summary missing")
        return 4
    l1_sum = load_json("data/layer1_summary.json")
    if not l1_sum.get("all_pass", False):
        print("STOP per frozen rule: Layer 1 did not pass; no trajectory run")
        write_json_x("data/summary.json", dict(all_pass=False, stopped_before_trajectories=True,
                                              reason="layer1_failed"))
        return 4

    p = pr["physics"]
    settings = pr["solver"]
    tg = pr["gates"]["trajectory"]
    cg = pr["gates"]["convergence"]
    csg = pr["gates"]["case_specific"]
    h = p["h"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    m = p["rho"] * vol
    inertia = 0.4 * m * h * h

    traj_dir = root / "data" / "trajectories"
    traj_dir.mkdir(parents=True, exist_ok=False)

    # exact run order from t006_params.json run_order
    run_entries = []
    for entry in pr["run_order"]:
        if entry.startswith("trajectory_"):
            # format trajectory_<case_id>_dt_<k>
            rest = entry[len("trajectory_"):]
            cid, dtag = rest.rsplit("_dt_", 1)
            assert cid in cases, f"unknown case id in run_order: {cid}"
            dt_idx = int(dtag)
            assert dt_idx in (1, 2, 3)
            run_entries.append((entry, cid, dt_idx - 1, cases[cid]["dt_nom_list"][dt_idx - 1]))
    assert len(run_entries) == 24, f"expected 24 trajectory runs, got {len(run_entries)}"

    all_run_core = {}
    run_gate_rows = []
    event_rows = []
    subdiv_rows = []
    per_run_tables = {}
    global_first_failure = None

    def record_gate(case_id, dt_nom, run_key, gate_name, value, limit_str, comparator, passed, run_info=None):
        nonlocal global_first_failure
        run_gate_rows.append(dict(case_id=case_id, dt_nom=repr(dt_nom), run_key=run_key,
                                  gate_name=gate_name, value=repr(float(value)) if value is not None else "",
                                  limit=limit_str, comparator=comparator, passed=bool(passed)))
        if not passed and global_first_failure is None:
            global_first_failure = dict(where=run_key, gate_name=gate_name, value=value,
                                        limit=limit_str,
                                        classification=classify_failure(gate_name, run_info))

    for run_key, cid, dt_idx, dt_nom in run_entries:
        case = cases[cid]
        rcase = make_runtime_case(case, dt_nom)
        prefix = f"data/trajectories/{cid}_dt{dt_idx + 1}"
        out_prefix = str(root / prefix)
        print(f"START {run_key} dt_nom={dt_nom}", flush=True)
        summ = integrate_case(rcase, dt_nom, p, settings, out_prefix)
        nom_states = summ["nom_end_states"]
        core = {k: v for k, v in summ.items() if k != "nom_end_states"}
        write_json_x(prefix + "_summary_core.json", core)
        all_run_core[run_key] = core

        # Save nominal end states raw CSV (for convergence without interpolation)
        ns_fields = ["nom_idx", "t", "x0_0", "x0_1", "x0_2", "x1_0", "x1_1", "x1_2",
                     "v0_0", "v0_1", "v0_2", "v1_0", "v1_1", "v1_2",
                     "w0_0", "w0_1", "w0_2", "w1_0", "w1_1", "w1_2", "z0", "z1",
                     "E_tot", "Px", "Py", "Pz", "Lx", "Ly", "Lz"]
        ns_rows = []
        for ni, (t_node, st_n) in enumerate(nom_states):
            nq = node_quantities(st_n["x"][0], st_n["x"][1], st_n["v"][0], st_n["v"][1],
                                 st_n["w"][0], st_n["w"][1], st_n["z"][0], st_n["z"][1], case["c"], p)
            row = dict(nom_idx=ni, t=repr(float(t_node)))
            for pi in range(2):
                for k2 in range(3):
                    row[f"x{pi}_{k2}"] = repr(float(st_n["x"][pi][k2]))
                    row[f"v{pi}_{k2}"] = repr(float(st_n["v"][pi][k2]))
                    row[f"w{pi}_{k2}"] = repr(float(st_n["w"][pi][k2]))
                row[f"z{pi}"] = repr(float(st_n["z"][pi]))
            row.update(E_tot=repr(nq["e_tot"]), Px=repr(float(nq["P"][0])), Py=repr(float(nq["P"][1])),
                       Pz=repr(float(nq["P"][2])), Lx=repr(float(nq["L_tot"][0])),
                       Ly=repr(float(nq["L_tot"][1])), Lz=repr(float(nq["L_tot"][2])))
            ns_rows.append(row)
        write_csv_x(prefix + "_nominal_states.csv", ns_fields, ns_rows)

        # Read raw CSVs back from disk for independent gate computation
        sub_rows = read_csv_rows(prefix + "_substeps.csv")
        tr_rows = read_csv_rows(prefix + "_trajectory.csv")
        nm_rows = read_csv_rows(prefix + "_nominal_steps.csv")

        # continuity and nonnegativity from raw substep table
        time_gap_max = 0.0
        min_d_all = core["min_d_nodes"]
        node_z_max = 0.0
        max_e_above_init = 0.0
        e0_node = fval(tr_rows[0], "E_tot")
        p0 = np.array([fval(tr_rows[0], k2) for k2 in ("Px", "Py", "Pz")])
        l0 = np.array([fval(tr_rows[0], k2) for k2 in ("Lx", "Ly", "Lz")])
        max_p_drift_nodes = 0.0
        max_l_drift_nodes = 0.0
        max_q_node = -1.0
        min_q_all = 1e9
        max_w0_diff = 0.0
        w0_init = [[fval(tr_rows[0], f"w{pi}_{k2}") for k2 in range(3)] for pi in range(2)]
        max_w_norm_all = 0.0
        d_ct_from_formula_max_err = 0.0
        d_cn_from_formula_max_err = 0.0
        ledger_csv_max_err = 0.0
        nonneg_ok = True
        proj_zero_ok = True

        cn_coeff = 0.5 * h * h * math.sqrt(p["rho"] * p["K"])
        for j, sr in enumerate(sub_rows):
            k_s = fval(sr, "k")
            q_s = fval(sr, "q_stage")
            wn_s = fval(sr, "wn_stage")
            wt_s = fval(sr, "wt_norm_stage")
            # independent formula recomputation of D_c components
            # normal load n_load from q_stage via solver formula (pure scalar here)
            qv = q_s
            if qv < 1.0:
                comp = 1.0 / qv - 1.0
                ap = -comp / (qv * qv)
            else:
                ap = 0.0
            # recover s from stage d and q: s = d_stage / q_stage
            d_st = fval(sr, "d_stage")
            s_st = d_st / q_s
            n_load = p["K"] * h ** 3 * (-ap) / s_st
            mu = p["mu"]
            eps = p["epsilon"]
            diss_fac = 1.0 if case["dissipation_enabled"] else 0.0
            dcn_expect = diss_fac * k_s * cn_coeff * (max(0.0, -wn_s) ** 2) * (1.0 if qv < 1.0 else 0.0)
            dct_expect = diss_fac * k_s * mu * n_load * wt_s * wt_s / math.sqrt(wt_s * wt_s + eps * eps)
            d_cn_from_formula_max_err = max(d_cn_from_formula_max_err, abs(dcn_expect - fval(sr, "D_contact_n")))
            d_ct_from_formula_max_err = max(d_ct_from_formula_max_err, abs(dct_expect - fval(sr, "D_contact_t")))

            r_led = (fval(sr, "E_post") - fval(sr, "E_pre")) - (
                fval(sr, "W_drive") - fval(sr, "D_resp") - fval(sr, "D_contact_n") - fval(sr, "D_contact_t"))
            ledger_csv_max_err = max(ledger_csv_max_err, abs(r_led))
            if fval(sr, "D_resp") < 0.0 or fval(sr, "D_contact_n") < 0.0 or fval(sr, "D_contact_t") < 0.0:
                nonneg_ok = False
            if fval(sr, "P_proj") != 0.0:
                proj_zero_ok = False
            for dk in ("d_pre", "d_stage", "d_post"):
                min_d_all = min(min_d_all, fval(sr, dk))
            min_q_all = min(min_q_all, fval(sr, "q_pre"), q_s, fval(sr, "q_post"))

            tr = tr_rows[j + 1]
            t_s_end = fval(sr, "t_end")
            t_tr = fval(tr, "t")
            time_gap_max = max(time_gap_max, abs(t_s_end - t_tr))
            if j + 1 < len(sub_rows):
                time_gap_max = max(time_gap_max, abs(t_s_end - fval(sub_rows[j + 1], "t_start")))
            for pi in range(2):
                x_i = np.array([fval(tr, f"x{pi}_{k2}") for k2 in range(3)])
                v_i = np.array([fval(tr, f"v{pi}_{k2}") for k2 in range(3)])
                w_i = np.array([fval(tr, f"w{pi}_{k2}") for k2 in range(3)])
                node_z_max = max(node_z_max, abs(fval(tr, f"z{pi}")))
                max_w0_diff = max(max_w0_diff, float(np.linalg.norm(w_i - np.array(w0_init[pi]))))
                max_w_norm_all = max(max_w_norm_all, float(np.linalg.norm(w_i)))
            P_now = np.array([fval(tr, k2) for k2 in ("Px", "Py", "Pz")])
            L_now = np.array([fval(tr, k2) for k2 in ("Lx", "Ly", "Lz")])
            max_p_drift_nodes = max(max_p_drift_nodes, float(np.linalg.norm(P_now - p0)))
            max_l_drift_nodes = max(max_l_drift_nodes, float(np.linalg.norm(L_now - l0)))
            max_e_above_init = max(max_e_above_init, fval(tr, "E_tot") - e0_node)

        min_q_all = min(min_q_all, fval(tr_rows[0], "q"))

        # Reference scales fixed from initial state only
        p_ref_scale = max(float(np.linalg.norm(p0)), 2.0 * m * tg["momentum_ref_v_floor"])
        l_ref_scale = max(float(np.linalg.norm(l0)),
                          2.0 * inertia * tg["angular_ref_w_floor"] + m * tg["momentum_ref_v_floor"] * case["initial_d"])
        p_drift_rel = max_p_drift_nodes / p_ref_scale
        l_drift_rel = max_l_drift_nodes / l_ref_scale
        work_denom = 1.0 + core["total_abs_work"]
        norm_e_rel = max(abs(core["R_disc_sum_substeps"]), abs(core["ledger_identity_gap"])) / work_denom
        pairing_max = max(core["max_dg_work_pair_resid"], core["max_damp_power_resid"], core["max_dw_work_err"])

        # Author cross-checks at stage and post nodes (using author material.internal read-only)
        auth_stage_loss_max_err = 0.0
        auth_stage_loss_over = 0
        auth_node_eng_max_err = 0.0
        auth_call_failures = 0
        c_np = np.array(case["c"], float)
        gam_np = np.array(case["gamma"], float)
        for j, sr in enumerate(sub_rows):
            tr_pre = tr_rows[j]
            tr_post = tr_rows[j + 1]
            try:
                xb = np.array([[0.5 * (fval(tr_pre, f"x{pi}_{k2}") + fval(tr_post, f"x{pi}_{k2}"))
                                for k2 in range(3)] for pi in range(2)])
                vb_arr = np.array([[0.5 * (fval(tr_pre, f"v{pi}_{k2}") + fval(tr_post, f"v{pi}_{k2}"))
                                   for k2 in range(3)] for pi in range(2)])
                wb_arr = np.array([[0.5 * (fval(tr_pre, f"w{pi}_{k2}") + fval(tr_post, f"w{pi}_{k2}"))
                                   for k2 in range(3)] for pi in range(2)])
                zb_arr = np.array([0.5 * (fval(tr_pre, f"z{pi}") + fval(tr_post, f"z{pi}")) for pi in range(2)])
                u_st = fval(sr, "u_stage")
                if case["dissipation_enabled"]:
                    out_s = author_internal(xb, vb_arr, wb_arr, zb_arr, c_np, u_st, gam_np, p)
                    loss_auth = float(out_s["loss"])
                    dc_ledger_pow = (fval(sr, "D_contact_n") + fval(sr, "D_contact_t")) / fval(sr, "k")
                    le = abs(loss_auth - dc_ledger_pow)
                    auth_stage_loss_max_err = max(auth_stage_loss_max_err, le)
                    if le > tg["author_stage_loss_abs"] + tg["author_stage_loss_rel"] * abs(loss_auth):
                        auth_stage_loss_over += 1
                xp = np.array([[fval(tr_post, f"x{pi}_{k2}") for k2 in range(3)] for pi in range(2)])
                vp = np.array([[fval(tr_post, f"v{pi}_{k2}") for k2 in range(3)] for pi in range(2)])
                wp = np.array([[fval(tr_post, f"w{pi}_{k2}") for k2 in range(3)] for pi in range(2)])
                zp = np.array([fval(tr_post, f"z{pi}") for pi in range(2)])
                out_p = author_internal(xp, vp, wp, zp, c_np, u_st, gam_np, p)
                eng_ledger = fval(sr, "W_post") + fval(sr, "Upair_post")
                auth_node_eng_max_err = max(auth_node_eng_max_err, abs(float(out_p["energy"]) - eng_ledger))
            except Exception:
                auth_call_failures += 1

        # Auxiliary continuous quadrature on nominal nodes (NOT a gate)
        quad_dE_minus_int = None
        quad_note = "composite trapezoid on nominal nodes of author continuous (power - D_resp - loss); auxiliary only"
        if core["status"] == "COMPLETED" and case["dissipation_enabled"]:
            try:
                f_vals = []
                for t_n, st_n in nom_states:
                    xn = np.array(st_n["x"], float)
                    vn = np.array(st_n["v"], float)
                    wn_arr = np.array(st_n["w"], float)
                    zn = np.array(st_n["z"], float)
                    un = case_u_eval(case, float(t_n))
                    on = author_internal(xn, vn, wn_arr, zn, c_np, un, gam_np, p)
                    r_vec = on["rate"]
                    d_resp_c = sum(vol * case["c"][i][2] * float(r_vec[i]) ** 2 for i in range(2))
                    p_dot_r = float(on["power"])
                    d_tot_c = float(on["loss"])
                    f_vals.append(p_dot_r - d_resp_c - d_tot_c)
                integ = 0.0
                for i2 in range(len(nom_states) - 1):
                    dt_i = float(nom_states[i2 + 1][0]) - float(nom_states[i2][0])
                    integ += 0.5 * dt_i * (f_vals[i2] + f_vals[i2 + 1])
                quad_dE_minus_int = core["delta_E_endpoints"] - integ
            except Exception as exc:
                quad_note = "auxiliary quadrature skipped: " + str(exc)[:120]

        # Common trajectory gates
        status_ok = (core["status"] == "COMPLETED" and core["n_nominal_completed"] == core["n_nominal_planned"]
                     and abs(core["t_reached"] - case["T"]) <= 1e-11)
        record_gate(cid, dt_nom, run_key, "run_completed", 1.0 if status_ok else 0.0, "1", "==", status_ok, core)
        record_gate(cid, dt_nom, run_key, "newton_scaled_resid_max", core["max_newton_scaled_resid"],
                    tg["newton_scaled_resid_max"], "<=", core["max_newton_scaled_resid"] <= tg["newton_scaled_resid_max"])
        record_gate(cid, dt_nom, run_key, "newton_iters_max", core["max_newton_iters_used"],
                    settings["newton_max_iter"], "<=", core["max_newton_iters_used"] <= settings["newton_max_iter"])
        record_gate(cid, dt_nom, run_key, "norm_energy_identity_rel", norm_e_rel,
                    tg["norm_energy_identity_rel_max"], "<=", norm_e_rel <= tg["norm_energy_identity_rel_max"])
        record_gate(cid, dt_nom, run_key, "manuscript_1e3_energy_check", norm_e_rel, 1e-3, "<=",
                    norm_e_rel <= 1e-3)
        record_gate(cid, dt_nom, run_key, "max_abs_R_disc_sub", core["max_abs_R_disc_sub"],
                    tg["max_abs_R_disc_sub"], "<=", core["max_abs_R_disc_sub"] <= tg["max_abs_R_disc_sub"])
        record_gate(cid, dt_nom, run_key, "max_pairing_resid_abs", pairing_max,
                    tg["max_pairing_resid_abs"], "<=", pairing_max <= tg["max_pairing_resid_abs"])
        record_gate(cid, dt_nom, run_key, "momentum_drift_rel", p_drift_rel,
                    tg["momentum_drift_rel_max"], "<=", p_drift_rel <= tg["momentum_drift_rel_max"])
        record_gate(cid, dt_nom, run_key, "angular_drift_rel", l_drift_rel,
                    tg["angular_drift_rel_max"], "<=", l_drift_rel <= tg["angular_drift_rel_max"])
        z_max_all = max(core["z_abs_max"], node_z_max)
        record_gate(cid, dt_nom, run_key, "z_abs_max", z_max_all,
                    tg["z_abs_max_main"], "<=", z_max_all <= tg["z_abs_max_main"])
        record_gate(cid, dt_nom, run_key, "min_d_min", min_d_all,
                    tg["min_d_required"], ">=", min_d_all >= tg["min_d_required"])
        record_gate(cid, dt_nom, run_key, "core_fault_min_d_guard", min_d_all,
                    tg["core_fault_min_d"], ">=", min_d_all >= tg["core_fault_min_d"])
        record_gate(cid, dt_nom, run_key, "k_omega_max", core["max_k_omega"],
                    tg["k_omega_max"], "<=", core["max_k_omega"] <= tg["k_omega_max"])
        record_gate(cid, dt_nom, run_key, "k_lambda_max", core["max_k_lambda"],
                    tg["k_lambda_max"], "<=", core["max_k_lambda"] <= tg["k_lambda_max"])
        record_gate(cid, dt_nom, run_key, "pred_rel_motion_max_m", core["max_pred_rel_motion"],
                    tg["pred_rel_motion_max_m"], "<=", core["max_pred_rel_motion"] <= tg["pred_rel_motion_max_m"])
        record_gate(cid, dt_nom, run_key, "actual_rel_motion_max_m", core["max_actual_rel_motion"],
                    tg["actual_rel_motion_max_m"], "<=", core["max_actual_rel_motion"] <= tg["actual_rel_motion_max_m"])
        record_gate(cid, dt_nom, run_key, "dissipation_nonneg_and_zero_proj", 0.0 if (nonneg_ok and proj_zero_ok) else 1.0,
                    "0", "==", nonneg_ok and proj_zero_ok)
        ledger_csv_tol = 1e-14
        record_gate(cid, dt_nom, run_key, "raw_csv_ledger_and_boundary_consistency", max(ledger_csv_max_err, time_gap_max),
                    ledger_csv_tol, "<=", max(ledger_csv_max_err, time_gap_max) <= ledger_csv_tol)
        record_gate(cid, dt_nom, run_key, "substep_dc_independent_formula_err",
                    max(d_cn_from_formula_max_err, d_ct_from_formula_max_err), 1e-20, "<=",
                    max(d_cn_from_formula_max_err, d_ct_from_formula_max_err) <= 1e-20)
        auth_ok = (auth_call_failures == 0 and auth_stage_loss_over == 0
                   and auth_node_eng_max_err <= tg["author_node_energy_abs"])
        record_gate(cid, dt_nom, run_key, "author_stage_loss_and_node_energy_crosscheck",
                    max(auth_stage_loss_max_err, auth_node_eng_max_err, float(auth_call_failures)),
                    "author loss per-call tol; node E abs tol; failures=0", "custom", auth_ok)

        if case["u_max_abs_bound"] == 0.0:
            record_gate(cid, dt_nom, run_key, "undriven_energy_increase_max", max_e_above_init,
                        tg["no_drive_energy_increase_abs"], "<=", max_e_above_init <= tg["no_drive_energy_increase_abs"])

        # Event checks and case-specific physical gates (evaluated on completed runs or fail cleanly)
        ltg = csg[cid]
        if cid in ("enter", "exit"):
            slack = ltg.get("bracket_width_rel_slack", 1.000001)
            k_min_nom = dt_nom / (2 ** settings["event_max_depth"])
            bw_over = sum(1 for e in core["cross_q1_events"] if float(e["bracket_width"]) > k_min_nom * slack)
            record_gate(cid, dt_nom, run_key, "case:q1_bracket_width_max_over", bw_over, 0, "==", bw_over == 0)
            trans_rows = [r for r in nm_rows if (r["contact_pre_nom"] != r["contact_post_nom"])]
            cov_ok = True
            for r in trans_rows:
                ni = int(r["nominal_index"])
                if not any(ev["nominal_index"] == ni for ev in core["cross_q1_events"]):
                    cov_ok = False
            record_gate(cid, dt_nom, run_key, "case:q1_nominal_transitions_all_bracketed",
                        1.0 if cov_ok else 0.0, 1.0, "==", cov_ok)

        if cid == "free":
            up_max = max(abs(fval(r, "U_pair")) for r in tr_rows)
            dc_max = max(fval(sr, "D_contact_total") for sr in sub_rows) if sub_rows else 0.0
            wd_max = max(abs(fval(sr, "W_drive")) for sr in sub_rows) if sub_rows else 0.0
            record_gate(cid, dt_nom, run_key, "case:u_pair_abs_max", up_max, ltg["u_pair_abs_max"], "<=", up_max <= ltg["u_pair_abs_max"])
            record_gate(cid, dt_nom, run_key, "case:d_contact_total_max", dc_max, ltg["d_contact_total_max"], "<=", dc_max <= ltg["d_contact_total_max"])
            record_gate(cid, dt_nom, run_key, "case:w_drive_abs_max", wd_max, ltg["w_drive_abs_max"], "<=", wd_max <= ltg["w_drive_abs_max"])
        elif cid == "cons_ctrl":
            qmin_gate = core["q_min_nodes"] < ltg["q_min_strict_below"] if status_ok else False
            record_gate(cid, dt_nom, run_key, "case:q_min_strict_below", core["q_min_nodes"],
                        ltg["q_min_strict_below"], "<", qmin_gate)
            record_gate(cid, dt_nom, run_key, "case:spin_change_max_abs", max_w0_diff,
                        ltg["spin_change_max_abs"], "<", max_w0_diff < ltg["spin_change_max_abs"])
            dct_tot = sum(fval(sr, "D_contact_total") for sr in sub_rows)
            record_gate(cid, dt_nom, run_key, "case:d_contact_total_zero", dct_tot, 0.0, "==", dct_tot == 0.0)
        elif cid == "norm_app":
            q_drop = case["initial_q"] - core["q_min_nodes"]
            record_gate(cid, dt_nom, run_key, "case:q_min_drop", q_drop, ltg["q_min_drop_at_least"], ">=", q_drop >= ltg["q_min_drop_at_least"])
            dcn_tot = sum(fval(sr, "D_contact_n") for sr in sub_rows)
            dct_tot = sum(fval(sr, "D_contact_t") for sr in sub_rows)
            record_gate(cid, dt_nom, run_key, "case:d_contact_n_sum", dcn_tot, ltg["d_contact_n_min"], ">", dcn_tot > ltg["d_contact_n_min"])
            record_gate(cid, dt_nom, run_key, "case:d_contact_t_sum", dct_tot, ltg["d_contact_t_max"], "<=", dct_tot <= ltg["d_contact_t_max"])
            record_gate(cid, dt_nom, run_key, "case:spin_abs_max", max_w_norm_all, ltg["spin_abs_max"], "<", max_w_norm_all < ltg["spin_abs_max"])
        elif cid == "tan_spin":
            dcn_tot = sum(fval(sr, "D_contact_n") for sr in sub_rows)
            dct_tot = sum(fval(sr, "D_contact_t") for sr in sub_rows)
            record_gate(cid, dt_nom, run_key, "case:d_contact_t_sum", dct_tot, ltg["d_contact_t_min"], ">", dct_tot > ltg["d_contact_t_min"])
            record_gate(cid, dt_nom, run_key, "case:d_contact_n_sum", dcn_tot, ltg["d_contact_n_min"], ">", dcn_tot > ltg["d_contact_n_min"])
            record_gate(cid, dt_nom, run_key, "case:spin_change_max_norm", max_w0_diff, ltg["spin_change_min_norm"], ">", max_w0_diff > ltg["spin_change_min_norm"])
        elif cid == "enter":
            record_gate(cid, dt_nom, run_key, "case:q_min_strict_below", core["q_min_nodes"],
                        ltg["q_min_strict_below"], "<", core["q_min_nodes"] < ltg["q_min_strict_below"])
            record_gate(cid, dt_nom, run_key, "case:n_cross_q1_down", core["n_cross_q1_down"],
                        ltg["min_cross_q1_down"], ">=", core["n_cross_q1_down"] >= ltg["min_cross_q1_down"])
            cd_down = sum(1 for e in core["cross_cutoff_events"] if e["direction"] == "down")
            record_gate(cid, dt_nom, run_key, "case:n_cross_cutoff_down", cd_down,
                        ltg["min_cross_cutoff_down"], ">=", cd_down >= ltg["min_cross_cutoff_down"])
        elif cid == "exit":
            record_gate(cid, dt_nom, run_key, "case:q_max_strict_above", core["q_max_nodes"],
                        ltg["q_max_strict_above"], ">", core["q_max_nodes"] > ltg["q_max_strict_above"])
            record_gate(cid, dt_nom, run_key, "case:n_cross_q1_up", core["n_cross_q1_up"],
                        ltg["min_cross_q1_up"], ">=", core["n_cross_q1_up"] >= ltg["min_cross_q1_up"])
            n_coh = sum(1 for sr in sub_rows if 1.0 < fval(sr, "q_stage") < 1.0 + p["delta"])
            record_gate(cid, dt_nom, run_key, "case:cohesive_stage_substeps", n_coh,
                        ltg["cohesive_stage_substeps_min"], ">=", n_coh >= ltg["cohesive_stage_substeps_min"])
            dct_tot = sum(fval(sr, "D_contact_t") for sr in sub_rows)
            record_gate(cid, dt_nom, run_key, "case:d_contact_t_sum", dct_tot, ltg["d_contact_t_min"], ">", dct_tot > ltg["d_contact_t_min"])
        elif cid == "drive_far":
            w_pos = sum(fval(sr, "W_drive") for sr in sub_rows if fval(sr, "W_drive") > 0.0)
            w_neg = sum(fval(sr, "W_drive") for sr in sub_rows if fval(sr, "W_drive") < 0.0)
            record_gate(cid, dt_nom, run_key, "case:w_drive_pos_sum", w_pos, ltg["w_drive_pos_sum_min"], ">", w_pos > ltg["w_drive_pos_sum_min"])
            record_gate(cid, dt_nom, run_key, "case:w_drive_neg_sum", w_neg, ltg["w_drive_neg_sum_max"], "<", w_neg < ltg["w_drive_neg_sum_max"])
        elif cid == "drive_near":
            wd_tot = sum(fval(sr, "W_drive") for sr in sub_rows)
            record_gate(cid, dt_nom, run_key, "case:w_drive_total", wd_tot, ltg["w_drive_total_min"], ">", wd_tot > ltg["w_drive_total_min"])

        # Events and subdivision summary tables (with full pre/post state on crossing substep)
        for kind_label, ev_list, thr in (("q1_contact", core["cross_q1_events"], 1.0),
                                        ("cohesive_cutoff", core["cross_cutoff_events"], 1.0 + p["delta"])):
            for ev in ev_list:
                t_l_val = float(ev["t_left"])
                matches = [r for r in sub_rows if int(r["is_min_bracket"]) == 1
                           and int(r["nominal_index"]) == int(ev["nominal_index"])
                           and abs(fval(r, "t_start") - t_l_val) < 1e-14]
                ev_row = dict(run_key=run_key, case_id=cid, dt_nom=repr(dt_nom), event_kind=kind_label,
                              threshold=repr(thr), nominal_index=ev["nominal_index"],
                              t_left=ev["t_left"], t_right=ev["t_right"], t_est=ev["t_est"],
                              bracket_width=ev["bracket_width"], q_pre=ev["q_pre"], q_stage=ev["q_stage"],
                              q_post=ev["q_post"], direction=ev["direction"],
                              n_substeps_in_nominal=ev["n_substeps_in_nominal"],
                              n_splits_in_nominal=ev["n_splits_in_nominal"],
                              termination_reason=ev["termination_reason"])
                if matches:
                    srow = matches[0]
                    sidx = int(srow["sub_index"])
                    tr_pre_row, tr_post_row = tr_rows[sidx - 1], tr_rows[sidx]
                    ev_row["sub_index"] = sidx
                    for st_tag, trr in (("pre", tr_pre_row), ("post", tr_post_row)):
                        for pi in range(2):
                            for k2 in range(3):
                                ev_row[f"{st_tag}_x{pi}_{k2}"] = trr[f"x{pi}_{k2}"]
                                ev_row[f"{st_tag}_v{pi}_{k2}"] = trr[f"v{pi}_{k2}"]
                                ev_row[f"{st_tag}_w{pi}_{k2}"] = trr[f"w{pi}_{k2}"]
                            ev_row[f"{st_tag}_z{pi}"] = trr[f"z{pi}"]
                else:
                    ev_row["sub_index"] = ""
                event_rows.append(ev_row)

        n_split_nom_intervals = sum(1 for r in nm_rows if int(r["n_splits"]) > 0)
        subdiv_rows.append(dict(run_key=run_key, case_id=cid, dt_nom=repr(dt_nom), status=core["status"],
                                n_nominal_planned=core["n_nominal_planned"],
                                n_nominal_completed=core["n_nominal_completed"],
                                n_nominal_intervals_with_splits=n_split_nom_intervals,
                                n_splits_total=core["n_splits"], n_substeps_total=core["n_substeps"],
                                n_min_bracket_total=core["n_min_bracket_total"],
                                min_k_used=repr(min([fval(sr, "k") for sr in sub_rows]) if sub_rows else 0.0),
                                max_depth_used=max([int(r["max_depth_used"]) for r in nm_rows]) if nm_rows else 0))

        # Supporting metrics on run record
        core["metrics"] = dict(
            norm_e_resid_rel=norm_e_rel, work_denom=work_denom,
            manuscript_1e3_energy_pass=(norm_e_rel <= 1e-3),
            p_drift_abs_max=max_p_drift_nodes, p_ref_scale=p_ref_scale, p_drift_rel=p_drift_rel,
            l_drift_abs_max=max_l_drift_nodes, l_ref_scale=l_ref_scale, l_drift_rel=l_drift_rel,
            max_e_above_init=max_e_above_init, node_z_abs_max=node_z_max, min_q_all=min_q_all,
            min_d_all_sources=min_d_all, pairing_max=pairing_max,
            author_stage_loss_max_err=auth_stage_loss_max_err, author_stage_loss_over=auth_stage_loss_over,
            author_node_eng_max_err=auth_node_eng_max_err, author_call_failures=auth_call_failures,
            quad_dE_minus_int_aux=quad_dE_minus_int, quad_note=quad_note,
            u_pair_abs_max=max(abs(fval(r, "U_pair")) for r in tr_rows),
            w_drive_pos_sum=sum(fval(sr, "W_drive") for sr in sub_rows if fval(sr, "W_drive") > 0.0),
            w_drive_neg_sum=sum(fval(sr, "W_drive") for sr in sub_rows if fval(sr, "W_drive") < 0.0),
            n_substeps_with_tangential_stage_gt_1_below_cutoff=sum(1 for sr in sub_rows if 1.0 < fval(sr, "q_stage") < 1.0 + p["delta"]),
        )
        per_run_tables[run_key] = dict(sub_rows_count=len(sub_rows))
        # summary_core.json was already written early with exclusive x for crash safety;
        # enriched derived metrics go into a separate file and into run_summaries.json.
        write_json_x(prefix + "_metrics.json", core["metrics"])
        print(f"DONE {run_key} status={core['status']} sub={core['n_substeps']} normErel={norm_e_rel:.3e} pRel={p_drift_rel:.2e}", flush=True)

    # Convergence analysis on common coarse-grid nominal nodes (from saved nominal CSVs)
    convergence_rows = []
    conv_first_fail = global_first_failure
    for cid in expected_ids:
        case = cases[cid]
        dt1, dt2, dt3 = case["dt_nom_list"]
        n_coarse = int(round(case["T"] / dt1))
        facs = case["dt_factors"]
        assert facs == [1, 2, 4]
        tables = {}
        ok_tables = True
        for k_idx, fac in enumerate(facs):
            run_key = f"trajectory_{cid}_dt_{k_idx + 1}"
            rpath = root / "data" / "trajectories" / f"{cid}_dt{k_idx + 1}_nominal_states.csv"
            ns = read_csv_rows(str(rpath))
            by_nom = {int(r["nom_idx"]): r for r in ns}
            arr = []
            for n in range(n_coarse + 1):
                idx = n * fac
                if idx not in by_nom:
                    ok_tables = False
                    arr.append(None)
                else:
                    arr.append(by_nom[idx])
            tables[k_idx] = arr

        def diff_metrics(a_tab, b_tab):
            if not ok_tables:
                return (1e9, 1e9, 1e9)
            sq_x, sq_z, sq_v = [], [], []
            for n in range(n_coarse + 1):
                ra, rb = a_tab[n], b_tab[n]
                if ra is None or rb is None:
                    return (1e9, 1e9, 1e9)
                t_diff = abs(fval(ra, "t") - fval(rb, "t"))
                if t_diff > 1e-11:
                    return (1e9, 1e9, 1e9)
                for k2 in range(3):
                    sq_x.append((fval(ra, f"x0_{k2}") - fval(rb, f"x0_{k2}")) ** 2)
                    sq_x.append((fval(ra, f"x1_{k2}") - fval(rb, f"x1_{k2}")) ** 2)
                    sq_v.append((fval(ra, f"v0_{k2}") - fval(rb, f"v0_{k2}")) ** 2)
                    sq_v.append((fval(ra, f"v1_{k2}") - fval(rb, f"v1_{k2}")) ** 2)
                sq_z.append((fval(ra, "z0") - fval(rb, "z0")) ** 2)
                sq_z.append((fval(ra, "z1") - fval(rb, "z1")) ** 2)
            nx = float(n_coarse + 1)
            return (math.sqrt(sum(sq_x) / (6.0 * nx)), math.sqrt(sum(sq_z) / (2.0 * nx)),
                    math.sqrt(sum(sq_v) / (6.0 * nx)))

        dpos_cm, dz_cm, dv_cm = diff_metrics(tables[0], tables[1])
        dpos_mf, dz_mf, dv_mf = diff_metrics(tables[1], tables[2])
        pos_ok = (dpos_cm <= cg["pos_floor"]) or (dpos_mf < dpos_cm)
        z_ok = (dz_cm <= cg["z_floor"]) or (dz_mf < dz_cm)
        vel_ok_diag = (dv_cm <= cg["vel_floor"]) or (dv_mf < dv_cm)
        p_pos = math.log2(dpos_cm / dpos_mf) if dpos_cm > cg["pos_floor"] and dpos_mf > 0.0 else None
        p_z = math.log2(dz_cm / dz_mf) if dz_cm > cg["z_floor"] and dz_mf > 0.0 else None
        p_v = math.log2(dv_cm / dv_mf) if dv_cm > cg["vel_floor"] and dv_mf > 0.0 else None

        fe_pos = fe_v = fe_spin = fe_z = None
        free_ok = True
        if cid == "free":
            fine_all = read_csv_rows(str(root / "data" / "trajectories" / f"{cid}_dt3_nominal_states.csv"))
            max_pe = max_ve = max_we = max_ze = 0.0
            st0 = case["initial_state"]
            for r in fine_all:
                t_n = fval(r, "t")
                for pi in range(2):
                    for k2 in range(3):
                        x_ex = st0["x"][pi][k2] + t_n * st0["v"][pi][k2]
                        max_pe = max(max_pe, abs(fval(r, f"x{pi}_{k2}") - x_ex))
                        max_ve = max(max_ve, abs(fval(r, f"v{pi}_{k2}") - st0["v"][pi][k2]))
                        max_we = max(max_we, abs(fval(r, f"w{pi}_{k2}") - st0["w"][pi][k2]))
                    rate_l = case["c"][pi][3] / case["c"][pi][2]
                    z_ex = st0["z"][pi] * math.exp(-rate_l * t_n)
                    max_ze = max(max_ze, abs(fval(r, f"z{pi}") - z_ex))
            fe_pos, fe_v, fe_spin, fe_z = max_pe, max_ve, max_we, max_ze
            free_ok = (free_ok and max_pe <= cg["free_exact_pos_max_err_fine"]
                       and max_ve <= cg["free_exact_v_max_err_fine"]
                       and max_we <= cg["free_exact_spin_max_err_fine"]
                       and max_ze <= cg["free_exact_z_max_err_fine"])

        conv_case_pass = bool(pos_ok and z_ok and free_ok)
        convergence_rows.append(dict(
            case_id=cid, dt_coarse=repr(dt1), n_coarse_intervals=n_coarse, common_nodes_available=ok_tables,
            d_pos_cm=repr(dpos_cm), d_pos_mf=repr(dpos_mf), d_z_cm=repr(dz_cm), d_z_mf=repr(dz_mf),
            d_v_cm=repr(dv_cm), d_v_mf=repr(dv_mf),
            order_pos="" if p_pos is None else repr(p_pos), order_z="" if p_z is None else repr(p_z),
            order_v="" if p_v is None else repr(p_v), vel_rule_diag_pass=vel_ok_diag,
            pos_rule_pass=pos_ok, z_rule_pass=z_ok,
            free_exact_pos_max_err="" if fe_pos is None else repr(fe_pos),
            free_exact_v_max_err="" if fe_v is None else repr(fe_v),
            free_exact_spin_max_err="" if fe_spin is None else repr(fe_spin),
            free_exact_z_max_err="" if fe_z is None else repr(fe_z),
            case_convergence_pass=conv_case_pass))

        if not pos_ok and global_first_failure is None:
            global_first_failure = dict(where=f"convergence:{cid}", gate_name="conv_pos_rule",
                                        value=dpos_mf, limit=f"< {dpos_cm} or coarse <= {cg['pos_floor']}",
                                        classification=classify_failure("conv_pos_rule"))
        if not z_ok and global_first_failure is None:
            global_first_failure = dict(where=f"convergence:{cid}", gate_name="conv_z_rule",
                                        value=dz_mf, limit=f"< {dz_cm} or coarse <= {cg['z_floor']}",
                                        classification=classify_failure("conv_z_rule"))
        if cid == "free" and not free_ok and global_first_failure is None:
            global_first_failure = dict(where="convergence:free", gate_name="free_exact_solution_gate",
                                        value=fe_z, limit=f"z<={cg['free_exact_z_max_err_fine']}, pos<={cg['free_exact_pos_max_err_fine']}",
                                        classification=classify_failure("free_exact_pos_err"))

    # Write tables
    write_csv_x("data/run_summaries_gates.csv",
                ["case_id", "dt_nom", "run_key", "gate_name", "value", "limit", "comparator", "passed"],
                run_gate_rows)
    write_json_x("data/run_summaries.json", {k: all_run_core[k] for k in sorted(all_run_core.keys())})
    write_csv_x("data/convergence_table.csv", list(convergence_rows[0].keys()), convergence_rows)
    ev_fields = ["run_key", "case_id", "dt_nom", "event_kind", "threshold", "nominal_index", "sub_index",
                 "t_left", "t_right", "t_est", "bracket_width", "q_pre", "q_stage", "q_post", "direction",
                 "n_substeps_in_nominal", "n_splits_in_nominal", "termination_reason"]
    for st_tag in ("pre", "post"):
        for pi in range(2):
            for k2 in range(3):
                ev_fields.append(f"{st_tag}_x{pi}_{k2}")
                ev_fields.append(f"{st_tag}_v{pi}_{k2}")
                ev_fields.append(f"{st_tag}_w{pi}_{k2}")
            ev_fields.append(f"{st_tag}_z{pi}")
    write_csv_x("data/contact_events.csv", ev_fields, event_rows)
    write_csv_x("data/subdivision_summary.csv", list(subdiv_rows[0].keys()), subdiv_rows)

    run_gates_all_pass = all(r["passed"] for r in run_gate_rows)
    conv_all_pass = all(r["case_convergence_pass"] for r in convergence_rows)
    all_completed = all(all_run_core[k]["status"] == "COMPLETED" for k in all_run_core)
    all_pass = bool(run_gates_all_pass and conv_all_pass and all_completed and l1_sum["all_pass"])

    # Group summary for already-in-contact vs cross-contact-event cases
    already_contact_ids = ["norm_app", "tan_spin", "cons_ctrl", "exit"]
    cross_event_ids = ["enter"]
    def run_gate_pass_for(cid):
        rr = [r for r in run_gate_rows if r["case_id"] == cid]
        conv_r = [r for r in convergence_rows if r["case_id"] == cid][0]
        return bool(rr and all(r["passed"] for r in rr) and conv_r["case_convergence_pass"])

    cat_status = {cid: run_gate_pass_for(cid) for cid in expected_ids}

    # Per-case energy residual and position diff vs dt compact table
    dt_trend = {}
    for cid in expected_ids:
        rows_c = []
        for idx in (1, 2, 3):
            rk = f"trajectory_{cid}_dt_{idx}"
            c_core = all_run_core[rk]
            conv_row = [r for r in convergence_rows if r["case_id"] == cid][0]
            rows_c.append(dict(dt_nom=c_core["dt_nom"], norm_e_resid_rel=c_core["metrics"]["norm_e_resid_rel"],
                               max_abs_R_disc_sub=c_core["max_abs_R_disc_sub"],
                               d_pos_from_prev_coarse=(None if idx == 1 else float(conv_row["d_pos_cm"] if idx == 2 else conv_row["d_pos_mf"])),
                               n_cross_q1=c_core["n_cross_q1"]))
        dt_trend[cid] = rows_c

    summary = dict(
        program_label=pr["program_label"], layer1_pass=l1_sum["all_pass"],
        n_runs=len(all_run_core), all_runs_completed=all_completed,
        all_run_gates_pass=run_gates_all_pass, all_convergence_pass=conv_all_pass, all_pass=all_pass,
        n_run_gates=len(run_gate_rows),
        n_run_gates_passed=sum(1 for r in run_gate_rows if r["passed"]),
        first_discrepancy=global_first_failure,
        category_case_pass=cat_status,
        already_contact_group_all_pass=all(cat_status[c] for c in already_contact_ids),
        cross_event_group_all_pass=all(cat_status[c] for c in cross_event_ids),
        cases_convergence_pass={r["case_id"]: r["case_convergence_pass"] for r in convergence_rows},
        dt_trends=dt_trend,
        free_exact=dict(pos=max(float(r["free_exact_pos_max_err"]) for r in convergence_rows if r["case_id"] == "free"),
                        z=max(float(r["free_exact_z_max_err"]) for r in convergence_rows if r["case_id"] == "free")),
    )
    write_json_x("data/summary.json", summary)
    print("Trajectory summary all_pass:", all_pass, "run gates:", summary["n_run_gates_passed"], "/", summary["n_run_gates"],
          "conv_all_pass:", conv_all_pass, flush=True)
    if global_first_failure:
        print("First discrepancy:", global_first_failure, flush=True)
    return 0 if all_pass else 3


def case_u_eval(case, t):
    spec = case["u_spec"]
    if spec["type"] == "const":
        return float(spec["value"])
    if spec["type"] == "sin":
        return float(spec["amp"]) * math.sin(2.0 * math.pi * t / float(spec["period"]))
    if spec["type"] == "ramp_hold":
        return min(float(spec["u_max"]), float(spec["slew"]) * t)
    raise ValueError(spec)


if __name__ == "__main__":
    sys.exit(main())
