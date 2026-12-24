"""Independent gate/convergence/cross-scheme/contact/cost analysis for T007 a005.

Reads back raw CSVs written by engine_abc.py and applies T006 frozen thresholds
from t006_params.json without relaxation. Original T006 verdicts are never altered.
Program label: specialized two-particle verification, NOT production solver acceptance.
"""
import sys
sys.dont_write_bytecode = True

import csv
import json
import math
import statistics
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common_a005 import (T006_ROOT, EXP_A004_ROOT, verify_a004_seal, add_author_imports, attempt_root, load_a005_params,
                         load_t006_cases_and_pr, sha256_file, write_csv_x, write_json_x)

add_author_imports()
from atomlab.material import internal as author_internal  # noqa: E402

SCREEN_GATE_NAMES = {"k_omega_max", "k_lambda_max", "pred_rel_motion_max_m", "actual_rel_motion_max_m"}


def read_csv(path):
    with open(path, "r", encoding="ascii", newline="") as fh:
        return list(csv.DictReader(fh))


def fval(r, k):
    return float(r[k])


def fmean_rms(vals):
    return math.sqrt(sum(v * v for v in vals) / len(vals)) if vals else 0.0


def classify(gate_name, core):
    if gate_name == "run_completed":
        return "hard_fault_or_nonlinear_failure: " + str(core.get("failure_reason"))
    if gate_name.startswith("newton"):
        return "nonlinear_solver_accuracy"
    if "energy" in gate_name or "R_disc" in gate_name or "pairing" in gate_name or gate_name.startswith("substep_dc"):
        return "discrete_energy_or_pairing_residual"
    if "drift_rel" in gate_name:
        return "momentum_or_angular_conservation"
    if gate_name in ("z_abs_max", "min_d_min", "core_fault_min_d_guard", "undriven_energy_increase_max"):
        return "state_domain_or_undriven_energy_guard"
    if gate_name in SCREEN_GATE_NAMES:
        return "manuscript_local_time_grid_screen"
    if gate_name.startswith("case:"):
        return "case_specific_physical_behavior"
    if gate_name.startswith("author_"):
        return "author_kernel_vs_diagnostic_step_crosscheck"
    return "ledger_or_harness_consistency"


def build_cell_time_map(cell_rows, match_tol):
    """Return list of (t_cell_end, row) for INITIAL and OK rows only, sorted by time."""
    rows = [r for r in cell_rows if r["status"] in ("OK", "INITIAL")]
    rows.sort(key=lambda r: float(r["t_cell_end"]))
    out = [(float(r["t_cell_end"]), r) for r in rows]
    return out


def find_at_time(time_map, t_target, match_tol):
    best = None
    best_err = match_tol + 1.0
    for t_val, row in time_map:
        err = abs(t_val - t_target)
        if err <= match_tol and err < best_err:
            best = row
            best_err = err
    return best, best_err


def match_crossings_by_dir(c1, c2):
    """Greedy nearest-time matching of crossings with same direction."""
    used = set()
    pairs = []
    unmatched1 = 0
    for a in sorted(c1, key=lambda r: float(r["t_mid"])):
        best_j = None
        best_dt = None
        for j, b in enumerate(c2):
            if j in used or b["direction"] != a["direction"]:
                continue
            dt = abs(float(a["t_mid"]) - float(b["t_mid"]))
            if best_dt is None or dt < best_dt:
                best_dt = dt
                best_j = j
        if best_j is None:
            unmatched1 += 1
        else:
            used.add(best_j)
            pairs.append(best_dt)
    unmatched2 = len(c2) - len(used)
    med_dt = statistics.median(pairs) if pairs else None
    max_dt = max(pairs) if pairs else None
    return dict(n_list1=len(c1), n_list2=len(c2), matched_count=len(pairs),
                unmatched_list1=unmatched1, unmatched_list2=unmatched2,
                median_abs_dt=med_dt, max_abs_dt=max_dt)


def main():
    root = attempt_root()
    a005p = load_a005_params()
    verify_a004_seal(a005p)
    pr = load_t006_cases_and_pr()[1]
    cases_j = load_t006_cases_and_pr()[0]
    p = pr["physics"]
    settings = pr["solver"]
    tg = pr["gates"]["trajectory"]
    cg = a005p["convergence"]
    csg = pr["gates"]["case_specific"]

    # Verify frozen code and inputs still intact
    with open(root / "data" / "code_hashes.json", "r", encoding="ascii") as fh:
        ch = json.load(fh)
    for rel, exp in ch["files_sha256"].items():
        got = sha256_file(root / rel)
        if got != exp:
            raise RuntimeError(f"frozen hash changed for {rel}: {got} != {exp}")

    with open(EXP_A004_ROOT / "data" / "summary_core.json", "r", encoding="ascii") as fh:
        sum_doc = json.load(fh)
    run_order = sum_doc["run_order"]
    all_core = sum_doc["runs"]
    if len(run_order) != 36:
        raise RuntimeError(f"expected 36 runs, got {len(run_order)}")

    h = p["h"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    m = p["rho"] * vol
    inertia = 0.4 * m * h * h
    cn_coeff = 0.5 * h * h * math.sqrt(p["rho"] * p["K"])

    run_gate_rows = []
    run_metrics = {}
    run_tables_cache = {}
    first_failed_gates = []
    event_rows = []
    nc_merged_rows = []
    cost_rows = []

    for run_id in run_order:
        core = all_core[run_id]
        scheme = core["scheme"]
        cid = core["case_id"]
        g_idx = core["grid_index"]
        case = cases_j[cid]
        prefix = f"data/runs/{run_id}"
        sub_rows = read_csv(EXP_A004_ROOT / f"{prefix}_substeps.csv")
        tr_rows = read_csv(EXP_A004_ROOT / f"{prefix}_trajectory.csv")
        nm_rows = read_csv(EXP_A004_ROOT / f"{prefix}_nominal_steps.csv")
        cell_rows = read_csv(EXP_A004_ROOT / f"{prefix}_cells.csv")
        rej_rows = read_csv(EXP_A004_ROOT / f"{prefix}_rejected.csv")
        nc_rows = read_csv(EXP_A004_ROOT / f"{prefix}_node_crossings.csv")
        run_tables_cache[run_id] = dict(sub=sub_rows, tr=tr_rows, nm=nm_rows, cells=cell_rows,
                                        rej=rej_rows, nc=nc_rows)

        for r in nc_rows:
            nc_merged_rows.append(dict(run_id=run_id, scheme=scheme, case_id=cid, grid_index=g_idx, **r))
        for kind_label, ev_list, thr in (("q1_contact", core["cross_q1_events"], 1.0),
                                        ("cohesive_cutoff", core["cross_cutoff_events"], 1.0 + p["delta"])):
            for ev in ev_list:
                er = dict(run_id=run_id, scheme=scheme, case_id=cid, grid_index=g_idx,
                          event_kind=kind_label, threshold=repr(thr), nominal_index=ev["nominal_index"])
                for k2 in ("t_left", "t_right", "t_est", "bracket_width", "q_pre", "q_stage", "q_post",
                           "direction", "termination_reason"):
                    er[k2] = ev[k2]
                event_rows.append(er)

        time_gap_max = 0.0
        min_d_all = core["min_d_nodes"]
        node_z_max = 0.0
        max_e_above_init = 0.0
        e0_node = fval(tr_rows[0], "E_tot")
        p0 = np.array([fval(tr_rows[0], k2) for k2 in ("Px", "Py", "Pz")])
        l0 = np.array([fval(tr_rows[0], k2) for k2 in ("Lx", "Ly", "Lz")])
        max_p_drift_nodes = 0.0
        max_l_drift_nodes = 0.0
        max_w0_diff = 0.0
        w0_init = [[fval(tr_rows[0], f"w{pi}_{k2}") for k2 in range(3)] for pi in range(2)]
        max_w_norm_all = 0.0
        d_ct_err = 0.0
        d_cn_err = 0.0
        ledger_csv_max_err = 0.0
        nonneg_ok = True
        proj_zero_ok = True

        for j, sr in enumerate(sub_rows):
            k_s = fval(sr, "k")
            q_s = fval(sr, "q_stage")
            wn_s = fval(sr, "wn_stage")
            wt_s = fval(sr, "wt_norm_stage")
            qv = q_s
            if qv < 1.0:
                comp = 1.0 / qv - 1.0
                ap = -comp / (qv * qv)
            else:
                ap = 0.0
            d_st = fval(sr, "d_stage")
            s_st = d_st / q_s
            n_load = p["K"] * h ** 3 * (-ap) / s_st
            mu = p["mu"]
            eps = p["epsilon"]
            diss_fac = 1.0 if case["dissipation_enabled"] else 0.0
            dcn_expect = diss_fac * k_s * cn_coeff * (max(0.0, -wn_s) ** 2) * (1.0 if qv < 1.0 else 0.0)
            dct_expect = diss_fac * k_s * mu * n_load * wt_s * wt_s / math.sqrt(wt_s * wt_s + eps * eps)
            d_cn_err = max(d_cn_err, abs(dcn_expect - fval(sr, "D_contact_n")))
            d_ct_err = max(d_ct_err, abs(dct_expect - fval(sr, "D_contact_t")))
            r_led = (fval(sr, "E_post") - fval(sr, "E_pre")) - (
                fval(sr, "W_drive") - fval(sr, "D_resp") - fval(sr, "D_contact_n") - fval(sr, "D_contact_t"))
            ledger_csv_max_err = max(ledger_csv_max_err, abs(r_led))
            if fval(sr, "D_resp") < 0.0 or fval(sr, "D_contact_n") < 0.0 or fval(sr, "D_contact_t") < 0.0:
                nonneg_ok = False
            if fval(sr, "P_proj") != 0.0:
                proj_zero_ok = False
            for dk in ("d_pre", "d_stage", "d_post"):
                min_d_all = min(min_d_all, fval(sr, dk))
            tr = tr_rows[j + 1]
            t_s_end = fval(sr, "t_end")
            time_gap_max = max(time_gap_max, abs(t_s_end - fval(tr, "t")))
            if j + 1 < len(sub_rows):
                time_gap_max = max(time_gap_max, abs(t_s_end - fval(sub_rows[j + 1], "t_start")))
            for pi in range(2):
                w_i = np.array([fval(tr, f"w{pi}_{k2}") for k2 in range(3)])
                node_z_max = max(node_z_max, abs(fval(tr, f"z{pi}")))
                max_w0_diff = max(max_w0_diff, float(np.linalg.norm(w_i - np.array(w0_init[pi]))))
                max_w_norm_all = max(max_w_norm_all, float(np.linalg.norm(w_i)))
            P_now = np.array([fval(tr, k2) for k2 in ("Px", "Py", "Pz")])
            L_now = np.array([fval(tr, k2) for k2 in ("Lx", "Ly", "Lz")])
            max_p_drift_nodes = max(max_p_drift_nodes, float(np.linalg.norm(P_now - p0)))
            max_l_drift_nodes = max(max_l_drift_nodes, float(np.linalg.norm(L_now - l0)))
            max_e_above_init = max(max_e_above_init, fval(tr, "E_tot") - e0_node)

        p_ref_scale = max(float(np.linalg.norm(p0)), 2.0 * m * tg["momentum_ref_v_floor"])
        l_ref_scale = max(float(np.linalg.norm(l0)),
                          2.0 * inertia * tg["angular_ref_w_floor"] + m * tg["momentum_ref_v_floor"] * case["initial_d"])
        p_drift_rel = max_p_drift_nodes / p_ref_scale
        l_drift_rel = max_l_drift_nodes / l_ref_scale
        work_denom = 1.0 + core["total_abs_work"]
        norm_e_rel = max(abs(core["R_disc_sum_substeps"]), abs(core["ledger_identity_gap"])) / work_denom
        pairing_max = max(core["max_dg_work_pair_resid"], core["max_damp_power_resid"], core["max_dw_work_err"])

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

        def record(gname, val, lim, comp, ok):
            passed = bool(ok)
            row = dict(run_id=run_id, scheme=scheme, case_id=cid, grid_index=g_idx,
                       dt_nom=repr(core["dt_nom"]), gate_name=gname,
                       value=repr(float(val)) if val is not None else "",
                       limit=str(lim), comparator=comp, passed=passed,
                       classification=classify(gname, core) if not passed else "")
            run_gate_rows.append(row)
            if not passed and len(first_failed_gates) < 100:
                first_failed_gates.append(dict(run_id=run_id, gate_name=gname, value=val,
                                               limit=lim, classification=row["classification"]))

        status_ok = (core["status"] == "COMPLETED" and core["n_cells_completed"] == core["n_cells_planned"]
                     and abs(core["t_reached"] - case["T"]) <= 1e-11)
        record("run_completed", 1.0 if status_ok else 0.0, 1, "==", status_ok)
        record("newton_scaled_resid_max", core["max_newton_scaled_resid"], tg["newton_scaled_resid_max"],
               "<=", core["max_newton_scaled_resid"] <= tg["newton_scaled_resid_max"])
        record("manuscript_newton_1e8_check", core["max_newton_scaled_resid"], 1e-8, "<=",
               core["max_newton_scaled_resid"] <= 1e-8)
        record("newton_iters_max", core["max_newton_iters_used"], settings["newton_max_iter"], "<=",
               core["max_newton_iters_used"] <= settings["newton_max_iter"])
        record("norm_energy_identity_rel", norm_e_rel, tg["norm_energy_identity_rel_max"], "<=",
               norm_e_rel <= tg["norm_energy_identity_rel_max"])
        record("manuscript_1e3_energy_check", norm_e_rel, 1e-3, "<=", norm_e_rel <= 1e-3)
        record("max_abs_R_disc_sub", core["max_abs_R_disc_sub"], tg["max_abs_R_disc_sub"], "<=",
               core["max_abs_R_disc_sub"] <= tg["max_abs_R_disc_sub"])
        record("max_pairing_resid_abs", pairing_max, tg["max_pairing_resid_abs"], "<=",
               pairing_max <= tg["max_pairing_resid_abs"])
        record("momentum_drift_rel", p_drift_rel, tg["momentum_drift_rel_max"], "<=",
               p_drift_rel <= tg["momentum_drift_rel_max"])
        record("angular_drift_rel", l_drift_rel, tg["angular_drift_rel_max"], "<=",
               l_drift_rel <= tg["angular_drift_rel_max"])
        z_max_all = max(core["z_abs_max"], node_z_max)
        record("z_abs_max", z_max_all, tg["z_abs_max_main"], "<=", z_max_all <= tg["z_abs_max_main"])
        record("min_d_min", min_d_all, tg["min_d_required"], ">=", min_d_all >= tg["min_d_required"])
        record("core_fault_min_d_guard", min_d_all, tg["core_fault_min_d"], ">=", min_d_all >= tg["core_fault_min_d"])
        record("k_omega_max", core["max_k_omega"], tg["k_omega_max"], "<=", core["max_k_omega"] <= tg["k_omega_max"])
        record("k_lambda_max", core["max_k_lambda"], tg["k_lambda_max"], "<=", core["max_k_lambda"] <= tg["k_lambda_max"])
        record("pred_rel_motion_max_m", core["max_pred_rel_motion"], tg["pred_rel_motion_max_m"], "<=",
               core["max_pred_rel_motion"] <= tg["pred_rel_motion_max_m"])
        record("actual_rel_motion_max_m", core["max_actual_rel_motion"], tg["actual_rel_motion_max_m"], "<=",
               core["max_actual_rel_motion"] <= tg["actual_rel_motion_max_m"])
        record("dissipation_nonneg_and_zero_proj", 0.0 if (nonneg_ok and proj_zero_ok) else 1.0, 0, "==",
               nonneg_ok and proj_zero_ok)
        record("raw_csv_ledger_and_boundary_consistency", max(ledger_csv_max_err, time_gap_max), 1e-14, "<=",
               max(ledger_csv_max_err, time_gap_max) <= 1e-14)
        record("substep_dc_independent_formula_err", max(d_cn_err, d_ct_err), 1e-20, "<=",
               max(d_cn_err, d_ct_err) <= 1e-20)
        auth_ok = (auth_call_failures == 0 and auth_stage_loss_over == 0
                   and auth_node_eng_max_err <= tg["author_node_energy_abs"])
        record("author_stage_loss_and_node_energy_crosscheck",
               max(auth_stage_loss_max_err, auth_node_eng_max_err, float(auth_call_failures)),
               "author loss tol; node E 1e-15; failures=0", "custom", auth_ok)
        if case["u_max_abs_bound"] == 0.0:
            record("undriven_energy_increase_max", max_e_above_init, tg["no_drive_energy_increase_abs"], "<=",
                   max_e_above_init <= tg["no_drive_energy_increase_abs"])

        ltg = csg[cid]
        dt_cell = core["k_cell"]
        if cid == "enter":
            slack = ltg.get("bracket_width_rel_slack", 1.000001)
            k_min_nom = dt_cell / (2 ** settings["event_max_depth"])
            bw_over = sum(1 for e in core["cross_q1_events"] if float(e["bracket_width"]) > k_min_nom * slack)
            record("case:q1_bracket_width_max_over", bw_over, 0, "==", bw_over == 0)
            cov_ok = True
            if scheme in ("A", "B"):
                trans_rows = [r for r in nm_rows if (r["contact_pre_nom"] != r["contact_post_nom"])]
                for r in trans_rows:
                    ni = int(r["nominal_index"])
                    if not any(ev["nominal_index"] == ni for ev in core["cross_q1_events"]):
                        cov_ok = False
                record("case:q1_nominal_transitions_all_bracketed", 1.0 if cov_ok else 0.0, 1.0, "==", cov_ok)
            else:
                trans_rows = [r for r in cell_rows if r["status"] != "INITIAL" and (r["contact_pre_cell"] != r["contact_post_cell"])]
                for r in trans_rows:
                    ni = int(r["cell_index"])
                    if not any(ev["nominal_index"] == ni for ev in core["cross_q1_events"]):
                        cov_ok = False
                record("case:q1_cell_transitions_all_bracketed", 1.0 if cov_ok else 0.0, 1.0, "==", cov_ok)

        if cid == "norm_app":
            q_drop = case["initial_q"] - core["q_min_nodes"]
            record("case:q_min_drop", q_drop, ltg["q_min_drop_at_least"], ">=", q_drop >= ltg["q_min_drop_at_least"])
            dcn_tot = sum(fval(sr, "D_contact_n") for sr in sub_rows)
            dct_tot = sum(fval(sr, "D_contact_t") for sr in sub_rows)
            record("case:d_contact_n_sum", dcn_tot, ltg["d_contact_n_min"], ">", dcn_tot > ltg["d_contact_n_min"])
            record("case:d_contact_t_sum", dct_tot, ltg["d_contact_t_max"], "<=", dct_tot <= ltg["d_contact_t_max"])
            record("case:spin_abs_max", max_w_norm_all, ltg["spin_abs_max"], "<", max_w_norm_all < ltg["spin_abs_max"])
        elif cid == "tan_spin":
            dcn_tot = sum(fval(sr, "D_contact_n") for sr in sub_rows)
            dct_tot = sum(fval(sr, "D_contact_t") for sr in sub_rows)
            record("case:d_contact_t_sum", dct_tot, ltg["d_contact_t_min"], ">", dct_tot > ltg["d_contact_t_min"])
            record("case:d_contact_n_sum", dcn_tot, ltg["d_contact_n_min"], ">", dcn_tot > ltg["d_contact_n_min"])
            record("case:spin_change_max_norm", max_w0_diff, ltg["spin_change_min_norm"], ">",
                   max_w0_diff > ltg["spin_change_min_norm"])
        elif cid == "enter":
            record("case:q_min_strict_below", core["q_min_nodes"], ltg["q_min_strict_below"], "<",
                   status_ok and core["q_min_nodes"] < ltg["q_min_strict_below"])
            record("case:n_cross_q1_down", core["n_cross_q1_down"], ltg["min_cross_q1_down"], ">=",
                   core["n_cross_q1_down"] >= ltg["min_cross_q1_down"])
            cd_down = sum(1 for e in core["cross_cutoff_events"] if e["direction"] == "down")
            record("case:n_cross_cutoff_down", cd_down, ltg["min_cross_cutoff_down"], ">=",
                   cd_down >= ltg["min_cross_cutoff_down"])
        elif cid == "drive_near":
            wd_tot = sum(fval(sr, "W_drive") for sr in sub_rows)
            record("case:w_drive_total", wd_tot, ltg["w_drive_total_min"], ">",
                   status_ok and wd_tot > ltg["w_drive_total_min"])

        rgate = [r for r in run_gate_rows if r["run_id"] == run_id]
        comp_phys_pass = all(r["passed"] for r in rgate if r["gate_name"] not in SCREEN_GATE_NAMES)
        all_t006_pass = all(r["passed"] for r in rgate)
        scheme_primary_pass = comp_phys_pass if scheme in ("A", "B") else all_t006_pass

        run_metrics[run_id] = dict(
            norm_e_resid_rel=norm_e_rel, p_drift_abs_max=max_p_drift_nodes, p_ref_scale=p_ref_scale,
            p_drift_rel=p_drift_rel, l_drift_abs_max=max_l_drift_nodes, l_ref_scale=l_ref_scale,
            l_drift_rel=l_drift_rel, max_e_above_init=max_e_above_init, node_z_abs_max=node_z_max,
            min_d_all_sources=min_d_all, pairing_max=pairing_max,
            author_stage_loss_max_err=auth_stage_loss_max_err, author_stage_loss_over=auth_stage_loss_over,
            author_node_eng_max_err=auth_node_eng_max_err, author_call_failures=auth_call_failures,
            completed_and_physics_pass=comp_phys_pass, all_t006_style_gates_pass=all_t006_pass,
            scheme_primary_run_pass=scheme_primary_pass,
        )

        st = core["stats"]
        cost_row = dict(run_id=run_id, scheme=scheme, case_id=cid, grid_index=g_idx, status=core["status"],
                        k_cell=repr(core["k_cell"]), t_reached=repr(core["t_reached"]),
                        n_substeps=core["n_substeps"], wall_time_s=repr(core["wall_time_s"]),
                        process_time_s=repr(core["process_time_s"]))
        for mk in a005p["cost_statistics"]["metrics"]:
            if mk in ("wall_time_s", "process_time_s"):
                continue
            cost_row[mk] = (core["n_substeps"] if mk == "n_accepted_substeps" else st.get(mk, ""))
        cost_row["wall_time_s_per_sim_s"] = repr(core["wall_time_s"] / core["t_reached"]) if core["t_reached"] > 0 else ""
        cost_row["solve_calls_per_sim_s"] = repr(st["n_solve_calls"] / core["t_reached"]) if core["t_reached"] > 0 else ""
        cost_rows.append(cost_row)

    # --- Scheme A vs T006 a005 saved results cross-check ---
    a_vs_t006_rows = []
    for cid in a005p["case_ids"]:
        for g in (1, 2, 3):
            run_id = f"A_{cid}_g{g}"
            core = all_core[run_id]
            t6_pref = T006_ROOT / "data" / "trajectories" / f"{cid}_dt{g}"
            with open(str(t6_pref) + "_summary_core.json", "r", encoding="ascii") as fh:
                t6_core = json.load(fh)
            tabs_pairs = []
            for suf in ("_substeps.csv", "_trajectory.csv", "_nominal_steps.csv", "_nominal_states.csv"):
                ours_path = EXP_A004_ROOT / "data" / "runs" / f"{run_id}{suf}"
                t6_path = Path(str(t6_pref) + suf)
                rows_o = read_csv(ours_path)
                rows_t = read_csv(t6_path)
                tabs_pairs.append((suf, rows_o, rows_t))
            max_csv_diff = 0.0
            rows_match_all = True
            fields_checked = 0
            for suf, ro, rt in tabs_pairs:
                if len(ro) != len(rt):
                    rows_match_all = False
                    continue
                for ao, at in zip(ro, rt):
                    for k in at:
                        if k in ao:
                            fields_checked += 1
                            try:
                                fo, ft = float(ao[k]), float(at[k])
                                max_csv_diff = max(max_csv_diff, abs(fo - ft))
                            except (ValueError, TypeError):
                                if str(ao[k]) != str(at[k]):
                                    rows_match_all = False
            fs_o = core["final_state"]
            fs_t = t6_core["final_state"]
            max_fs_diff = 0.0
            for grp in ("x", "v", "w"):
                for pi in range(2):
                    for k in range(3):
                        max_fs_diff = max(max_fs_diff, abs(fs_o[grp][pi][k] - fs_t[grp][pi][k]))
            for k in range(2):
                max_fs_diff = max(max_fs_diff, abs(fs_o["z"][k] - fs_t["z"][k]))
            lt_o = core["ledger_totals"]
            lt_t = t6_core["ledger_totals"]
            max_ledger_diff = max(abs(lt_o[k] - lt_t[k]) for k in lt_t)
            a_vs_t006_rows.append(dict(
                run_id=run_id, t006_status=t6_core["status"], our_status=core["status"],
                status_equal=(core["status"] == t6_core["status"]),
                n_substeps_equal=(core["n_substeps"] == t6_core["n_substeps"]),
                n_substeps=core["n_substeps"], n_cells_completed=core["n_cells_completed"],
                n_nominal_completed_t006=t6_core["n_nominal_completed"],
                t_reached_abs_diff=abs(core["t_reached"] - t6_core["t_reached"]),
                max_final_state_abs_diff=max_fs_diff, max_ledger_totals_abs_diff=max_ledger_diff,
                all_csv_rows_count_match=rows_match_all, max_numeric_csv_cell_diff=max_csv_diff,
                exact_pass=(core["status"] == t6_core["status"] and core["n_substeps"] == t6_core["n_substeps"]
                            and abs(core["t_reached"] - t6_core["t_reached"]) <= 1e-20
                            and max_fs_diff <= 1e-20 and max_ledger_diff <= 1e-20
                            and rows_match_all and max_csv_diff <= 1e-20),
            ))

    # --- Convergence analysis (within scheme, exact common cell times) ---
    conv_rows = []
    conv_lookup = {}
    for scheme in ("A", "B", "C"):
        for cid in a005p["case_ids"]:
            case = cases_j[cid]
            t0 = float(case["t0"])
            T = float(case["T"])
            k1 = float(all_core[f"{scheme}_{cid}_g1"]["k_cell"])
            n_base = int(round((T - t0) / k1))
            common_times = [t0 + n * k1 for n in range(n_base + 1)]
            maps = {}
            all_comp = True
            for g in (1, 2, 3):
                rid = f"{scheme}_{cid}_g{g}"
                maps[g] = build_cell_time_map(run_tables_cache[rid]["cells"], 1e-13)
                all_comp = all_comp and (all_core[rid]["status"] == "COMPLETED")
            matched = {1: [], 2: [], 3: []}
            common_idx_all = []
            for ni, tc in enumerate(common_times):
                r1, e1 = find_at_time(maps[1], tc, 1e-13)
                r2, e2 = find_at_time(maps[2], tc, 1e-13)
                r3, e3 = find_at_time(maps[3], tc, 1e-13)
                if r1 is not None and r2 is not None and r3 is not None:
                    common_idx_all.append((ni, r1, r2, r3))
            n_common = len(common_idx_all)

            def rms_pair(gA, gB, keys):
                sq = 0.0
                cnt = 0
                for tup in common_idx_all:
                    ra = tup[gA]
                    rb = tup[gB]
                    for kk in keys:
                        d = fval(ra, kk) - fval(rb, kk)
                        sq += d * d
                        cnt += 1
                return math.sqrt(sq / cnt) if cnt else 0.0

            xk = [f"x{pi}_{k2}" for pi in range(2) for k2 in range(3)]
            vk = [f"v{pi}_{k2}" for pi in range(2) for k2 in range(3)]
            wk = [f"w{pi}_{k2}" for pi in range(2) for k2 in range(3)]
            zk = ["z0", "z1"]
            dpos12 = rms_pair(1, 2, xk)
            dpos23 = rms_pair(2, 3, xk)
            dz12 = rms_pair(1, 2, zk)
            dz23 = rms_pair(2, 3, zk)
            dv12 = rms_pair(1, 2, vk)
            dv23 = rms_pair(2, 3, vk)
            dw12 = rms_pair(1, 2, wk)
            dw23 = rms_pair(2, 3, wk)
            pos_ok = (dpos12 <= cg["pos_floor"]) or (dpos23 < dpos12)
            z_ok = (dz12 <= cg["z_floor"]) or (dz23 < dz12)
            v_ok = (dv12 <= cg["vel_floor"]) or (dv23 < dv12)
            w_ok = (dw12 <= cg["w_floor"]) or (dw23 < dw12)
            full_time_ok = (n_common == n_base + 1)
            case_conv_pass = bool(all_comp and full_time_ok and pos_ok and z_ok)
            p_pos = math.log2(dpos12 / dpos23) if (dpos12 > cg["pos_floor"] and dpos23 > 0.0) else None
            p_z = math.log2(dz12 / dz23) if (dz12 > cg["z_floor"] and dz23 > 0.0) else None
            p_v = math.log2(dv12 / dv23) if (dv12 > cg["vel_floor"] and dv23 > 0.0) else None
            crow = dict(scheme=scheme, case_id=cid, base_k_cell=repr(k1), n_base_intervals=n_base,
                        expected_common_times=n_base + 1, n_common_times_all3=n_common,
                        full_common_time_set=full_time_ok, all_3_completed=all_comp,
                        d_pos_12=repr(dpos12), d_pos_23=repr(dpos23), d_z_12=repr(dz12), d_z_23=repr(dz23),
                        d_v_12=repr(dv12), d_v_23=repr(dv23), d_w_12=repr(dw12), d_w_23=repr(dw23),
                        order_pos="" if p_pos is None else repr(p_pos),
                        order_z="" if p_z is None else repr(p_z),
                        order_v="" if p_v is None else repr(p_v),
                        pos_rule_pass=pos_ok, z_rule_pass=z_ok, vel_rule_diag_pass=v_ok, w_rule_diag_pass=w_ok,
                        case_convergence_pass=case_conv_pass)
            conv_rows.append(crow)
            conv_lookup[(scheme, cid)] = crow

    # --- Cross-scheme comparison at exact common cell times and auxiliary dense linear interp ---
    cross_exact_rows = []
    cross_aux_rows = []
    cross_summary_rows = []
    cross_rms_lookup = {}
    cross_pairs = [("B", "C"), ("A", "B")]
    aux_dt = float(a005p["cross_scheme_comparison"]["aux_dense_spacing_s"])
    for s1, s2 in cross_pairs:
        for g in (1, 2, 3):
            for cid in a005p["case_ids"]:
                r1_id = f"{s1}_{cid}_g{g}"
                r2_id = f"{s2}_{cid}_g{g}"
                t0 = float(cases_j[cid]["t0"])
                T = float(cases_j[cid]["T"])
                tm1 = build_cell_time_map(run_tables_cache[r1_id]["cells"], 1e-13)
                tm2 = build_cell_time_map(run_tables_cache[r2_id]["cells"], 1e-13)
                n_005 = int(round((T - t0) / 0.005))
                common_t_rows = []
                for m in range(n_005 + 1):
                    tc = t0 + m * 0.005
                    ra, ea = find_at_time(tm1, tc, 1e-13)
                    rb, eb = find_at_time(tm2, tc, 1e-13)
                    if ra is not None and rb is not None:
                        common_t_rows.append((tc, ra, rb))
                xk = [f"x{pi}_{k2}" for pi in range(2) for k2 in range(3)]
                vk = [f"v{pi}_{k2}" for pi in range(2) for k2 in range(3)]
                wk = [f"w{pi}_{k2}" for pi in range(2) for k2 in range(3)]
                zk = ["z0", "z1"]

                def acc_diff_stats(tuples, is_aux=False):
                    n = len(tuples)
                    if n == 0:
                        return dict(n_points=0, t_min="", t_max="", pos_rms="", pos_max="",
                                    vel_rms="", spin_rms="", z_rms="")
                    sq_x = sq_v = sq_w = sq_z = 0.0
                    max_x = 0.0
                    for tval, ra, rb in tuples:
                        for kk in xk:
                            d = fval(ra, kk) - fval(rb, kk)
                            sq_x += d * d
                            max_x = max(max_x, abs(d))
                        for kk in vk:
                            d = fval(ra, kk) - fval(rb, kk)
                            sq_v += d * d
                        for kk in wk:
                            d = fval(ra, kk) - fval(rb, kk)
                            sq_w += d * d
                        for kk in zk:
                            d = fval(ra, kk) - fval(rb, kk)
                            sq_z += d * d
                    return dict(n_points=n, t_min=repr(tuples[0][0]), t_max=repr(tuples[-1][0]),
                                pos_rms=math.sqrt(sq_x / (6.0 * n)), pos_max=max_x,
                                vel_rms=math.sqrt(sq_v / (6.0 * n)), spin_rms=math.sqrt(sq_w / (6.0 * n)),
                                z_rms=math.sqrt(sq_z / (2.0 * n)))

                st_ex = acc_diff_stats(common_t_rows)
                cross_rms_lookup[(s1, s2, g, cid, "exact")] = st_ex
                led_max = dict(D_resp=0.0, D_contact_n=0.0, D_contact_t=0.0, W_drive=0.0)
                for tc, ra, rb in common_t_rows:
                    dx = max(abs(fval(ra, kk) - fval(rb, kk)) for kk in xk)
                    dv = math.sqrt(sum((fval(ra, kk) - fval(rb, kk)) ** 2 for kk in vk) / 6.0)
                    dw = math.sqrt(sum((fval(ra, kk) - fval(rb, kk)) ** 2 for kk in wk) / 6.0)
                    dz = math.sqrt(sum((fval(ra, kk) - fval(rb, kk)) ** 2 for kk in zk) / 2.0)
                    d_ld = {}
                    for key_c, key_out in (("cum_D_resp", "D_resp"), ("cum_D_contact_n", "D_contact_n"),
                                          ("cum_D_contact_t", "D_contact_t"), ("cum_W_drive", "W_drive")):
                        val = fval(ra, key_c) - fval(rb, key_c)
                        d_ld[key_out] = val
                        led_max[key_out] = max(led_max[key_out], abs(val))
                    cross_exact_rows.append(dict(
                        row_kind="exact_cell_time", pair=f"{s1}_vs_{s2}", grid_index=g, case_id=cid,
                        t=repr(tc), t_cell_end_1=repr(float(ra["t_cell_end"])), t_cell_end_2=repr(float(rb["t_cell_end"])),
                        match_tol_s="1e-13", pos_max_diff=repr(dx), vel_rms_diff=repr(dv),
                        spin_rms_diff=repr(dw), z_rms_diff=repr(dz),
                        cum_D_resp_diff=repr(d_ld["D_resp"]), cum_D_contact_n_diff=repr(d_ld["D_contact_n"]),
                        cum_D_contact_t_diff=repr(d_ld["D_contact_t"]), cum_W_drive_diff=repr(d_ld["W_drive"]),
                    ))
                cross_summary_rows.append(dict(
                    method="exact_cell_time", pair=f"{s1}_vs_{s2}", grid_index=g, case_id=cid,
                    n_points=st_ex["n_points"], t_min=st_ex["t_min"], t_max=st_ex["t_max"],
                    pos_rms_diff=repr(st_ex["pos_rms"]), pos_max_diff=repr(st_ex["pos_max"]),
                    vel_rms_diff=repr(st_ex["vel_rms"]), spin_rms_diff=repr(st_ex["spin_rms"]),
                    z_rms_diff=repr(st_ex["z_rms"]),
                    max_abs_cum_D_resp_diff=repr(led_max["D_resp"]),
                    max_abs_cum_D_contact_n_diff=repr(led_max["D_contact_n"]),
                    max_abs_cum_D_contact_t_diff=repr(led_max["D_contact_t"]),
                    max_abs_cum_W_drive_diff=repr(led_max["W_drive"]),
                ))

                # Auxiliary linear interpolation on accepted trajectory nodes (never used in solver)
                tr1 = run_tables_cache[r1_id]["tr"]
                tr2 = run_tables_cache[r2_id]["tr"]
                t1_nodes = [float(r["t"]) for r in tr1]
                t2_nodes = [float(r["t"]) for r in tr2]
                t_end_aux = min(t1_nodes[-1], t2_nodes[-1])
                n_aux = int(math.floor((t_end_aux - t0) / aux_dt + 1e-9))
                aux_tuples = []

                def interp_node(rows, ts, tq):
                    # binary search
                    lo, hi = 0, len(ts) - 1
                    if tq <= ts[0]:
                        return rows[0]
                    if tq >= ts[-1]:
                        return rows[-1]
                    while hi - lo > 1:
                        mid = (lo + hi) // 2
                        if ts[mid] <= tq:
                            lo = mid
                        else:
                            hi = mid
                    w = (tq - ts[lo]) / (ts[hi] - ts[lo]) if ts[hi] != ts[lo] else 0.0
                    out = {}
                    for kk in xk + vk + wk + zk:
                        out[kk] = str((1.0 - w) * fval(rows[lo], kk) + w * fval(rows[hi], kk))
                    return out

                for k2 in range(n_aux + 1):
                    tq = t0 + k2 * aux_dt
                    ra = interp_node(tr1, t1_nodes, tq)
                    rb = interp_node(tr2, t2_nodes, tq)
                    aux_tuples.append((tq, ra, rb))
                    cross_aux_rows.append(dict(
                        row_kind="aux_linear_interp", pair=f"{s1}_vs_{s2}", grid_index=g, case_id=cid,
                        t=repr(tq),
                        pos_max_diff=repr(max(abs(fval(ra, kk) - fval(rb, kk)) for kk in xk)),
                        z_rms_diff=repr(math.sqrt(sum((fval(ra, kk) - fval(rb, kk)) ** 2 for kk in zk) / 2.0)),
                    ))
                st_aux = acc_diff_stats(aux_tuples, is_aux=True)
                cross_rms_lookup[(s1, s2, g, cid, "aux")] = st_aux
                cross_summary_rows.append(dict(
                    method="aux_linear_interp", pair=f"{s1}_vs_{s2}", grid_index=g, case_id=cid,
                    n_points=st_aux["n_points"], t_min=st_aux["t_min"], t_max=st_aux["t_max"],
                    pos_rms_diff=repr(st_aux["pos_rms"]), pos_max_diff=repr(st_aux["pos_max"]),
                    vel_rms_diff=repr(st_aux["vel_rms"]), spin_rms_diff=repr(st_aux["spin_rms"]),
                    z_rms_diff=repr(st_aux["z_rms"]),
                    max_abs_cum_D_resp_diff="", max_abs_cum_D_contact_n_diff="",
                    max_abs_cum_D_contact_t_diff="", max_abs_cum_W_drive_diff="",
                ))

    # Finest-grid cross ratio
    fine_ratio_rows = []
    for cid in a005p["case_ids"]:
        b3 = cross_rms_lookup[("B", "C", 3, cid, "exact")]
        d23_b = float(conv_lookup[("B", cid)]["d_pos_23"])
        d23_c = float(conv_lookup[("C", cid)]["d_pos_23"])
        denom_pos = max(d23_b, d23_c, 1e-12)
        dz_b = float(conv_lookup[("B", cid)]["d_z_23"])
        dz_c = float(conv_lookup[("C", cid)]["d_z_23"])
        denom_z = max(dz_b, dz_c, 1e-12)
        fine_ratio_rows.append(dict(
            case_id=cid, n_exact_common_times=b3["n_points"],
            d_pos_cross_b3_c3=repr(b3["pos_rms"]), d_pos_self23_b=repr(d23_b), d_pos_self23_c=repr(d23_c),
            cross_over_self_pos_ratio=repr(b3["pos_rms"] / denom_pos),
            d_z_cross_b3_c3=repr(b3["z_rms"]), cross_over_self_z_ratio=repr(b3["z_rms"] / denom_z),
            note="Descriptive diagnostic; ratio near or below O(1-10) means cross-scheme difference comparable to remaining grid discretization differences."
        ))

    # --- Contact time comparison ---
    contact_time_rows = []
    for scheme in ("A", "B", "C"):
        for cid in a005p["case_ids"]:
            for ga, gb in ((1, 2), (2, 3)):
                ra_id = f"{scheme}_{cid}_g{ga}"
                rb_id = f"{scheme}_{cid}_g{gb}"
                ca = run_tables_cache[ra_id]["nc"]
                cb = run_tables_cache[rb_id]["nc"]
                res = match_crossings_by_dir(ca, cb)
                contact_time_rows.append(dict(
                    comparison_type="within_scheme_grids", scheme_pair=f"{scheme}_g{ga}_vs_g{gb}",
                    case_id=cid, both_completed=(all_core[ra_id]["status"] == "COMPLETED" and all_core[rb_id]["status"] == "COMPLETED"),
                    source="accepted_node_crossings", **res))
            # B vs C finest grids handled below

    for cid in a005p["case_ids"]:
        for g in (1, 3):
            ra_id = f"B_{cid}_g{g}"
            rb_id = f"C_{cid}_g{g}"
            res = match_crossings_by_dir(run_tables_cache[ra_id]["nc"], run_tables_cache[rb_id]["nc"])
            contact_time_rows.append(dict(
                comparison_type="cross_scheme_same_grid_index", scheme_pair=f"B_g{g}_vs_C_g{g}",
                case_id=cid, both_completed=(all_core[ra_id]["status"] == "COMPLETED" and all_core[rb_id]["status"] == "COMPLETED"),
                source="accepted_node_crossings", **res))

    # --- 10-item comparison tables ---
    case_scheme_10_rows = []
    for scheme in ("A", "B", "C"):
        for cid in a005p["case_ids"]:
            cores3 = [all_core[f"{scheme}_{cid}_g{g}"] for g in (1, 2, 3)]
            mets3 = [run_metrics[f"{scheme}_{cid}_g{g}"] for g in (1, 2, 3)]
            n_comp = sum(1 for c in cores3 if c["status"] == "COMPLETED")
            nf_cand_tot = sum(c["stats"]["n_newton_fail_candidates"] for c in cores3)
            nf_run_fail_cnt = sum(1 for c in cores3 if c["failure_reason"] == "newton_failure"
                                  or str(c["failure_reason"]).startswith("numerical_fault_newton"))
            rec_cells = sum(c["stats"]["n_cells_recovered_from_newton_failure"] for c in cores3)
            nf_depth_max = max(c["stats"]["max_nf_depth_attempted"] for c in cores3)
            ev_depth_max = max(c["stats"]["max_ev_depth_used"] for c in cores3)
            scr_depth_max = max(c["stats"]["max_scr_depth_attempted"] for c in cores3)
            min_ks = [c["stats"]["min_accepted_k"] for c in cores3 if math.isfinite(c["stats"]["min_accepted_k"])]
            min_k_min = min(min_ks) if min_ks else 0.0
            wall_tot = sum(c["wall_time_s"] for c in cores3)
            proc_tot = sum(c["process_time_s"] for c in cores3)
            solves_tot = sum(c["stats"]["n_solve_calls"] for c in cores3)
            iters_tot = sum(c["stats"]["n_newton_iters_all_calls"] for c in cores3)
            ne_rel_max = max(m["norm_e_resid_rel"] for m in mets3)
            rd_max = max(c["max_abs_R_disc_sub"] for c in cores3)
            energy_gate_names = {"norm_energy_identity_rel", "manuscript_1e3_energy_check", "max_abs_R_disc_sub", "max_pairing_resid_abs"}
            eng_gates_all_pass = all(
                r["passed"] for r in run_gate_rows
                if r["scheme"] == scheme and r["case_id"] == cid and r["gate_name"] in energy_gate_names
            )
            pd_max = max(m["p_drift_rel"] for m in mets3)
            ld_max = max(m["l_drift_rel"] for m in mets3)
            ma_ok = all(
                r["passed"] for r in run_gate_rows
                if r["scheme"] == scheme and r["case_id"] == cid and r["gate_name"] in ("momentum_drift_rel", "angular_drift_rel")
            )
            ct_sub = [r for r in contact_time_rows if r["comparison_type"] == "within_scheme_grids"
                      and r["scheme_pair"].startswith(scheme) and r["case_id"] == cid]
            ct_dts = [r["median_abs_dt"] for r in ct_sub if r["median_abs_dt"] is not None]
            ct_summary = "; ".join(
                f"g{r['scheme_pair'].split('_')[1][1:]}-{r['scheme_pair'].split('_')[3][1:]}:matched {r['matched_count']}/{r['n_list1']},med_dt={r['median_abs_dt']}"
                for r in ct_sub)
            cv = conv_lookup[(scheme, cid)]
            comp_phys_all = all(m["completed_and_physics_pass"] for m in mets3)
            all_t006_all = all(m["all_t006_style_gates_pass"] for m in mets3)
            prim_all = all(m["scheme_primary_run_pass"] for m in mets3)
            case_scheme_10_rows.append(dict(
                scheme=scheme, case_id=cid,
                item1_completed_grids=f"{n_comp}/3", item1_all_completed=(n_comp == 3),
                item2_failed_run_count=3 - n_comp, item2_newton_fail_candidates=nf_cand_tot,
                item2_terminal_newton_failed_runs=nf_run_fail_cnt,
                item3_cells_recovered_from_newton_failure=rec_cells,
                item4_max_nf_depth=nf_depth_max, item4_max_ev_depth=ev_depth_max, item4_max_scr_depth=scr_depth_max,
                item5_min_accepted_k=repr(min_k_min),
                item6_wall_time_s=repr(wall_tot), item6_process_time_s=repr(proc_tot),
                item6_n_solve_calls=solves_tot, item6_newton_iters_all_calls=iters_tot,
                item6_cost_note=("partial trajectory cost (Scheme A aborts early)" if (scheme == "A" and cid == "drive_near") else "full trajectory cost"),
                item7_max_norm_energy_rel=repr(ne_rel_max), item7_max_abs_R_disc_sub=repr(rd_max),
                item7_energy_gates_all_pass=eng_gates_all_pass,
                item8_max_p_drift_rel=repr(pd_max), item8_max_l_drift_rel=repr(ld_max),
                item8_momentum_angular_gates_pass=ma_ok,
                item9_contact_crossing_med_dt_max_over_pairs=(repr(max(ct_dts)) if ct_dts else ""),
                item9_contact_crossing_detail=ct_summary,
                item10_case_convergence_pass=cv["case_convergence_pass"],
                item10_d_pos_12=cv["d_pos_12"], item10_d_pos_23=cv["d_pos_23"],
                item10_d_z_12=cv["d_z_12"], item10_d_z_23=cv["d_z_23"],
                completed_and_physics_pass_all_runs=comp_phys_all,
                all_t006_style_gates_pass_all_runs=all_t006_all,
                scheme_primary_all_runs_pass=prim_all,
            ))

    # Compact 10-row overview table (all-cases summary + drive_near focus)
    cs10_map = {(r["scheme"], r["case_id"]): r for r in case_scheme_10_rows}
    overview_10 = []
    item_names = [
        (1, "full_trajectory_completion"),
        (2, "failure_counts_runs_and_newton_candidates"),
        (3, "recovery_count_cells_recovered_after_newton_failure"),
        (4, "max_subdivision_depths_nf_ev_scr"),
        (5, "min_actual_step_size_accepted_k"),
        (6, "total_cost_solves_iters_wall_time"),
        (7, "energy_balance_gates_and_residuals"),
        (8, "linear_and_angular_momentum_drift_gates"),
        (9, "contact_times_consistency_across_grids"),
        (10, "trajectory_halving_convergence_stability"),
    ]
    def format_item_text(inum, cid, r):
        if inum == 1:
            return f"{cid}:{r['item1_completed_grids']}"
        if inum == 2:
            return f"{cid}:runFail={r['item2_failed_run_count']},nfCand={r['item2_newton_fail_candidates']}"
        if inum == 3:
            return f"{cid}:{r['item3_cells_recovered_from_newton_failure']}"
        if inum == 4:
            return f"{cid}:nf{int(r['item4_max_nf_depth'])}/ev{int(r['item4_max_ev_depth'])}/scr{int(r['item4_max_scr_depth'])}"
        if inum == 5:
            return f"{cid}:{r['item5_min_accepted_k']}"
        if inum == 6:
            return f"{cid}:wall={float(r['item6_wall_time_s']):.2f}s,solves={r['item6_n_solve_calls']}"
        if inum == 7:
            return f"{cid}:ok={r['item7_energy_gates_all_pass']},maxRelE={float(r['item7_max_norm_energy_rel']):.2e}"
        if inum == 8:
            return f"{cid}:ok={r['item8_momentum_angular_gates_pass']},p={float(r['item8_max_p_drift_rel']):.1e},L={float(r['item8_max_l_drift_rel']):.1e}"
        if inum == 9:
            return f"{cid}:{r['item9_contact_crossing_med_dt_max_over_pairs']}"
        return f"{cid}:{r['item10_case_convergence_pass']}"

    for inum, iname in item_names:
        row = dict(item_id=inum, item_name=iname)
        for scheme in ("A", "B", "C"):
            all_txt_parts = [format_item_text(inum, cid, cs10_map[(scheme, cid)]) for cid in a005p["case_ids"]]
            row[f"scheme_{scheme}_all_cases"] = " | ".join(all_txt_parts)
            row[f"scheme_{scheme}_drive_near_detail"] = format_item_text(inum, "drive_near", cs10_map[(scheme, "drive_near")])
        overview_10.append(row)

    # Scheme overall flags
    scheme_summary = {}
    for scheme in ("A", "B", "C"):
        ids_s = [rid for rid in run_order if all_core[rid]["scheme"] == scheme]
        n_comp = sum(1 for rid in ids_s if all_core[rid]["status"] == "COMPLETED")
        n_cp = sum(1 for rid in ids_s if run_metrics[rid]["completed_and_physics_pass"])
        n_t6 = sum(1 for rid in ids_s if run_metrics[rid]["all_t006_style_gates_pass"])
        n_prim = sum(1 for rid in ids_s if run_metrics[rid]["scheme_primary_run_pass"])
        conv_all = all(conv_lookup[(scheme, cid)]["case_convergence_pass"] for cid in a005p["case_ids"])
        scheme_overall_pass = bool(n_prim == len(ids_s) and conv_all)
        scheme_summary[scheme] = dict(
            n_runs=len(ids_s), n_completed=n_comp, n_completed_and_physics_pass=n_cp,
            n_all_t006_style_gates_pass=n_t6, n_scheme_primary_run_pass=n_prim,
            all_cases_convergence_pass=conv_all, scheme_overall_pass=scheme_overall_pass,
        )

    # Cost ratios for reporting
    drive_near_cost = {}
    for scheme in ("A", "B", "C"):
        ids_dn = [f"{scheme}_drive_near_g{g}" for g in (1, 2, 3)]
        drive_near_cost[scheme] = dict(
            wall_time_s_sum=sum(all_core[r]["wall_time_s"] for r in ids_dn),
            n_solve_calls_sum=sum(all_core[r]["stats"]["n_solve_calls"] for r in ids_dn),
            t_reached_sum=sum(all_core[r]["t_reached"] for r in ids_dn),
            n_runs_completed=sum(1 for r in ids_dn if all_core[r]["status"] == "COMPLETED"),
        )
    b_cost_full = sum(all_core[f"B_drive_near_g{g}"]["wall_time_s"] for g in (1, 2, 3) if all_core[f"B_drive_near_g{g}"]["status"] == "COMPLETED")
    c_cost_full = sum(all_core[f"C_drive_near_g{g}"]["wall_time_s"] for g in (1, 2, 3) if all_core[f"C_drive_near_g{g}"]["status"] == "COMPLETED")
    b_solves_full = sum(all_core[f"B_drive_near_g{g}"]["stats"]["n_solve_calls"] for g in (1, 2, 3))
    c_solves_full = sum(all_core[f"C_drive_near_g{g}"]["stats"]["n_solve_calls"] for g in (1, 2, 3))
    cost_ratios = dict(
        drive_near_B_all3_completed=drive_near_cost["B"]["n_runs_completed"] == 3,
        drive_near_C_all3_completed=drive_near_cost["C"]["n_runs_completed"] == 3,
        drive_near_C_over_B_wall_ratio=(c_cost_full / b_cost_full if b_cost_full > 0 else None),
        drive_near_C_over_B_solve_calls_ratio=(c_solves_full / b_solves_full if b_solves_full > 0 else None),
    )

    # Write outputs
    write_csv_x("data/run_summaries_gates.csv",
                ["run_id", "scheme", "case_id", "grid_index", "dt_nom", "gate_name", "value", "limit", "comparator", "passed", "classification"],
                run_gate_rows)
    write_csv_x("data/cost_summary.csv", list(cost_rows[0].keys()), cost_rows)
    write_csv_x("data/convergence_table.csv", list(conv_rows[0].keys()), conv_rows)
    write_csv_x("data/cross_scheme_comparison.csv", list(cross_exact_rows[0].keys()) if cross_exact_rows else ["row_kind"], cross_exact_rows)
    write_csv_x("data/cross_scheme_dense_aux.csv", list(cross_aux_rows[0].keys()) if cross_aux_rows else ["row_kind"], cross_aux_rows)
    write_csv_x("data/cross_scheme_summary.csv", list(cross_summary_rows[0].keys()), cross_summary_rows)
    write_csv_x("data/cross_fine_ratio.csv", list(fine_ratio_rows[0].keys()), fine_ratio_rows)
    write_csv_x("data/contact_time_comparison.csv", list(contact_time_rows[0].keys()), contact_time_rows)
    write_csv_x("data/contact_events.csv",
                ["run_id", "scheme", "case_id", "grid_index", "event_kind", "threshold", "nominal_index",
                 "t_left", "t_right", "t_est", "bracket_width", "q_pre", "q_stage", "q_post", "direction", "termination_reason"],
                event_rows)
    write_csv_x("data/node_crossings.csv", list(nc_merged_rows[0].keys()) if nc_merged_rows else ["run_id"], nc_merged_rows)
    write_csv_x("data/scheme_a_vs_t006.csv", list(a_vs_t006_rows[0].keys()), a_vs_t006_rows)
    write_csv_x("data/case_scheme_10_metrics.csv", list(case_scheme_10_rows[0].keys()), case_scheme_10_rows)
    write_csv_x("data/comparison_10_metrics.csv", list(overview_10[0].keys()), overview_10)
    write_json_x("data/run_metrics.json", run_metrics)

    all_a_t6_exact = all(r["exact_pass"] for r in a_vs_t006_rows)
    summary_out = dict(
        program_label=a005p["label"],
        scope_note="Specialized two-particle time-integration verification on known historical failure case and regression cases; NOT full production solver acceptance.",
        n_runs_total=36,
        n_runs_completed=sum(1 for c in all_core.values() if c["status"] == "COMPLETED"),
        scheme_summary=scheme_summary,
        scheme_a_reproduces_t006_all12_exact=all_a_t6_exact,
        scheme_a_vs_t006_rows=a_vs_t006_rows,
        drive_near_cost=cost_rows and dict(
            A=drive_near_cost["A"], B=drive_near_cost["B"], C=drive_near_cost["C"], ratios=cost_ratios),
        cross_fine_ratio=fine_ratio_rows,
        convergence=conv_rows,
        first_failed_gates_sample=first_failed_gates,
        n_failed_gate_rows=sum(1 for r in run_gate_rows if not r["passed"]),
        t006_original_verdicts_preserved=dict(
            note="T006 a005 files untouched (sha256 verified); T006 drive_far -1e-8 gate and T006 all_pass=False are NOT changed by Scheme B/C or drive_far analysis.",
            t006_drive_far_minus_1e_8_gate_verdict="FAILED (preserved)"),
    )
    write_json_x("data/summary.json", summary_out)
    print("Analysis complete. n_completed=", summary_out["n_runs_completed"],
          "A_vs_T006_exact=", all_a_t6_exact, "scheme_summary=", scheme_summary, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
