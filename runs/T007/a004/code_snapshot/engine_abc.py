"""Schemes A/B/C engine for T007 a004.

Specialized verification of manuscript Time grids controls and Newton-failure
bisection on two-particle law D. NOT full production solver acceptance.

Physics, Newton solver, DG step and stage contact are called UNMODIFIED from
hash-verified T006 dg_solver.attempt_substep. Rejected candidates are never
committed to substeps CSV and never added to the energy ledger.
"""
import sys
sys.dont_write_bytecode = True

import csv
import time
from pathlib import Path

import numpy as np

from common_a004 import attempt_root, write_json_x
import time_grid_bounds as tb

SUB_FIELDS_BASE = [
    "sub_index", "nominal_index", "depth", "is_min_bracket", "t_start", "t_end", "k", "dt_nom",
    "u_stage", "p_bar0", "p_bar1", "d_pre", "d_stage", "d_post", "q_pre", "q_stage", "q_post", "wn_stage", "wt_norm_stage",
    "ke_tr_pre", "ke_tr_post", "ke_sp_pre", "ke_sp_post", "W_pre", "W_post",
    "Upair_pre", "Upair_post", "E_pre", "E_post", "delta_E",
    "W_drive", "D_resp", "D_contact_n", "D_contact_t", "D_contact_total", "P_proj",
    "R_disc", "work_scale", "dg_work_pair_resid", "damp_power_resid", "dw_work_err",
    "newton_iters", "newton_scaled_resid", "omega_loc", "lambda_loc", "k_omega", "k_lambda",
    "pred_rel_motion", "actual_rel_motion", "dP_norm", "dL_norm",
    "Px_pre", "Py_pre", "Pz_pre", "Px_post", "Py_post", "Pz_post",
    "Lx_pre", "Ly_pre", "Lz_pre", "Lx_post", "Ly_post", "Lz_post",
]
SUB_EXTRA = ["ev_depth", "nf_depth", "scr_depth", "cell_index",
             "an_k_omega_post_max", "an_k_lambda_post_max"]
SUB_FIELDS = SUB_FIELDS_BASE + SUB_EXTRA
NOM_FIELDS = [
    "nominal_index", "t_nom_start", "t_nom_end", "dt_nom", "q_pre_nom", "q_post_nom",
    "q_min_sub", "q_max_sub", "contact_pre_nom", "contact_post_nom",
    "n_substeps", "n_splits", "n_min_bracket_substeps", "min_k", "max_depth_used",
    "newton_iters_sum", "max_newton_scaled_resid", "R_disc_sum", "W_drive_sum",
    "D_resp_sum", "D_contact_n_sum", "D_contact_t_sum", "delta_E_sum", "status",
]
NS_FIELDS = ["nom_idx", "t", "x0_0", "x0_1", "x0_2", "x1_0", "x1_1", "x1_2",
             "v0_0", "v0_1", "v0_2", "v1_0", "v1_1", "v1_2",
             "w0_0", "w0_1", "w0_2", "w1_0", "w1_1", "w1_2", "z0", "z1",
             "E_tot", "Px", "Py", "Pz", "Lx", "Ly", "Lz"]
STATE_KEYS = [f"{nm}{pi}_{k}" for nm in ("x", "v", "w") for pi in range(2) for k in range(3)] + ["z0", "z1"]
CELL_FIELDS = [
    "cell_index", "t_cell_start", "t_cell_end", "t_actual_end", "dt_nom", "status",
    "q_pre_cell", "q_post_cell", "contact_pre_cell", "contact_post_cell",
    "n_substeps", "n_splits", "n_event_switch_splits", "n_min_bracket_substeps", "min_k", "max_depth_used",
    "newton_iters_sum", "max_newton_scaled_resid", "R_disc_sum", "W_drive_sum",
    "D_resp_sum", "D_contact_n_sum", "D_contact_t_sum", "delta_E_sum",
    "max_ev_depth_used", "max_nf_depth_used", "max_scr_depth_used",
    "newton_fail_candidates", "n_recovered_cell",
    "cum_R_disc", "cum_W_drive", "cum_D_resp", "cum_D_contact_n", "cum_D_contact_t", "cum_delta_E",
] + STATE_KEYS
REJ_FIELDS = [
    "reject_seq", "cell_index", "reject_stage", "newton_reason", "t_start", "t_end", "k",
    "ev_depth", "nf_depth", "scr_depth", "q_pre", "q_stage", "q_post", "n_iter", "scaled_resid",
    "reasons", "ratio_omega", "ratio_lambda", "ratio_rel_motion", "detail",
]
NCROSS_FIELDS = ["sub_index", "cell_index", "t_start", "t_end", "t_mid", "k",
                 "q_pre", "q_post", "direction"]


def clone_state(s):
    return dict(x=[np.array(s["x"][0], float).copy(), np.array(s["x"][1], float).copy()],
                v=[np.array(s["v"][0], float).copy(), np.array(s["v"][1], float).copy()],
                w=[np.array(s["w"][0], float).copy(), np.array(s["w"][1], float).copy()],
                z=[float(s["z"][0]), float(s["z"][1])])


def state_xyz_vals(st):
    out = {}
    for pi in range(2):
        for k in range(3):
            out[f"x{pi}_{k}"] = repr(float(st["x"][pi][k]))
            out[f"v{pi}_{k}"] = repr(float(st["v"][pi][k]))
            out[f"w{pi}_{k}"] = repr(float(st["w"][pi][k]))
        out[f"z{pi}"] = repr(float(st["z"][pi]))
    return out


def clean_for_csv(row):
    out = {}
    for k, v in row.items():
        if isinstance(v, bool):
            out[k] = "True" if v else "False"
        elif isinstance(v, float):
            out[k] = repr(v)
        elif v is None:
            out[k] = ""
        else:
            out[k] = v
    return out


def run_trajectory_scheme(scheme, cid, grid_index, k_cell, lims, case_j, pr, a003p, dg):
    """Run one scheme/case/grid trajectory and write raw CSV/JSON exclusively in a003."""
    if scheme not in ("A", "B", "C"):
        raise ValueError(f"unknown scheme {scheme}")
    csettings = a003p["common_solver"]
    settings = dict(pr["solver"])
    p = pr["physics"]
    if settings["newton_tol"] != csettings["newton_tol"] or settings["newton_tol"] != 1e-12:
        raise RuntimeError("Newton tolerance must stay at T006 1e-12")
    if settings["event_max_depth"] != csettings["event_max_depth"]:
        raise RuntimeError("event_max_depth mismatch")

    k_cell = float(k_cell)
    t0 = float(case_j["t0"])
    T = float(case_j["T"])
    N_nom = int(round((T - t0) / k_cell))
    if abs(N_nom * k_cell - (T - t0)) > 1e-14 * max(1.0, T):
        raise ValueError(f"T not integer multiple of k_cell: {T}, {k_cell}")

    event_max_depth = int(settings["event_max_depth"])
    nf_max = int(csettings["newton_extra_bisect_max"])
    scr_pow = int(csettings["screen_min_step_denom_power"])
    k_min_floor = k_cell / (2 ** scr_pow)

    case = dg.make_runtime_case(case_j, k_cell)
    c = case["c"]
    run_id = f"{scheme}_{cid}_g{grid_index}"
    prefix_rel = f"data/runs/{run_id}"
    root = attempt_root()
    (root / "data" / "runs").mkdir(parents=True, exist_ok=True)
    sub_path = root / f"{prefix_rel}_substeps.csv"
    tr_path = root / f"{prefix_rel}_trajectory.csv"
    nom_path = root / f"{prefix_rel}_nominal_steps.csv"
    ns_path = root / f"{prefix_rel}_nominal_states.csv"
    cells_path = root / f"{prefix_rel}_cells.csv"
    rej_path = root / f"{prefix_rel}_rejected.csv"
    nc_path = root / f"{prefix_rel}_node_crossings.csv"

    st_init = case_j["initial_state"]
    cur = clone_state(dict(x=st_init["x"], v=st_init["v"], w=st_init["w"], z=st_init["z"]))
    cur_t = float(t0)
    q_init0 = dg.stage_q_from_arrays(cur["x"][0], cur["x"][1], cur["z"][0], cur["z"][1], p)
    e_init_q = dg.node_quantities(cur["x"][0], cur["x"][1], cur["v"][0], cur["v"][1],
                                  cur["w"][0], cur["w"][1], cur["z"][0], cur["z"][1], c, p)

    sub_count = 0
    split_records = []
    nom_end_states = [(t0, clone_state(cur))]
    max_newton_resid = 0.0
    max_iters_used = 0
    sum_newton_iters = 0
    max_r_disc_abs = 0.0
    max_dg_pair_resid = 0.0
    max_damp_power_resid = 0.0
    max_dw_work_err = 0.0
    max_dP = 0.0
    max_dL = 0.0
    max_k_omega = 0.0
    max_k_lambda = 0.0
    max_pred_rel_motion = 0.0
    max_actual_rel_motion = 0.0
    min_d_nodes = float(np.linalg.norm(cur["x"][1] - cur["x"][0]))
    q_min_nodes = q_init0
    q_max_nodes = q_init0
    z_abs_max = max(abs(cur["z"][0]), abs(cur["z"][1]))
    ledger_tot = dict(R_disc=0.0, W_drive=0.0, D_resp=0.0, D_contact_n=0.0, D_contact_t=0.0,
                      delta_E_sum=0.0, abs_work_terms=0.0)
    cross_q1_events = []
    cross_cutoff_events = []
    failure_reason = None
    failure_detail = None
    n_min_bracket_total = 0
    n_nom_completed = 0
    reject_seq = 0

    stats = dict(
        n_solve_calls=0, n_newton_iters_all_calls=0, n_newton_iters_accepted=0,
        n_newton_fail_candidates=0, n_newton_bisect_splits=0, n_terminal_newton_faults=0,
        n_cells_with_newton_failure=0, n_cells_recovered_from_newton_failure=0,
        n_switch_split_candidates=0, n_kink_split_candidates=0,
        n_pre_screen_rejects=0, n_post_screen_rejects=0, n_domain_fault_candidates=0,
        max_nf_depth_attempted=0, max_nf_depth_accepted=0,
        max_ev_depth_used=0, max_ev_depth_attempted=0, max_scr_depth_attempted=0,
        min_accepted_k=float("inf"), min_attempted_k=float("inf"), min_newton_solve_k=float("inf"),
    )

    handles = []
    try:
        f_sub = open(sub_path, "x", newline="", encoding="ascii")
        handles.append(f_sub)
        f_tr = open(tr_path, "x", newline="", encoding="ascii")
        handles.append(f_tr)
        f_nom = open(nom_path, "x", newline="", encoding="ascii")
        handles.append(f_nom)
        f_ns = open(ns_path, "x", newline="", encoding="ascii")
        handles.append(f_ns)
        f_cells = open(cells_path, "x", newline="", encoding="ascii")
        handles.append(f_cells)
        f_rej = open(rej_path, "x", newline="", encoding="ascii")
        handles.append(f_rej)
        f_nc = open(nc_path, "x", newline="", encoding="ascii")
        handles.append(f_nc)
    except Exception:
        for h in handles:
            h.close()
        raise

    sub_fields = SUB_FIELDS
    init_tr_row = dg._initial_node_row(t0, cur, c, p)
    node_fields = list(init_tr_row.keys())
    w_sub = csv.DictWriter(f_sub, fieldnames=sub_fields, extrasaction="ignore")
    w_tr = csv.DictWriter(f_tr, fieldnames=node_fields, extrasaction="ignore")
    w_nom = csv.DictWriter(f_nom, fieldnames=NOM_FIELDS, extrasaction="ignore")
    w_ns = csv.DictWriter(f_ns, fieldnames=NS_FIELDS, extrasaction="ignore")
    w_cells = csv.DictWriter(f_cells, fieldnames=CELL_FIELDS, extrasaction="ignore")
    w_rej = csv.DictWriter(f_rej, fieldnames=REJ_FIELDS, extrasaction="ignore")
    w_nc = csv.DictWriter(f_nc, fieldnames=NCROSS_FIELDS, extrasaction="ignore")

    newton_failures_log = []

    def write_ns_row(nom_idx, t_node, st_n):
        nq = dg.node_quantities(st_n["x"][0], st_n["x"][1], st_n["v"][0], st_n["v"][1],
                                st_n["w"][0], st_n["w"][1], st_n["z"][0], st_n["z"][1], c, p)
        row = dict(nom_idx=nom_idx, t=repr(float(t_node)))
        row.update(state_xyz_vals(st_n))
        row.update(E_tot=repr(nq["e_tot"]), Px=repr(float(nq["P"][0])), Py=repr(float(nq["P"][1])),
                   Pz=repr(float(nq["P"][2])), Lx=repr(float(nq["L_tot"][0])),
                   Ly=repr(float(nq["L_tot"][1])), Lz=repr(float(nq["L_tot"][2])))
        w_ns.writerow(row)

    for wtr in (w_sub, w_tr, w_nom, w_ns, w_cells, w_rej, w_nc):
        wtr.writeheader()
    w_tr.writerow(init_tr_row)
    write_ns_row(0, t0, cur)
    init_cell_row = dict(cell_index=-1, t_cell_start=repr(t0), t_cell_end=repr(t0), t_actual_end=repr(t0),
                         dt_nom=repr(k_cell), status="INITIAL", q_pre_cell=repr(q_init0), q_post_cell=repr(q_init0),
                         contact_pre_cell=(q_init0 < 1.0), contact_post_cell=(q_init0 < 1.0),
                         n_substeps=0, n_splits=0, n_event_switch_splits=0, n_min_bracket_substeps=0,
                         min_k=0.0, max_depth_used=0, newton_iters_sum=0, max_newton_scaled_resid=0.0,
                         R_disc_sum=0.0, W_drive_sum=0.0, D_resp_sum=0.0, D_contact_n_sum=0.0,
                         D_contact_t_sum=0.0, delta_E_sum=0.0,
                         max_ev_depth_used=0, max_nf_depth_used=0, max_scr_depth_used=0,
                         newton_fail_candidates=0, n_recovered_cell=0,
                         cum_R_disc=0.0, cum_W_drive=0.0, cum_D_resp=0.0, cum_D_contact_n=0.0,
                         cum_D_contact_t=0.0, cum_delta_E=0.0)
    init_cell_row.update(state_xyz_vals(cur))
    w_cells.writerow(clean_for_csv(init_cell_row))
    f_tr.flush()

    def record_rejection(cell_index, reject_stage, t_s, dur, ev_d, nf_d, scr_d,
                         newton_reason="", n_iter="", scaled_resid="", q_pre="", q_stage="", q_post="",
                         reasons="", ratio_omega="", ratio_lambda="", ratio_rel_motion="", detail=""):
        nonlocal reject_seq
        reject_seq += 1
        w_rej.writerow(clean_for_csv(dict(
            reject_seq=reject_seq, cell_index=cell_index, reject_stage=reject_stage,
            newton_reason=newton_reason, t_start=t_s, t_end=t_s + dur, k=dur,
            ev_depth=ev_d, nf_depth=nf_d, scr_depth=scr_d, q_pre=q_pre, q_stage=q_stage, q_post=q_post,
            n_iter=n_iter, scaled_resid=scaled_resid, reasons=reasons,
            ratio_omega=ratio_omega, ratio_lambda=ratio_lambda, ratio_rel_motion=ratio_rel_motion,
            detail=detail,
        )))

    def set_fault(reason, detail):
        nonlocal failure_reason, failure_detail
        if failure_reason is None:
            failure_reason = reason
            failure_detail = detail

    def commit_leaf(res, t_start, duration, ev_d, nf_d, scr_d, cell_index, is_min_bracket,
                    an_om_post, an_la_post, cell_acc):
        nonlocal sub_count, sum_newton_iters, max_newton_resid, max_iters_used
        nonlocal max_r_disc_abs, max_dg_pair_resid, max_damp_power_resid, max_dw_work_err
        nonlocal max_dP, max_dL, max_k_omega, max_k_lambda
        nonlocal max_pred_rel_motion, max_actual_rel_motion
        nonlocal min_d_nodes, q_min_nodes, q_max_nodes, z_abs_max, n_min_bracket_total, cur_t
        sub_count += 1
        if is_min_bracket:
            n_min_bracket_total += 1
            cell_acc["n_min_br"] += 1
        st_p = res["state_p"]
        row = dict(res["row"])
        row["sub_index"] = sub_count
        row["nominal_index"] = cell_index
        row["depth"] = ev_d
        row["is_min_bracket"] = int(is_min_bracket)
        row["t_start"] = repr(float(t_start))
        row["t_end"] = repr(float(t_start + duration))
        row["k"] = repr(float(duration))
        row["dt_nom"] = repr(float(k_cell))
        row["ev_depth"] = ev_d
        row["nf_depth"] = nf_d
        row["scr_depth"] = scr_d
        row["cell_index"] = cell_index
        row["an_k_omega_post_max"] = an_om_post if an_om_post is not None else ""
        row["an_k_lambda_post_max"] = an_la_post if an_la_post is not None else ""
        for key in list(row.keys()):
            if isinstance(row[key], float):
                row[key] = repr(row[key])
        w_sub.writerow(row)
        t_end_val = t_start + duration
        tr_row = dg._initial_node_row(t_end_val, st_p, c, p)
        tr_row["sub_index"] = sub_count
        tr_row["t"] = repr(float(t_end_val))
        w_tr.writerow(tr_row)
        cell_acc["rows"].append(row)

        cell_acc["acc"]["R_disc"] += float(row["R_disc"])
        cell_acc["acc"]["W_drive"] += float(row["W_drive"])
        cell_acc["acc"]["D_resp"] += float(row["D_resp"])
        cell_acc["acc"]["D_contact_n"] += float(row["D_contact_n"])
        cell_acc["acc"]["D_contact_t"] += float(row["D_contact_t"])
        cell_acc["acc"]["delta_E"] += float(row["delta_E"])
        cell_acc["iters_sum"] += int(row["newton_iters"])
        cell_acc["max_resid"] = max(cell_acc["max_resid"], float(row["newton_scaled_resid"]))
        cell_acc["max_ev_acc"] = max(cell_acc["max_ev_acc"], ev_d)
        cell_acc["max_nf_acc"] = max(cell_acc["max_nf_acc"], nf_d)
        cell_acc["max_scr_acc"] = max(cell_acc["max_scr_acc"], scr_d)

        stats["n_newton_iters_accepted"] += int(row["newton_iters"])
        stats["max_nf_depth_accepted"] = max(stats["max_nf_depth_accepted"], nf_d)
        stats["max_ev_depth_used"] = max(stats["max_ev_depth_used"], ev_d)
        stats["min_accepted_k"] = min(stats["min_accepted_k"], duration)

        sum_newton_iters += int(row["newton_iters"])
        max_newton_resid = max(max_newton_resid, float(row["newton_scaled_resid"]))
        max_iters_used = max(max_iters_used, int(row["newton_iters"]))
        max_r_disc_abs = max(max_r_disc_abs, abs(float(row["R_disc"])))
        max_dg_pair_resid = max(max_dg_pair_resid, abs(float(row["dg_work_pair_resid"])))
        max_damp_power_resid = max(max_damp_power_resid, abs(float(row["damp_power_resid"])))
        max_dw_work_err = max(max_dw_work_err, abs(float(row["dw_work_err"])))
        max_dP = max(max_dP, float(row["dP_norm"]))
        max_dL = max(max_dL, float(row["dL_norm"]))
        max_k_omega = max(max_k_omega, float(row["k_omega"]))
        max_k_lambda = max(max_k_lambda, float(row["k_lambda"]))
        max_pred_rel_motion = max(max_pred_rel_motion, float(row["pred_rel_motion"]))
        max_actual_rel_motion = max(max_actual_rel_motion, float(row["actual_rel_motion"]))
        d_now = float(np.linalg.norm(st_p["x"][1] - st_p["x"][0]))
        min_d_nodes = min(min_d_nodes, d_now)
        q_post_f = float(row["q_post"])
        q_min_nodes = min(q_min_nodes, q_post_f, float(row["q_stage"]))
        q_max_nodes = max(q_max_nodes, q_post_f, float(row["q_stage"]))
        z_abs_max = max(z_abs_max, abs(st_p["z"][0]), abs(st_p["z"][1]))
        for k_acc, k_row in (("R_disc", "R_disc"), ("W_drive", "W_drive"), ("D_resp", "D_resp"),
                             ("D_contact_n", "D_contact_n"), ("D_contact_t", "D_contact_t")):
            ledger_tot[k_acc] += float(row[k_row])
        ledger_tot["delta_E_sum"] += float(row["delta_E"])
        ledger_tot["abs_work_terms"] += (abs(float(row["W_drive"])) + float(row["D_resp"])
                                         + float(row["D_contact_n"]) + float(row["D_contact_t"]))
        cur_t = t_start + duration

        if (float(row["q_pre"]) < 1.0) != (q_post_f < 1.0):
            direc = "down" if (q_post_f < 1.0) else "up"
            nc_row = dict(sub_index=sub_count, cell_index=cell_index, t_start=t_start, t_end=t_end_val,
                          t_mid=0.5 * (t_start + t_end_val), k=duration,
                          q_pre=float(row["q_pre"]), q_post=q_post_f, direction=direc)
            w_nc.writerow(clean_for_csv(nc_row))
        return st_p

    def solve_interval(state_start, t_start, duration, ev_d, nf_d, scr_d, cell_index, cell_acc):
        stats["min_attempted_k"] = min(stats["min_attempted_k"], duration)
        stats["max_ev_depth_attempted"] = max(stats["max_ev_depth_attempted"], ev_d)
        stats["max_scr_depth_attempted"] = max(stats["max_scr_depth_attempted"], scr_d)
        cell_acc["max_nf_used"] = max(cell_acc["max_nf_used"], nf_d)
        cell_acc["max_ev_used"] = max(cell_acc["max_ev_used"], ev_d)
        cell_acc["max_scr_used"] = max(cell_acc["max_scr_used"], scr_d)

        # 1. Pre-screen (Scheme C only)
        if scheme == "C":
            b_pre = tb.analytic_bounds(state_start["x"][0], state_start["x"][1],
                                       state_start["z"][0], state_start["z"][1], c, p, c[0][0], c[1][0])
            k_om_pre = duration * b_pre["omega_loc"]
            k_la_pre = duration * b_pre["lambda_loc"]
            v_diff = np.asarray(state_start["v"][1], float) - np.asarray(state_start["v"][0], float)
            pred_rm_pre = duration * float(np.linalg.norm(v_diff))
            if (k_om_pre > lims["lim_omega"] or k_la_pre > lims["lim_lambda"]
                    or pred_rm_pre >= lims["lim_rel_motion"]):
                stats["n_pre_screen_rejects"] += 1
                record_rejection(cell_index, "pre_screen", t_start, duration, ev_d, nf_d, scr_d,
                                 q_pre=b_pre["q"],
                                 ratio_omega=k_om_pre / lims["lim_omega"],
                                 ratio_lambda=k_la_pre / lims["lim_lambda"],
                                 ratio_rel_motion=pred_rm_pre / lims["lim_rel_motion"])
                if 0.5 * duration < k_min_floor:
                    set_fault("local_screen_fault_at_min_substep",
                              dict(kind="local_screen_fault_at_min_substep", screen_stage="pre_screen",
                                   t_start=t_start, k=duration, ev_depth=ev_d, nf_depth=nf_d, scr_depth=scr_d))
                    return ("FAULT", state_start)
                half = duration / 2.0
                cell_acc["splits"] += 1
                cell_acc["n_splits_screen"] += 1
                split_records.append(dict(nominal_index=cell_index, reasons="pre_screen_split"))
                left = solve_interval(state_start, t_start, half, ev_d, nf_d, scr_d + 1, cell_index, cell_acc)
                if left[0] != "OK":
                    return left
                return solve_interval(left[1], t_start + half, half, ev_d, nf_d, scr_d + 1, cell_index, cell_acc)

        # 2. Candidate solve (unmodified T006 attempt_substep)
        case_local = dict(case)
        case_local["dt_nom_current"] = k_cell
        stats["n_solve_calls"] += 1
        stats["min_newton_solve_k"] = min(stats["min_newton_solve_k"], duration)
        res = dg.attempt_substep(state_start, t_start, duration, case_local, p, settings)
        if res.get("accepted"):
            stats["n_newton_iters_all_calls"] += int(res["row"]["newton_iters"])
        elif res.get("kind") == "newton_failure":
            stats["n_newton_iters_all_calls"] += int(res.get("n_iter", 0))

        # 3. Non-converged candidate
        if not res.get("accepted"):
            kind = res.get("kind", "unknown")
            if kind == "newton_failure":
                stats["n_newton_fail_candidates"] += 1
                cell_acc["newton_fail"] += 1
                record_rejection(cell_index, "newton_failure", t_start, duration, ev_d, nf_d, scr_d,
                                 newton_reason=res.get("newton_reason"), n_iter=res.get("n_iter", ""),
                                 scaled_resid=res.get("scaled_resid", ""), q_pre=res.get("q_pre", ""))
                newton_failures_log.append(dict(cell_index=cell_index, t_start=t_start, k=duration,
                                                ev_depth=ev_d, nf_depth=nf_d, scr_depth=scr_d,
                                                newton_reason=res.get("newton_reason"),
                                                n_iter=res.get("n_iter"), scaled_resid=res.get("scaled_resid"),
                                                q_pre=res.get("q_pre")))
                if scheme == "A":
                    stats["n_terminal_newton_faults"] += 1
                    set_fault("newton_failure",
                              dict(kind="newton_failure", newton_reason=res.get("newton_reason"),
                                   scaled_resid=res.get("scaled_resid"), n_iter=res.get("n_iter"),
                                   t_start=t_start, k=duration, q_pre=res.get("q_pre"),
                                   ev_depth=ev_d, nf_depth=nf_d, scr_depth=scr_d))
                    return ("FAULT", state_start)
                if nf_d >= nf_max:
                    stats["n_terminal_newton_faults"] += 1
                    set_fault("numerical_fault_newton_after_16_extra_bisections",
                              dict(kind="newton_failure", newton_reason=res.get("newton_reason"),
                                   scaled_resid=res.get("scaled_resid"), n_iter=res.get("n_iter"),
                                   t_start=t_start, k=duration, q_pre=res.get("q_pre"),
                                   ev_depth=ev_d, nf_depth=nf_d, scr_depth=scr_d))
                    return ("FAULT", state_start)
                stats["n_newton_bisect_splits"] += 1
                cell_acc["splits"] += 1
                cell_acc["n_splits_newton"] += 1
                split_records.append(dict(nominal_index=cell_index, reasons="newton_failure_bisect"))
                half = duration / 2.0
                left = solve_interval(state_start, t_start, half, ev_d, nf_d + 1, scr_d, cell_index, cell_acc)
                if left[0] != "OK":
                    return left
                return solve_interval(left[1], t_start + half, half, ev_d, nf_d + 1, scr_d, cell_index, cell_acc)
            stats["n_domain_fault_candidates"] += 1
            record_rejection(cell_index, kind, t_start, duration, ev_d, nf_d, scr_d,
                             q_pre=res.get("q_pre", ""))
            set_fault(kind, dict(kind=kind, t_start=t_start, k=duration, q_pre=res.get("q_pre"),
                                 d_plus=res.get("d_plus"), z_abs_max=res.get("z_abs_max"),
                                 ev_depth=ev_d, nf_depth=nf_d, scr_depth=scr_d))
            return ("FAULT", state_start)

        # 4. Exact command kink split
        reasons = list(res["reasons"])
        if "command_kink" in reasons:
            for tk in case["u_kinks"]:
                if t_start + 1e-15 < tk < t_start + duration - 1e-15:
                    if ev_d >= event_max_depth + 20:
                        record_rejection(cell_index, "kink_split", t_start, duration, ev_d, nf_d, scr_d,
                                         q_pre=res["q_pre"], q_stage=res["q_stage"], q_post=res["q_post"],
                                         reasons="command_kink")
                        set_fault("command_kink_split_fault",
                                  dict(kind="command_kink_split_fault", t_start=t_start, duration=duration))
                        return ("FAULT", state_start)
                    stats["n_kink_split_candidates"] += 1
                    record_rejection(cell_index, "kink_split", t_start, duration, ev_d, nf_d, scr_d,
                                     q_pre=res["q_pre"], q_stage=res["q_stage"], q_post=res["q_post"],
                                     reasons="command_kink")
                    split_records.append(dict(nominal_index=cell_index, t_start=t_start, t_end=t_start + duration,
                                              duration=duration, depth=ev_d, reasons="command_kink",
                                              q_pre=res["q_pre"], q_stage=res["q_stage"], q_post=res["q_post"]))
                    cell_acc["splits"] += 1
                    t_kink = tk
                    left = solve_interval(state_start, t_start, t_kink - t_start, ev_d + 1, nf_d, scr_d,
                                          cell_index, cell_acc)
                    if left[0] != "OK":
                        return left
                    return solve_interval(left[1], t_kink, (t_start + duration) - t_kink, ev_d + 1, nf_d, scr_d,
                                          cell_index, cell_acc)

        # 5. Contact/cutoff switch split
        switch_reasons = [r for r in reasons if r != "command_kink"]
        if switch_reasons and ev_d < event_max_depth:
            stats["n_switch_split_candidates"] += 1
            record_rejection(cell_index, "event_switch_split", t_start, duration, ev_d, nf_d, scr_d,
                             q_pre=res["q_pre"], q_stage=res["q_stage"], q_post=res["q_post"],
                             reasons=";".join(switch_reasons))
            split_records.append(dict(nominal_index=cell_index, t_start=t_start, t_end=t_start + duration,
                                      duration=duration, depth=ev_d, reasons=";".join(switch_reasons),
                                      q_pre=res["q_pre"], q_stage=res["q_stage"], q_post=res["q_post"]))
            cell_acc["splits"] += 1
            cell_acc["n_splits_ev"] += 1
            half = duration / 2.0
            left = solve_interval(state_start, t_start, half, ev_d + 1, nf_d, scr_d, cell_index, cell_acc)
            if left[0] != "OK":
                return left
            return solve_interval(left[1], t_start + half, half, ev_d + 1, nf_d, scr_d, cell_index, cell_acc)

        is_min_bracket = 1 if (switch_reasons and ev_d >= event_max_depth) else 0

        # 6. Post-accept local screen re-check (Scheme C only)
        an_om_post = None
        an_la_post = None
        if scheme == "C":
            st_p = res["state_p"]
            x0m = np.asarray(state_start["x"][0], float)
            x1m = np.asarray(state_start["x"][1], float)
            x0p = np.asarray(st_p["x"][0], float)
            x1p = np.asarray(st_p["x"][1], float)
            x0b = 0.5 * (x0m + x0p)
            x1b = 0.5 * (x1m + x1p)
            zb0 = 0.5 * (float(state_start["z"][0]) + float(st_p["z"][0]))
            zb1 = 0.5 * (float(state_start["z"][1]) + float(st_p["z"][1]))
            b_st = tb.analytic_bounds(x0b, x1b, zb0, zb1, c, p, c[0][0], c[1][0])
            b_po = tb.analytic_bounds(x0p, x1p, float(st_p["z"][0]), float(st_p["z"][1]), c, p, c[0][0], c[1][0])
            an_om_post = duration * max(b_st["omega_loc"], b_po["omega_loc"])
            an_la_post = duration * max(b_st["lambda_loc"], b_po["lambda_loc"])
            t006_k_om = float(res["row"]["k_omega"])
            t006_k_la = float(res["row"]["k_lambda"])
            vb0 = 0.5 * (np.asarray(state_start["v"][0], float) + np.asarray(st_p["v"][0], float))
            vb1 = 0.5 * (np.asarray(state_start["v"][1], float) + np.asarray(st_p["v"][1], float))
            rel_post = max(duration * float(np.linalg.norm(vb1 - vb0)),
                           float(np.linalg.norm((x1p - x0p) - (x1m - x0m))))
            ok_om = (an_om_post <= lims["lim_omega"]) and (t006_k_om <= lims["lim_omega"])
            ok_la = (an_la_post <= lims["lim_lambda"]) and (t006_k_la <= lims["lim_lambda"])
            ok_rm = rel_post < lims["lim_rel_motion"]
            if not (ok_om and ok_la and ok_rm):
                stats["n_post_screen_rejects"] += 1
                record_rejection(cell_index, "post_screen", t_start, duration, ev_d, nf_d, scr_d,
                                 q_pre=res["q_pre"], q_stage=res["q_stage"], q_post=res["q_post"],
                                 ratio_omega=an_om_post / lims["lim_omega"],
                                 ratio_lambda=an_la_post / lims["lim_lambda"],
                                 ratio_rel_motion=rel_post / lims["lim_rel_motion"],
                                 detail=f"t006_k_om={t006_k_om};t006_k_la={t006_k_la}")
                if 0.5 * duration < k_min_floor:
                    set_fault("local_screen_fault_at_min_substep",
                              dict(kind="local_screen_fault_at_min_substep", screen_stage="post_screen",
                                   t_start=t_start, k=duration, ev_depth=ev_d, nf_depth=nf_d, scr_depth=scr_d))
                    return ("FAULT", state_start)
                half = duration / 2.0
                cell_acc["splits"] += 1
                cell_acc["n_splits_screen"] += 1
                split_records.append(dict(nominal_index=cell_index, reasons="post_screen_split"))
                left = solve_interval(state_start, t_start, half, ev_d, nf_d, scr_d + 1, cell_index, cell_acc)
                if left[0] != "OK":
                    return left
                return solve_interval(left[1], t_start + half, half, ev_d, nf_d, scr_d + 1, cell_index, cell_acc)

        # 7. Commit leaf
        st_next = commit_leaf(res, t_start, duration, ev_d, nf_d, scr_d, cell_index, is_min_bracket,
                              an_om_post, an_la_post, cell_acc)
        return ("OK", st_next)

    t_wall0 = time.perf_counter()
    t_proc0 = time.process_time()
    try:
        for n_nom in range(N_nom):
            t_nom0 = t0 + n_nom * k_cell
            t_nom1 = t0 + (n_nom + 1) * k_cell
            q_pre_nom = dg.stage_q_from_arrays(cur["x"][0], cur["x"][1], cur["z"][0], cur["z"][1], p)
            sub_count_before = sub_count
            splits_before = len(split_records)
            min_br_before = n_min_bracket_total
            cell_acc = dict(acc=dict(R_disc=0.0, W_drive=0.0, D_resp=0.0, D_contact_n=0.0,
                                     D_contact_t=0.0, delta_E=0.0),
                            rows=[], splits=0, n_splits_ev=0, n_splits_newton=0, n_splits_screen=0,
                            newton_fail=0, n_min_br=0, iters_sum=0, max_resid=0.0,
                            max_ev_acc=0, max_nf_acc=0, max_scr_acc=0,
                            max_ev_used=0, max_nf_used=0, max_scr_used=0)

            outcome = solve_interval(cur, t_nom0, k_cell, 0, 0, 0, n_nom, cell_acc)
            cur = outcome[1]
            q_post_nom = dg.stage_q_from_arrays(cur["x"][0], cur["x"][1], cur["z"][0], cur["z"][1], p)
            q_sub_vals = [float(r["q_post"]) for r in cell_acc["rows"]] or [q_pre_nom]
            if cell_acc["rows"]:
                q_sub_vals += [float(r["q_stage"]) for r in cell_acc["rows"]]
            n_sub_nom = sub_count - sub_count_before
            n_split_nom = len(split_records) - splits_before
            n_minbr_nom = n_min_bracket_total - min_br_before
            min_k_nom = min([float(r["k"]) for r in cell_acc["rows"]]) if cell_acc["rows"] else 0.0
            max_dep_nom = max([int(r["depth"]) for r in cell_acc["rows"]]) if cell_acc["rows"] else 0
            nom_iters_nom = sum(int(r["newton_iters"]) for r in cell_acc["rows"])
            nom_maxres_nom = max([float(r["newton_scaled_resid"]) for r in cell_acc["rows"]]) if cell_acc["rows"] else 0.0
            cell_ok = (outcome[0] == "OK")
            nominal_status = "OK" if cell_ok else "FAILED"
            acc_nom = cell_acc["acc"]

            nom_row = dict(nominal_index=n_nom, t_nom_start=repr(float(t_nom0)), t_nom_end=repr(float(t_nom1)),
                           dt_nom=repr(float(k_cell)), q_pre_nom=repr(float(q_pre_nom)), q_post_nom=repr(float(q_post_nom)),
                           q_min_sub=repr(float(min(q_sub_vals))), q_max_sub=repr(float(max(q_sub_vals))),
                           contact_pre_nom=(q_pre_nom < 1.0), contact_post_nom=(q_post_nom < 1.0),
                           n_substeps=n_sub_nom, n_splits=n_split_nom, n_min_bracket_substeps=n_minbr_nom,
                           min_k=repr(float(min_k_nom)), max_depth_used=max_dep_nom, newton_iters_sum=nom_iters_nom,
                           max_newton_scaled_resid=repr(float(nom_maxres_nom)),
                           R_disc_sum=repr(float(acc_nom["R_disc"])), W_drive_sum=repr(float(acc_nom["W_drive"])),
                           D_resp_sum=repr(float(acc_nom["D_resp"])), D_contact_n_sum=repr(float(acc_nom["D_contact_n"])),
                           D_contact_t_sum=repr(float(acc_nom["D_contact_t"])), delta_E_sum=repr(float(acc_nom["delta_E"])),
                           status=nominal_status)
            w_nom.writerow(nom_row)

            n_cells_with_nf_delta = 1 if cell_acc["newton_fail"] > 0 else 0
            n_recovered_delta = 1 if (cell_acc["newton_fail"] > 0 and cell_ok) else 0
            stats["n_cells_with_newton_failure"] += n_cells_with_nf_delta
            stats["n_cells_recovered_from_newton_failure"] += n_recovered_delta
            if cell_ok:
                cur_t = t_nom1
                n_nom_completed = n_nom + 1
                nom_end_states.append((t_nom1, clone_state(cur)))
                write_ns_row(n_nom + 1, t_nom1, cur)
            cell_row = dict(cell_index=n_nom, t_cell_start=repr(float(t_nom0)), t_cell_end=repr(float(t_nom1)),
                            t_actual_end=repr(float(cur_t)), dt_nom=repr(float(k_cell)), status=nominal_status,
                            q_pre_cell=repr(float(q_pre_nom)), q_post_cell=repr(float(q_post_nom)),
                            contact_pre_cell=(q_pre_nom < 1.0), contact_post_cell=(q_post_nom < 1.0),
                            n_substeps=n_sub_nom, n_splits=n_split_nom,
                            n_event_switch_splits=cell_acc["n_splits_ev"], n_min_bracket_substeps=n_minbr_nom,
                            min_k=repr(float(min_k_nom)), max_depth_used=max_dep_nom,
                            newton_iters_sum=cell_acc["iters_sum"], max_newton_scaled_resid=repr(cell_acc["max_resid"]),
                            R_disc_sum=repr(float(acc_nom["R_disc"])), W_drive_sum=repr(float(acc_nom["W_drive"])),
                            D_resp_sum=repr(float(acc_nom["D_resp"])), D_contact_n_sum=repr(float(acc_nom["D_contact_n"])),
                            D_contact_t_sum=repr(float(acc_nom["D_contact_t"])), delta_E_sum=repr(float(acc_nom["delta_E"])),
                            max_ev_depth_used=cell_acc["max_ev_acc"], max_nf_depth_used=cell_acc["max_nf_acc"],
                            max_scr_depth_used=cell_acc["max_scr_acc"],
                            newton_fail_candidates=cell_acc["newton_fail"], n_recovered_cell=n_recovered_delta,
                            cum_R_disc=repr(ledger_tot["R_disc"]), cum_W_drive=repr(ledger_tot["W_drive"]),
                            cum_D_resp=repr(ledger_tot["D_resp"]), cum_D_contact_n=repr(ledger_tot["D_contact_n"]),
                            cum_D_contact_t=repr(ledger_tot["D_contact_t"]), cum_delta_E=repr(ledger_tot["delta_E_sum"]))
            cell_row.update(state_xyz_vals(cur))
            w_cells.writerow(clean_for_csv(cell_row))

            for h in handles:
                h.flush()

            # Localized q=1 and cutoff events (exact T006 flag logic)
            if n_minbr_nom > 0:
                for r in cell_acc["rows"]:
                    if int(r["is_min_bracket"]) == 1:
                        tl, tr = float(r["t_start"]), float(r["t_end"])
                        for ev_list, thr in ((cross_q1_events, 1.0), (cross_cutoff_events, 1.0 + p["delta"])):
                            qp, qs, qo = float(r["q_pre"]), float(r["q_stage"]), float(r["q_post"])
                            flags = (qp < thr, qs < thr, qo < thr)
                            if thr > 1.1:
                                flags = (qp >= thr, qs >= thr, qo >= thr)
                            if not (flags[0] == flags[1] == flags[2]):
                                if (not qp < thr) and (qo < thr):
                                    direc = "down"
                                elif (qp < thr) and (not qo < thr):
                                    direc = "up"
                                else:
                                    direc = "stage_excursion_endpoints_same_side"
                                ev_list.append(dict(nominal_index=n_nom, t_left=repr(tl), t_right=repr(tr),
                                                    t_est=repr(0.5 * (tl + tr)), bracket_width=repr(tr - tl),
                                                    q_pre=repr(qp), q_stage=repr(qs), q_post=repr(qo),
                                                    direction=direc,
                                                    n_substeps_in_nominal=n_sub_nom,
                                                    n_splits_in_nominal=n_split_nom,
                                                    termination_reason="bracketed_to_min_substep_accepted"))
            if not cell_ok:
                break

        final_q = dg.node_quantities(cur["x"][0], cur["x"][1], cur["v"][0], cur["v"][1],
                                     cur["w"][0], cur["w"][1], cur["z"][0], cur["z"][1], c, p)
        status = "COMPLETED" if failure_reason is None else "FAILED"
        t_reached = cur_t
        max_p_drift = 0.0
        max_l_drift = 0.0
        P0 = e_init_q["P"]
        L0 = e_init_q["L_tot"]
        for _, st_k in nom_end_states:
            nq = dg.node_quantities(st_k["x"][0], st_k["x"][1], st_k["v"][0], st_k["v"][1],
                                    st_k["w"][0], st_k["w"][1], st_k["z"][0], st_k["z"][1], c, p)
            max_p_drift = max(max_p_drift, float(np.linalg.norm(nq["P"] - P0)))
            max_l_drift = max(max_l_drift, float(np.linalg.norm(nq["L_tot"] - L0)))
        final_state_clean = dict(x=[[float(v) for v in cur["x"][0]], [float(v) for v in cur["x"][1]]],
                                 v=[[float(v) for v in cur["v"][0]], [float(v) for v in cur["v"][1]]],
                                 w=[[float(v) for v in cur["w"][0]], [float(v) for v in cur["w"][1]]],
                                 z=[float(cur["z"][0]), float(cur["z"][1])])

        stats["n_accepted_substeps"] = sub_count
        summary = dict(
            program_label=a003p["label"],
            scheme=scheme, case_id=cid, grid_index=grid_index,
            dt_nom=k_cell, k_cell=k_cell, c_lims=lims, T_nom=T, t_reached=t_reached,
            n_nominal_planned=N_nom, n_nominal_completed=n_nom_completed,
            n_cells_planned=N_nom, n_cells_completed=n_nom_completed,
            n_substeps=sub_count, n_splits=len(split_records), n_min_bracket_total=n_min_bracket_total,
            status=status, failure_reason=failure_reason, failure_detail=failure_detail,
            initial_E=e_init_q["e_tot"], final_E=final_q["e_tot"],
            delta_E_endpoints=final_q["e_tot"] - e_init_q["e_tot"],
            ledger_totals=ledger_tot,
            R_disc_sum_substeps=(ledger_tot["delta_E_sum"] - (ledger_tot["W_drive"] - ledger_tot["D_resp"]
                                                             - ledger_tot["D_contact_n"] - ledger_tot["D_contact_t"])),
            ledger_identity_gap=(final_q["e_tot"] - e_init_q["e_tot"]) - (ledger_tot["W_drive"] - ledger_tot["D_resp"]
                                                                          - ledger_tot["D_contact_n"] - ledger_tot["D_contact_t"]),
            total_abs_work=ledger_tot["abs_work_terms"],
            max_abs_R_disc_sub=max_r_disc_abs, max_newton_scaled_resid=max_newton_resid,
            max_newton_iters_used=max_iters_used, sum_newton_iters=sum_newton_iters,
            max_dg_work_pair_resid=max_dg_pair_resid, max_damp_power_resid=max_damp_power_resid,
            max_dw_work_err=max_dw_work_err, max_dP_per_sub=max_dP, max_dL_per_sub=max_dL,
            P_init=[float(v) for v in e_init_q["P"]], P_final=[float(v) for v in final_q["P"]],
            L_init=[float(v) for v in e_init_q["L_tot"]], L_final=[float(v) for v in final_q["L_tot"]],
            max_norm_P_drift_from_init=max_p_drift, max_norm_L_drift_from_init=max_l_drift,
            min_d_nodes=min_d_nodes, q_min_nodes=q_min_nodes, q_max_nodes=q_max_nodes,
            z_abs_max=z_abs_max, max_k_omega=max_k_omega, max_k_lambda=max_k_lambda,
            max_pred_rel_motion=max_pred_rel_motion, max_actual_rel_motion=max_actual_rel_motion,
            n_cross_q1=len(cross_q1_events), n_cross_cutoff=len(cross_cutoff_events),
            n_cross_q1_down=sum(1 for e in cross_q1_events if e["direction"] == "down"),
            n_cross_q1_up=sum(1 for e in cross_q1_events if e["direction"] == "up"),
            cross_q1_events=cross_q1_events, cross_cutoff_events=cross_cutoff_events,
            final_state=final_state_clean,
            stats=stats,
        )
    finally:
        for h in handles:
            if not h.closed:
                h.close()

    wall_time_s = time.perf_counter() - t_wall0
    process_time_s = time.process_time() - t_proc0
    summary["wall_time_s"] = wall_time_s
    summary["process_time_s"] = process_time_s
    write_json_x(prefix_rel + "_summary_core.json", summary)
    write_json_x(prefix_rel + "_newton_failures.json", newton_failures_log)
    return summary
