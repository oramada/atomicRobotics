"""Three-particle scheme-C trajectory engine for T008 Layer 2.

Uses physics3.attempt_substep3 (21-unknown implicit midpoint / pairwise discrete
gradient) with the T007 scheme-C time control adapted to all three pairs:
pre-screen analytic local bounds -> solve -> command kink split -> contact/cutoff
switch split -> post-screen analytic local bounds -> commit leaf.

Rejected candidates never change state or enter the energy ledger. Recorded
per-pair transition events are bracketed to max event depth (min bracket) and
store pre/stage/post states, concurrent pair status and counter context.
"""
import sys
sys.dont_write_bytecode = True

import csv
import math
import time
from pathlib import Path

import numpy as np

from common_t008 import attempt_root, write_json_x
import physics3

PAIRS = physics3.PAIRS_FWD
PAIR_IDS = physics3.PAIR_IDS


def friction_rate_bound3(x, z, v, w, c, p):
    """Local velocity-dependent dissipative rate bound Lambda_f [1/s].

    Derived from the formal friction law. For each incident pair,
    kf = mu*N/sqrt(|wt|^2+eps^2), kappa = 1/m_i + 1/m_j + |abi|^2/I_i + |abj|^2/I_j,
    normal damping term cnd*(1/m_i + 1/m_j) if q<1 and wn<0.
    Returns max_i sum_{j incident to i} R_ij.
    """
    h = p["h"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    m = p["rho"] * vol
    I = 0.4 * m * h * h
    cn = 0.5 * h * h * math.sqrt(p["rho"] * p["K"])
    mu = p["mu"]
    eps = p["epsilon"]
    inc = [0.0, 0.0, 0.0]
    for (i, j), pid in zip(PAIRS, PAIR_IDS):
        sc = physics3.stage_contact_pair(x[i], x[j], z[i], z[j], v[i], v[j],
                                         w[i], w[j], p, True)
        q = float(sc["q"])
        if q >= 1.0:
            continue
        N = float(sc["n_load"])
        wt2 = float(sc["wt2"])
        kf = mu * N / math.sqrt(wt2 + eps * eps)
        ri = float(np.linalg.norm(sc["abi"]))
        rj = float(np.linalg.norm(sc["abj"]))
        kappa = 1.0 / m + 1.0 / m + ri * ri / I + rj * rj / I
        cnd = cn if float(sc["wn"]) < 0.0 else 0.0
        rate = kf * kappa + cnd * (2.0 / m)
        inc[i] += rate
        inc[j] += rate
    return max(inc)

META_FIELDS = ["sub_index", "nominal_index", "cell_index", "is_min_bracket",
               "ev_depth", "nf_depth", "scr_depth", "an_k_omega_post_max",
               "an_k_lambda_post_max"]

PAIR_ROW_KEYS = []
for _p in PAIR_IDS:
    PAIR_ROW_KEYS += ["d_pre_" + _p, "d_stage_" + _p, "d_post_" + _p,
                      "q_pre_" + _p, "q_stage_" + _p, "q_post_" + _p,
                      "wn_stage_" + _p, "wt_norm_stage_" + _p,
                      "D_cn_" + _p, "D_ct_" + _p, "pred_rel_" + _p, "actual_rel_" + _p]

ROW_KEYS = [
    "t_start", "t_end", "k", "dt_nom", "u_stage", "p_bar0", "p_bar1", "p_bar2",
    "q_pre_min", "q_stage_min", "q_post_min", "d_pre_min", "d_stage_min", "d_post_min",
    "ke_tr_pre", "ke_tr_post", "ke_sp_pre", "ke_sp_post", "W_pre", "W_post",
    "Upair_pre", "Upair_post", "E_pre", "E_post", "delta_E",
    "W_drive", "W_drive_0", "W_drive_1", "W_drive_2",
    "D_resp", "D_resp_0", "D_resp_1", "D_resp_2",
    "D_contact_n", "D_contact_t", "D_contact_total", "P_proj",
    "R_disc", "work_scale", "dg_work_pair_resid", "damp_power_resid", "dw_work_err",
    "net_stage_force_norm", "net_stage_torque_norm",
    "newton_iters", "newton_scaled_resid",
    "omega_loc", "lambda_loc", "k_omega", "k_lambda",
    "omega_loc_post", "lambda_loc_post", "k_omega_post", "k_lambda_post",
    "omega_loc_screen_stage", "pred_rel_motion", "actual_rel_motion", "dP_norm", "dL_norm",
    "Px_pre", "Py_pre", "Pz_pre", "Px_post", "Py_post", "Pz_post",
    "Lx_pre", "Ly_pre", "Lz_pre", "Lx_post", "Ly_post", "Lz_post",
] + PAIR_ROW_KEYS
SUB_FIELDS = META_FIELDS + ROW_KEYS + ["fr_rate_stage", "k_fr_stage", "k_fr_post_max"]

STATE_COLS = []
for _nm in ("x", "v", "w"):
    for _pi in range(3):
        for _k in range(3):
            STATE_COLS.append("%s%d_%d" % (_nm, _pi, _k))
STATE_COLS += ["z0", "z1", "z2"]

REJ_FIELDS = ["reject_seq", "cell_index", "reject_stage", "newton_reason", "t_start", "t_end", "k",
              "ev_depth", "nf_depth", "scr_depth", "q_pre_min", "q_stage_min", "q_post_min",
              "n_iter", "scaled_resid", "reasons", "ratio_omega", "ratio_lambda",
              "ratio_rel_motion", "detail"]

CELL_FIELDS = ["cell_index", "t_cell_start", "t_cell_end", "t_actual_end", "dt_nom", "status",
               "q_pre_min", "q_post_min", "n_substeps", "n_splits_total", "n_event_switch_splits",
               "n_newton_bisect_splits", "n_screen_splits", "n_kink_splits",
               "n_min_bracket_substeps", "min_k", "max_depth_used",
               "max_ev_depth_used", "max_nf_depth_used", "max_scr_depth_used",
               "max_ev_depth_attempted", "max_nf_depth_attempted", "max_scr_depth_attempted",
               "newton_iters_sum", "max_newton_scaled_resid",
               "R_disc_sum", "W_drive_sum", "D_resp_sum", "D_contact_n_sum", "D_contact_t_sum",
               "delta_E_sum", "newton_fail_candidates", "n_recovered_cell",
               "cum_R_disc", "cum_W_drive", "cum_D_resp", "cum_D_contact_n", "cum_D_contact_t",
               "cum_delta_E"] + STATE_COLS

TRAJ_FIELDS = ["sub_index", "cell_index", "t", "E_tot", "ke_tr", "ke_sp", "w_pot", "u_pair",
               "Px", "Py", "Pz", "Lx", "Ly", "Lz", "q_min", "d_min"] + STATE_COLS

NS_FIELDS = ["nom_idx", "t", "E_tot", "Px", "Py", "Pz", "Lx", "Ly", "Lz"] + STATE_COLS


def classify_event(kind, below):
    b0, b1, b2 = below
    if (not b0) and b2:
        direction = "down"
    elif b0 and (not b2):
        direction = "up"
    else:
        direction = "stage_excursion_endpoints_same_side"
    if kind == "contact":
        if direction == "down":
            ev_type = "contact_entry"
        elif direction == "up":
            ev_type = "contact_exit"
        else:
            ev_type = "contact_stage_excursion"
    else:
        if direction == "down":
            ev_type = "cutoff_entry"
        elif direction == "up":
            ev_type = "cutoff_exit"
        else:
            ev_type = "cutoff_stage_excursion"
    return direction, ev_type


def make_u_fn(spec):
    typ = spec["type"]
    if typ == "const":
        val = float(spec["value"])
        return lambda t: val
    if typ == "ramp_hold":
        u_max = float(spec["u_max"])
        slew = float(spec["slew"])
        t_kink = float(spec["t_kink"])
        hold = min(u_max, slew * t_kink)
        def fn(t):
            if t <= 0.0:
                return 0.0
            if t < t_kink:
                return min(u_max, slew * t)
            return hold
        return fn
    raise ValueError("unknown u_spec type " + str(typ))


def make_runtime_case(case_j, k_cell):
    po = case_j.get("pair_order", "fwd")
    if po == "fwd":
        pair_order = physics3.PAIRS_FWD
    elif po == "rev":
        pair_order = physics3.PAIRS_REV
    else:
        pair_order = tuple((int(a), int(b)) for a, b in po)
    c = np.asarray(case_j["c"], float).reshape(3, 4)
    gamma = np.asarray(case_j["gamma"], float).reshape(3)
    return dict(c=c, gamma=gamma, u_fn=make_u_fn(case_j["u_spec"]),
                u_kinks=[float(v) for v in case_j.get("u_kinks", [])],
                dissipation_enabled=bool(case_j.get("dissipation_enabled", True)),
                pair_order=pair_order, dt_nom_current=float(k_cell))


def state_np(st):
    return dict(x=np.asarray(st["x"], float).reshape(3, 3),
                v=np.asarray(st["v"], float).reshape(3, 3),
                w=np.asarray(st["w"], float).reshape(3, 3),
                z=np.asarray(st["z"], float).reshape(3))


def clone_state(s):
    return dict(x=np.array(s["x"], float).copy(), v=np.array(s["v"], float).copy(),
                w=np.array(s["w"], float).copy(), z=np.array(s["z"], float).copy())


def state_json(s):
    return dict(x=[[float(x) for x in row] for row in np.asarray(s["x"], float)],
                v=[[float(x) for x in row] for row in np.asarray(s["v"], float)],
                w=[[float(x) for x in row] for row in np.asarray(s["w"], float)],
                z=[float(x) for x in np.asarray(s["z"], float)])


def state_cols_dict(st):
    out = {}
    for nm in ("x", "v", "w"):
        arr = np.asarray(st[nm], float)
        for pi in range(3):
            for k in range(3):
                out["%s%d_%d" % (nm, pi, k)] = float(arr[pi, k])
    zz = np.asarray(st["z"], float)
    out["z0"] = float(zz[0])
    out["z1"] = float(zz[1])
    out["z2"] = float(zz[2])
    return out


def clean_row(row):
    out = {}
    for k, v in row.items():
        if isinstance(v, (bool, np.bool_)):
            out[k] = "True" if bool(v) else "False"
        elif v is None:
            out[k] = ""
        elif isinstance(v, (float, np.floating)):
            out[k] = repr(float(v))
        elif isinstance(v, (int, np.integer)):
            out[k] = str(int(v))
        else:
            out[k] = str(v)
    return out


def scalar_of(x):
    if isinstance(x, (np.floating, np.integer, np.bool_)):
        return x.item()
    return x


def max_rel_speed_pairs(state):
    return max(float(np.linalg.norm(state["v"][j] - state["v"][i])) for (i, j) in PAIRS)


def max_pair_distance_change_pairs(state_a, state_b):
    return max(float(np.linalg.norm((state_b["x"][j] - state_b["x"][i]) - (state_a["x"][j] - state_a["x"][i])))
               for (i, j) in PAIRS)


def pair_q_and_d(state, p):
    qs = {}
    ds = {}
    for (i, j), pid in zip(PAIRS, PAIR_IDS):
        d = float(np.linalg.norm(state["x"][j] - state["x"][i]))
        s = p["h"] * math.exp(p["lambda"] * float(state["z"][i])) + \
            p["h"] * math.exp(p["lambda"] * float(state["z"][j]))
        ds[pid] = d
        qs[pid] = d / s
    return qs, ds


def run_trajectory_c(run_id, grid_index, k_cell, lims, case_j, pr, label="", attempt_fn=None,
                     save_csv=True):
    """Run one scheme-C three-particle trajectory and write all raw outputs exclusively.

    attempt_fn defaults to physics3.attempt_substep3; tests may inject a wrapper.
    lims must contain lim_omega, lim_lambda, lim_rel_motion.
    """
    if attempt_fn is None:
        attempt_fn = physics3.attempt_substep3
    p = pr["physics"]
    settings = dict(pr["solver"])
    if abs(float(settings["newton_tol"]) - 1e-12) > 1e-15:
        raise RuntimeError("Newton tol must remain 1e-12")
    csettings = pr.get("common_solver", {})
    nf_max = int(csettings.get("newton_extra_bisect_max", 16))
    scr_pow = int(csettings.get("screen_min_step_denom_power", 20))
    event_max_depth = int(settings["event_max_depth"])
    k_cell = float(k_cell)
    t0 = float(case_j.get("t0", 0.0))
    T = float(case_j["T"])
    N_nom = int(round((T - t0) / k_cell))
    if abs(N_nom * k_cell - (T - t0)) > 1e-12 * max(1.0, abs(T)):
        raise ValueError("T is not an integer multiple of k_cell")
    k_min_floor = k_cell / (2 ** scr_pow)
    lim_omega = float(lims["lim_omega"])
    lim_lambda = float(lims["lim_lambda"])
    lim_rel = float(lims["lim_rel_motion"])

    case = make_runtime_case(case_j, k_cell)
    c = case["c"]
    delta = p["delta"]

    root = attempt_root()
    runs_dir = root / "data" / "runs"
    if save_csv:
        runs_dir.mkdir(parents=True, exist_ok=True)
    prefix = "data/runs/" + run_id

    st0 = state_np(case_j["initial_state"])
    cur = clone_state(st0)
    cur_t = float(t0)
    for (i, j) in PAIRS:
        d0 = float(np.linalg.norm(cur["x"][j] - cur["x"][i]))
        if d0 < 1.4 * p["h"]:
            raise ValueError("initial core separation violation")

    init_q = physics3.node_quantities3(cur["x"], cur["v"], cur["w"], cur["z"], c, p)
    q_init, d_init = pair_q_and_d(cur, p)

    handles = []
    writers = {}
    if save_csv:
        paths = {
            "sub": root / (prefix + "_substeps.csv"),
            "traj": root / (prefix + "_trajectory.csv"),
            "ns": root / (prefix + "_nominal_states.csv"),
            "cells": root / (prefix + "_cells.csv"),
            "rej": root / (prefix + "_rejected.csv"),
        }
        field_map = {"sub": SUB_FIELDS, "traj": TRAJ_FIELDS, "ns": NS_FIELDS,
                     "cells": CELL_FIELDS, "rej": REJ_FIELDS}
        try:
            for key in ("sub", "traj", "ns", "cells", "rej"):
                fh = open(paths[key], "x", newline="", encoding="ascii")
                handles.append(fh)
                w = csv.DictWriter(fh, fieldnames=field_map[key], extrasaction="ignore",
                                   lineterminator="\n")
                w.writeheader()
                writers[key] = w
        except Exception:
            for h in handles:
                if not h.closed:
                    h.close()
            raise

    stats = dict(
        n_solve_calls=0, n_newton_iters_all_calls=0, n_newton_iters_accepted=0,
        n_newton_fail_candidates=0, n_newton_bisect_splits=0, n_terminal_newton_faults=0,
        n_cells_with_newton_failure=0, n_cells_recovered_from_newton_failure=0,
        n_switch_split_candidates=0, n_kink_split_candidates=0,
        n_pre_screen_rejects=0, n_post_screen_rejects=0, n_domain_fault_candidates=0,
        max_nf_depth_attempted=0, max_nf_depth_accepted=0, max_nf_depth_failed_candidate=0,
        max_ev_depth_used=0, max_ev_depth_attempted=0, max_scr_depth_attempted=0,
        max_scr_depth_accepted=0,
        min_accepted_k=float("inf"), min_attempted_k=float("inf"),
        min_newton_solve_k=float("inf"), n_accepted_substeps=0,
        n_screen_bisect_splits=0, n_total_splits=0,
        n_friction_pre_rejects=0, n_friction_post_rejects=0, n_friction_splits=0)

    agg = dict(
        max_newton_resid=0.0, max_iters_used=0, sum_newton_iters=0,
        max_abs_R_disc=0.0, max_abs_dg_pair_resid=0.0, max_abs_damp_power_resid=0.0,
        max_abs_dw_work_err=0.0, max_dP_per_sub=0.0, max_dL_per_sub=0.0,
        max_k_omega=0.0, max_k_lambda=0.0, max_k_omega_post=0.0, max_k_lambda_post=0.0,
        max_fr_rate_stage=0.0, max_k_friction=0.0,
        max_pred_rel_motion=0.0, max_actual_rel_motion=0.0,
        min_d_nodes=float("inf"), q_min_nodes=float("inf"), q_max_nodes=-float("inf"),
        z_abs_max=0.0, max_speed=0.0, max_spin=0.0,
        max_simultaneous_contact_pairs=0, n_steps_ge2_contact=0, n_steps_all3_contact=0,
        n_steps_any_friction=0, min_D_resp_step=float("inf"), min_D_cn_pair=float("inf"),
        min_D_ct_pair=float("inf"), n_steps=0)
    ledger = dict(W_drive=0.0, D_resp=0.0, D_contact_n=0.0, D_contact_t=0.0,
                  delta_E_sum=0.0, abs_work_terms=0.0)
    per_particle = dict(W_drive=[0.0, 0.0, 0.0], W_drive_pos=[0.0, 0.0, 0.0],
                        W_drive_neg=[0.0, 0.0, 0.0], D_resp=[0.0, 0.0, 0.0])
    step_agg = dict(W_drive_pos=0.0, W_drive_neg=0.0)
    pair_totals = {}
    for pid in PAIR_IDS:
        pair_totals[pid] = dict(D_cn=0.0, D_ct=0.0, contact_steps=0, friction_steps=0,
                                contact_entries=0, contact_exits=0, contact_excursions=0,
                                cutoff_entries=0, cutoff_exits=0, cutoff_excursions=0,
                                max_wt_slip=0.0, max_wn_abs=0.0, min_d=float("inf"),
                                min_q=float("inf"), max_q=-float("inf"))

    for pid in PAIR_IDS:
        agg["min_d_nodes"] = min(agg["min_d_nodes"], d_init[pid])
        agg["q_min_nodes"] = min(agg["q_min_nodes"], q_init[pid])
        agg["q_max_nodes"] = max(agg["q_max_nodes"], q_init[pid])
        pair_totals[pid]["min_d"] = min(pair_totals[pid]["min_d"], d_init[pid])
        pair_totals[pid]["min_q"] = min(pair_totals[pid]["min_q"], q_init[pid])
        pair_totals[pid]["max_q"] = max(pair_totals[pid]["max_q"], q_init[pid])
    agg["z_abs_max"] = max(abs(float(v)) for v in cur["z"])

    events = []
    split_records = []
    reject_seq = [0]
    newton_failures = []
    failure_reason = [None]
    failure_detail = [None]
    sub_count = [0]
    n_min_bracket_total = [0]
    cur_t = [float(t0)]
    n_cells_with_nf = 0
    n_cells_recovered = 0
    max_p_drift = 0.0
    max_l_drift = 0.0
    P0 = init_q["P"].copy()
    L0 = init_q["L_tot"].copy()

    def write_ns_row(nom_idx, t_node, st_n):
        if not save_csv:
            return
        nq = physics3.node_quantities3(st_n["x"], st_n["v"], st_n["w"], st_n["z"], c, p)
        qs, ds = pair_q_and_d(st_n, p)
        row = dict(nom_idx=nom_idx, t=float(t_node), E_tot=float(nq["e_tot"]),
                   Px=float(nq["P"][0]), Py=float(nq["P"][1]), Pz=float(nq["P"][2]),
                   Lx=float(nq["L_tot"][0]), Ly=float(nq["L_tot"][1]), Lz=float(nq["L_tot"][2]))
        row.update(state_cols_dict(st_n))
        writers["ns"].writerow(clean_row(row))

    write_ns_row(0, t0, cur)

    def record_rejection(cell_index, reject_stage, t_s, dur, ev_d, nf_d, scr_d,
                         newton_reason="", n_iter="", scaled_resid="", q_pre="", q_stage="",
                         q_post="", reasons="", ratio_omega="", ratio_lambda="",
                         ratio_rel_motion="", detail=""):
        reject_seq[0] += 1
        if not save_csv:
            return
        row = dict(reject_seq=reject_seq[0], cell_index=cell_index, reject_stage=reject_stage,
                   newton_reason=newton_reason, t_start=float(t_s), t_end=float(t_s + dur),
                   k=float(dur), ev_depth=int(ev_d), nf_depth=int(nf_d), scr_depth=int(scr_d),
                   q_pre_min=q_pre, q_stage_min=q_stage, q_post_min=q_post,
                   n_iter=n_iter, scaled_resid=scaled_resid, reasons=reasons,
                   ratio_omega=ratio_omega, ratio_lambda=ratio_lambda,
                   ratio_rel_motion=ratio_rel_motion, detail=detail)
        writers["rej"].writerow(clean_row(row))

    def set_fault(reason, detail):
        if failure_reason[0] is None:
            failure_reason[0] = reason
            failure_detail[0] = detail

    def commit_leaf(res, state_start, t_start, duration, ev_d, nf_d, scr_d, cell_index,
                    is_min_bracket, an_om_post, an_la_post, cell_acc):
        sub_count[0] += 1
        stats["n_accepted_substeps"] += 1
        stats["min_accepted_k"] = min(stats["min_accepted_k"], duration)
        stats["max_nf_depth_accepted"] = max(stats["max_nf_depth_accepted"], nf_d)
        stats["max_ev_depth_used"] = max(stats["max_ev_depth_used"], ev_d)
        stats["max_scr_depth_accepted"] = max(stats["max_scr_depth_accepted"], scr_d)
        if is_min_bracket:
            n_min_bracket_total[0] += 1
            cell_acc["n_min_br"] += 1

        st_p = clone_state(res["state_p"])
        row = dict(res["row"])
        row["dt_nom"] = float(k_cell)
        row["sub_index"] = sub_count[0]
        row["nominal_index"] = cell_index
        row["cell_index"] = cell_index
        row["is_min_bracket"] = int(is_min_bracket)
        row["ev_depth"] = ev_d
        row["nf_depth"] = nf_d
        row["scr_depth"] = scr_d
        row["an_k_omega_post_max"] = an_om_post if an_om_post is not None else ""
        row["an_k_lambda_post_max"] = an_la_post if an_la_post is not None else ""
        row_c = {k: scalar_of(v) for k, v in row.items()}
        if save_csv:
            writers["sub"].writerow(clean_row(row_c))

        # trajectory node row
        nq = physics3.node_quantities3(st_p["x"], st_p["v"], st_p["w"], st_p["z"], c, p)
        qs, ds = pair_q_and_d(st_p, p)
        if save_csv:
            trow = dict(sub_index=sub_count[0], cell_index=cell_index,
                        t=float(t_start + duration), E_tot=float(nq["e_tot"]),
                        ke_tr=float(nq["ke_tr"]), ke_sp=float(nq["ke_sp"]),
                        w_pot=float(nq["w_pot"]), u_pair=float(nq["u_pair"]),
                        Px=float(nq["P"][0]), Py=float(nq["P"][1]), Pz=float(nq["P"][2]),
                        Lx=float(nq["L_tot"][0]), Ly=float(nq["L_tot"][1]),
                        Lz=float(nq["L_tot"][2]),
                        q_min=float(min(qs.values())), d_min=float(min(ds.values())))
            trow.update(state_cols_dict(st_p))
            writers["traj"].writerow(clean_row(trow))

        # ledger and aggregates
        r = lambda key: float(row[key])
        ledger["W_drive"] += r("W_drive")
        ledger["D_resp"] += r("D_resp")
        ledger["D_contact_n"] += r("D_contact_n")
        ledger["D_contact_t"] += r("D_contact_t")
        ledger["delta_E_sum"] += r("delta_E")
        ledger["abs_work_terms"] += (abs(r("W_drive")) + r("D_resp")
                                     + r("D_contact_n") + r("D_contact_t"))
        wstep = r("W_drive")
        if wstep >= 0.0:
            step_agg["W_drive_pos"] += wstep
        else:
            step_agg["W_drive_neg"] += wstep
        for i in range(3):
            wi = r("W_drive_%d" % i)
            per_particle["W_drive"][i] += wi
            if wi >= 0.0:
                per_particle["W_drive_pos"][i] += wi
            else:
                per_particle["W_drive_neg"][i] += wi
            per_particle["D_resp"][i] += r("D_resp_%d" % i)

        agg["n_steps"] += 1
        agg["max_newton_resid"] = max(agg["max_newton_resid"], r("newton_scaled_resid"))
        agg["max_iters_used"] = max(agg["max_iters_used"], int(row["newton_iters"]))
        agg["sum_newton_iters"] += int(row["newton_iters"])
        agg["max_abs_R_disc"] = max(agg["max_abs_R_disc"], abs(r("R_disc")))
        agg["max_abs_dg_pair_resid"] = max(agg["max_abs_dg_pair_resid"],
                                           abs(r("dg_work_pair_resid")))
        agg["max_abs_damp_power_resid"] = max(agg["max_abs_damp_power_resid"],
                                              abs(r("damp_power_resid")))
        agg["max_abs_dw_work_err"] = max(agg["max_abs_dw_work_err"], abs(r("dw_work_err")))
        agg["max_dP_per_sub"] = max(agg["max_dP_per_sub"], r("dP_norm"))
        agg["max_dL_per_sub"] = max(agg["max_dL_per_sub"], r("dL_norm"))
        agg["max_k_omega"] = max(agg["max_k_omega"], r("k_omega"))
        agg["max_k_lambda"] = max(agg["max_k_lambda"], r("k_lambda"))
        agg["max_k_omega_post"] = max(agg["max_k_omega_post"], r("k_omega_post"))
        agg["max_k_lambda_post"] = max(agg["max_k_lambda_post"], r("k_lambda_post"))
        agg["max_fr_rate_stage"] = max(agg["max_fr_rate_stage"], r("fr_rate_stage"))
        agg["max_k_friction"] = max(agg["max_k_friction"], r("k_fr_stage"), r("k_fr_post_max"))
        agg["max_pred_rel_motion"] = max(agg["max_pred_rel_motion"], r("pred_rel_motion"))
        agg["max_actual_rel_motion"] = max(agg["max_actual_rel_motion"],
                                           r("actual_rel_motion"))
        agg["min_D_resp_step"] = min(agg["min_D_resp_step"], r("D_resp"))
        for i in range(3):
            vv = float(np.linalg.norm(st_p["v"][i]))
            ww = float(np.linalg.norm(st_p["w"][i]))
            agg["max_speed"] = max(agg["max_speed"], vv)
            agg["max_spin"] = max(agg["max_spin"], ww)
        agg["z_abs_max"] = max(agg["z_abs_max"],
                               max(abs(float(v)) for v in st_p["z"]),
                               max(abs(float(v)) for v in state_start["z"]),
                               max(abs(float(v)) for v in res["diag"]["zb"]))

        n_contact_now = 0
        for pid in PAIR_IDS:
            qpre = r("q_pre_" + pid)
            qst = r("q_stage_" + pid)
            qpo = r("q_post_" + pid)
            dpre = r("d_pre_" + pid)
            dst = r("d_stage_" + pid)
            dpo = r("d_post_" + pid)
            dc_n = r("D_cn_" + pid)
            dc_t = r("D_ct_" + pid)
            agg["min_D_cn_pair"] = min(agg["min_D_cn_pair"], dc_n)
            agg["min_D_ct_pair"] = min(agg["min_D_ct_pair"], dc_t)
            agg["min_d_nodes"] = min(agg["min_d_nodes"], dpre, dst, dpo)
            agg["q_min_nodes"] = min(agg["q_min_nodes"], qpre, qst, qpo)
            agg["q_max_nodes"] = max(agg["q_max_nodes"], qpre, qst, qpo)
            pt = pair_totals[pid]
            pt["D_cn"] += dc_n
            pt["D_ct"] += dc_t
            pt["min_d"] = min(pt["min_d"], dpre, dst, dpo)
            pt["min_q"] = min(pt["min_q"], qpre, qst, qpo)
            pt["max_q"] = max(pt["max_q"], qpre, qst, qpo)
            wt = r("wt_norm_stage_" + pid)
            wn = r("wn_stage_" + pid)
            pt["max_wt_slip"] = max(pt["max_wt_slip"], wt)
            pt["max_wn_abs"] = max(pt["max_wn_abs"], abs(wn))
            if qst < 1.0:
                pt["contact_steps"] += 1
                n_contact_now += 1
                if dc_t > 0.0:
                    pt["friction_steps"] += 1
            if dc_t > 0.0:
                agg["n_steps_any_friction"] += 0  # aggregated once per step below
        if any(r("D_ct_" + pid) > 0.0 for pid in PAIR_IDS):
            agg["n_steps_any_friction"] += 1
        agg["max_simultaneous_contact_pairs"] = max(agg["max_simultaneous_contact_pairs"],
                                                    n_contact_now)
        if n_contact_now >= 2:
            agg["n_steps_ge2_contact"] += 1
        if n_contact_now == 3:
            agg["n_steps_all3_contact"] += 1

        # event detection: inconsistent threshold flags across pre/stage/post
        inconsistent = []
        for pid in PAIR_IDS:
            qtr = (r("q_pre_" + pid), r("q_stage_" + pid), r("q_post_" + pid))
            for thr, kind in ((1.0, "contact"), (1.0 + delta, "cutoff")):
                below = (qtr[0] < thr, qtr[1] < thr, qtr[2] < thr)
                if not (below[0] == below[1] == below[2]):
                    inconsistent.append(dict(pid=pid, kind=kind, thr=thr,
                                             below=below, q=qtr))
        if is_min_bracket and inconsistent:
            t_end = float(t_start + duration)
            pre_state = state_json(state_start)
            stage_state = state_json(dict(x=res["diag"]["xb"], v=res["diag"]["vb"],
                                          w=res["diag"]["wb"], z=res["diag"]["zb"]))
            post_state = state_json(st_p)
            for item in inconsistent:
                pid = item["pid"]
                kind = item["kind"]
                b0, b1, b2 = item["below"]
                direction, ev_type = classify_event(kind, (b0, b1, b2))
                other_pids = []
                for it2 in inconsistent:
                    if it2["pid"] != pid and it2["pid"] not in other_pids:
                        other_pids.append(it2["pid"])
                other_status = {}
                for op in PAIR_IDS:
                    other_status[op] = dict(q_pre=r("q_pre_" + op),
                                            q_stage=r("q_stage_" + op),
                                            q_post=r("q_post_" + op),
                                            thresholds_inconsistent=[
                                                it2["kind"] for it2 in inconsistent
                                                if it2["pid"] == op])
                ev = dict(
                    event_index=len(events) + 1,
                    pair_id=pid,
                    pair_particles=list(PAIRS[PAIR_IDS.index(pid)]),
                    threshold=item["thr"],
                    threshold_kind=kind,
                    event_type=ev_type,
                    direction=direction,
                    nominal_index=cell_index,
                    t_left=float(t_start),
                    t_right=t_end,
                    t_est=0.5 * (float(t_start) + t_end),
                    bracket_width=float(duration),
                    k_leaf=float(duration),
                    q_pre=item["q"][0],
                    q_stage=item["q"][1],
                    q_post=item["q"][2],
                    d_pre=r("d_pre_" + pid),
                    d_stage=r("d_stage_" + pid),
                    d_post=r("d_post_" + pid),
                    wn_stage=r("wn_stage_" + pid),
                    wt_norm_stage=r("wt_norm_stage_" + pid),
                    leaf_ev_depth=int(ev_d),
                    leaf_nf_depth=int(nf_d),
                    leaf_scr_depth=int(scr_d),
                    leaf_is_min_bracket=int(is_min_bracket),
                    leaf_newton_iters=int(row["newton_iters"]),
                    leaf_scaled_resid=r("newton_scaled_resid"),
                    cell_n_event_switch_splits=int(cell_acc["n_splits_ev"]),
                    cell_n_newton_fail_candidates=int(cell_acc["newton_fail"]),
                    cell_n_newton_bisect_splits=int(cell_acc["n_splits_newton"]),
                    cell_n_screen_splits=int(cell_acc["n_splits_screen"]),
                    cell_n_kink_splits=int(cell_acc["n_splits_kink"]),
                    cell_n_pre_screen_rejects=int(cell_acc["n_pre_rej"]),
                    cell_n_post_screen_rejects=int(cell_acc["n_post_rej"]),
                    simultaneous_event_pairs=other_pids,
                    other_pair_status=other_status,
                    state_pre=pre_state,
                    state_stage=stage_state,
                    state_post=post_state,
                )
                events.append(ev)
                pt = pair_totals[pid]
                if ev_type == "contact_entry":
                    pt["contact_entries"] += 1
                elif ev_type == "contact_exit":
                    pt["contact_exits"] += 1
                elif ev_type == "contact_stage_excursion":
                    pt["contact_excursions"] += 1
                elif ev_type == "cutoff_entry":
                    pt["cutoff_entries"] += 1
                elif ev_type == "cutoff_exit":
                    pt["cutoff_exits"] += 1
                else:
                    pt["cutoff_excursions"] += 1

        # cell accumulators
        cell_acc["n_sub"] += 1
        cell_acc["min_k"] = min(cell_acc["min_k"], duration)
        cell_acc["max_depth"] = max(cell_acc["max_depth"], ev_d)
        cell_acc["iters_sum"] += int(row["newton_iters"])
        cell_acc["max_resid"] = max(cell_acc["max_resid"], r("newton_scaled_resid"))
        cell_acc["max_ev_acc"] = max(cell_acc["max_ev_acc"], ev_d)
        cell_acc["max_nf_acc"] = max(cell_acc["max_nf_acc"], nf_d)
        cell_acc["max_scr_acc"] = max(cell_acc["max_scr_acc"], scr_d)
        cell_acc["acc"]["R_disc"] += r("R_disc")
        cell_acc["acc"]["W_drive"] += r("W_drive")
        cell_acc["acc"]["D_resp"] += r("D_resp")
        cell_acc["acc"]["D_contact_n"] += r("D_contact_n")
        cell_acc["acc"]["D_contact_t"] += r("D_contact_t")
        cell_acc["acc"]["delta_E"] += r("delta_E")
        cell_acc["q_min_sub"] = min(cell_acc["q_min_sub"], r("q_pre_min"), r("q_stage_min"),
                                    r("q_post_min"))
        cell_acc["q_max_sub"] = max(cell_acc["q_max_sub"], r("q_pre_min"), r("q_stage_min"),
                                    r("q_post_min"))
        cur_t[0] = float(t_start + duration)
        return st_p

    def solve_interval(state_start, t_start, duration, ev_d, nf_d, scr_d, cell_index, cell_acc):
        # Attempted depth accounting: updated at EVERY candidate interval entry.
        stats["min_attempted_k"] = min(stats["min_attempted_k"], duration)
        stats["max_ev_depth_attempted"] = max(stats["max_ev_depth_attempted"], ev_d)
        stats["max_nf_depth_attempted"] = max(stats["max_nf_depth_attempted"], nf_d)
        stats["max_scr_depth_attempted"] = max(stats["max_scr_depth_attempted"], scr_d)
        cell_acc["max_ev_used"] = max(cell_acc["max_ev_used"], ev_d)
        cell_acc["max_nf_used"] = max(cell_acc["max_nf_used"], nf_d)
        cell_acc["max_scr_used"] = max(cell_acc["max_scr_used"], scr_d)
        cell_acc["min_attempted_k"] = min(cell_acc["min_attempted_k"], duration)

        # 1. Pre-screen analytic local bounds
        b_pre = physics3.analytic_bounds3(state_start["x"], state_start["z"], c, p)
        k_om_pre = duration * float(b_pre["omega_loc"])
        k_la_pre = duration * float(b_pre["lambda_loc"])
        pred_rm_pre = duration * max_rel_speed_pairs(state_start)
        fr_pre_val = friction_rate_bound3(state_start["x"], state_start["z"],
                                          state_start["v"], state_start["w"], c, p)
        lim_fr = float(lims.get("lim_friction", 0.0)) if lims is not None else 0.0
        k_fr_pre = duration * fr_pre_val
        fr_pre_bad = lim_fr > 0.0 and k_fr_pre > lim_fr
        if (k_om_pre > lim_omega or k_la_pre > lim_lambda or pred_rm_pre >= lim_rel
                or fr_pre_bad):
            if fr_pre_bad:
                stats["n_friction_pre_rejects"] += 1
            stats["n_pre_screen_rejects"] += 1
            cell_acc["n_pre_rej"] += 1
            fr_detail_pre = ""
            if fr_pre_bad:
                fr_detail_pre = "k_fr_pre=%.6e;lim_fr=%.6e" % (k_fr_pre, lim_fr)
            record_rejection(cell_index, "pre_screen", t_start, duration, ev_d, nf_d, scr_d,
                             q_pre=b_pre.get("q", ""),
                             ratio_omega=k_om_pre / lim_omega,
                             ratio_lambda=k_la_pre / lim_lambda,
                             ratio_rel_motion=pred_rm_pre / lim_rel,
                             detail=fr_detail_pre)
            if 0.5 * duration < k_min_floor:
                set_fault("local_screen_fault_at_min_substep",
                          dict(kind="local_screen_fault_at_min_substep",
                               screen_stage="pre_screen", t_start=float(t_start),
                               k=float(duration), ev_depth=ev_d, nf_depth=nf_d, scr_depth=scr_d))
                return ("FAULT", state_start)
            half = 0.5 * duration
            cell_acc["splits"] += 1
            cell_acc["n_splits_screen"] += 1
            stats["n_total_splits"] += 1
            stats["n_screen_bisect_splits"] += 1
            split_records.append(dict(cell_index=cell_index, t_start=float(t_start),
                                      duration=float(duration), depth=ev_d,
                                      reason="pre_screen_split", screen_stage="pre",
                                      friction_split=bool(fr_pre_bad)))
            left = solve_interval(state_start, t_start, half, ev_d, nf_d, scr_d + 1,
                                  cell_index, cell_acc)
            if left[0] != "OK":
                return left
            return solve_interval(left[1], t_start + half, half, ev_d, nf_d, scr_d + 1,
                                  cell_index, cell_acc)

        # 2. Candidate solve
        stats["n_solve_calls"] += 1
        stats["min_newton_solve_k"] = min(stats["min_newton_solve_k"], duration)
        res = attempt_fn(state_start, float(t_start), float(duration), case, p, settings)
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
                stats["max_nf_depth_failed_candidate"] = max(stats["max_nf_depth_failed_candidate"],
                                                             nf_d)
                record_rejection(cell_index, "newton_failure", t_start, duration, ev_d, nf_d,
                                 scr_d, newton_reason=res.get("newton_reason", ""),
                                 n_iter=res.get("n_iter", ""),
                                 scaled_resid=res.get("scaled_resid", ""),
                                 q_pre=res.get("q_pre", ""))
                newton_failures.append(dict(cell_index=cell_index, t_start=float(t_start),
                                            k=float(duration), ev_depth=int(ev_d),
                                            nf_depth=int(nf_d), scr_depth=int(scr_d),
                                            newton_reason=res.get("newton_reason"),
                                            n_iter=res.get("n_iter"),
                                            scaled_resid=scalar_of(res.get("scaled_resid")),
                                            q_pre=scalar_of(res.get("q_pre"))))
                if nf_d >= nf_max:
                    stats["n_terminal_newton_faults"] += 1
                    set_fault("numerical_fault_newton_after_16_extra_bisections",
                              dict(kind="newton_failure",
                                   newton_reason=res.get("newton_reason"),
                                   scaled_resid=scalar_of(res.get("scaled_resid")),
                                   n_iter=res.get("n_iter"), t_start=float(t_start),
                                   k=float(duration), q_pre=scalar_of(res.get("q_pre")),
                                   ev_depth=ev_d, nf_depth=nf_d, scr_depth=scr_d))
                    return ("FAULT", state_start)
                stats["n_newton_bisect_splits"] += 1
                stats["n_total_splits"] += 1
                cell_acc["splits"] += 1
                cell_acc["n_splits_newton"] += 1
                split_records.append(dict(cell_index=cell_index, t_start=float(t_start),
                                          duration=float(duration), depth=ev_d,
                                          reason="newton_failure_bisect", nf_depth=nf_d))
                half = 0.5 * duration
                left = solve_interval(state_start, t_start, half, ev_d, nf_d + 1, scr_d,
                                      cell_index, cell_acc)
                if left[0] != "OK":
                    return left
                return solve_interval(left[1], t_start + half, half, ev_d, nf_d + 1, scr_d,
                                      cell_index, cell_acc)
            stats["n_domain_fault_candidates"] += 1
            record_rejection(cell_index, kind, t_start, duration, ev_d, nf_d, scr_d,
                             q_pre=res.get("q_pre", ""))
            set_fault(kind, dict(kind=kind, t_start=float(t_start), k=float(duration),
                                 q_pre=scalar_of(res.get("q_pre")),
                                 d_plus=scalar_of(res.get("d_plus")),
                                 z_abs_max=scalar_of(res.get("z_abs_max")),
                                 ev_depth=ev_d, nf_depth=nf_d, scr_depth=scr_d))
            return ("FAULT", state_start)

        # 4. Exact command kink split
        reasons = list(res["reasons"])
        if "command_kink" in reasons:
            for tk in case["u_kinks"]:
                if t_start + 1e-15 < tk < t_start + duration - 1e-15:
                    if ev_d >= event_max_depth + 20:
                        record_rejection(cell_index, "kink_split", t_start, duration, ev_d,
                                         nf_d, scr_d, q_pre=res["q_pre"],
                                         q_stage=res["q_stage"], q_post=res["q_post"],
                                         reasons="command_kink")
                        set_fault("command_kink_split_fault",
                                  dict(kind="command_kink_split_fault", t_start=float(t_start),
                                       duration=float(duration)))
                        return ("FAULT", state_start)
                    stats["n_kink_split_candidates"] += 1
                    stats["n_total_splits"] += 1
                    cell_acc["splits"] += 1
                    cell_acc["n_splits_kink"] += 1
                    record_rejection(cell_index, "kink_split", t_start, duration, ev_d, nf_d,
                                     scr_d, q_pre=res["q_pre"], q_stage=res["q_stage"],
                                     q_post=res["q_post"], reasons="command_kink")
                    split_records.append(dict(cell_index=cell_index, t_start=float(t_start),
                                              duration=float(duration), depth=ev_d,
                                              reason="command_kink", kink=float(tk)))
                    left = solve_interval(state_start, t_start, tk - t_start, ev_d + 1, nf_d,
                                          scr_d, cell_index, cell_acc)
                    if left[0] != "OK":
                        return left
                    return solve_interval(left[1], tk, (t_start + duration) - tk, ev_d + 1,
                                          nf_d, scr_d, cell_index, cell_acc)

        # 5. Contact / cutoff switch split
        switch_reasons = [x for x in reasons if x != "command_kink"]
        if switch_reasons and ev_d < event_max_depth:
            stats["n_switch_split_candidates"] += 1
            stats["n_total_splits"] += 1
            cell_acc["splits"] += 1
            cell_acc["n_splits_ev"] += 1
            record_rejection(cell_index, "event_switch_split", t_start, duration, ev_d, nf_d,
                             scr_d, q_pre=res["q_pre"], q_stage=res["q_stage"],
                             q_post=res["q_post"], reasons=";".join(switch_reasons))
            split_records.append(dict(cell_index=cell_index, t_start=float(t_start),
                                      duration=float(duration), depth=ev_d,
                                      reasons=";".join(switch_reasons)))
            half = 0.5 * duration
            left = solve_interval(state_start, t_start, half, ev_d + 1, nf_d, scr_d,
                                  cell_index, cell_acc)
            if left[0] != "OK":
                return left
            return solve_interval(left[1], t_start + half, half, ev_d + 1, nf_d, scr_d,
                                  cell_index, cell_acc)

        is_min_bracket = 1 if (switch_reasons and ev_d >= event_max_depth) else 0

        # 6. Post-accept local screen re-check
        an_om_post = None
        an_la_post = None
        if lims is not None:
            st_p = res["state_p"]
            xb = res["diag"]["xb"]
            zb = res["diag"]["zb"]
            b_st = physics3.analytic_bounds3(xb, zb, c, p)
            b_po = physics3.analytic_bounds3(st_p["x"], st_p["z"], c, p)
            an_om_post = duration * max(float(b_st["omega_loc"]), float(b_po["omega_loc"]))
            an_la_post = duration * max(float(b_st["lambda_loc"]), float(b_po["lambda_loc"]))
            row = res["row"]
            k_om_row = float(row["k_omega"])
            k_la_row = float(row["k_lambda"])
            k_om_row_post = float(row["k_omega_post"])
            k_la_row_post = float(row["k_lambda_post"])
            rel_v = duration * max(
                float(np.linalg.norm(0.5 * ((state_start["v"][j] + st_p["v"][j])
                                            - (state_start["v"][i] + st_p["v"][i]))))
                for (i, j) in PAIRS)
            rel_dx = max_pair_distance_change_pairs(state_start, st_p)
            rel_post = max(rel_v, rel_dx)
            ok_om = max(an_om_post, k_om_row, k_om_row_post) <= lim_omega
            ok_la = max(an_la_post, k_la_row, k_la_row_post) <= lim_lambda
            ok_rm = (rel_post < lim_rel) and (float(row["actual_rel_motion"]) < lim_rel)
            fr_st_val = friction_rate_bound3(xb, zb, res["diag"]["vb"], res["diag"]["wb"], c, p)
            fr_po_val = friction_rate_bound3(st_p["x"], st_p["z"], st_p["v"], st_p["w"], c, p)
            k_fr_post = duration * max(fr_st_val, fr_po_val)
            row["fr_rate_stage"] = fr_st_val
            row["k_fr_stage"] = duration * fr_st_val
            row["k_fr_post_max"] = k_fr_post
            fr_bad = lim_fr > 0.0 and k_fr_post > lim_fr
            ok_fr = not fr_bad
            if not (ok_om and ok_la and ok_rm and ok_fr):
                if fr_bad:
                    stats["n_friction_post_rejects"] += 1
                stats["n_post_screen_rejects"] += 1
                cell_acc["n_post_rej"] += 1
                record_rejection(cell_index, "post_screen", t_start, duration, ev_d, nf_d,
                                 scr_d, q_pre=res["q_pre"], q_stage=res["q_stage"],
                                 q_post=res["q_post"],
                                 ratio_omega=max(an_om_post, k_om_row, k_om_row_post) / lim_omega,
                                 ratio_lambda=max(an_la_post, k_la_row, k_la_row_post) / lim_lambda,
                                 ratio_rel_motion=rel_post / lim_rel,
                                 detail="row_k_om=%.6e;row_k_la=%.6e;post_k_om=%.6e;post_k_la=%.6e;k_fr_post=%.6e;lim_fr=%.6e" % (
                                     k_om_row, k_la_row, k_om_row_post, k_la_row_post,
                                     k_fr_post, lim_fr))
                if 0.5 * duration < k_min_floor:
                    set_fault("local_screen_fault_at_min_substep",
                              dict(kind="local_screen_fault_at_min_substep",
                                   screen_stage="post_screen", t_start=float(t_start),
                                   k=float(duration), ev_depth=ev_d, nf_depth=nf_d,
                                   scr_depth=scr_d))
                    return ("FAULT", state_start)
                half = 0.5 * duration
                cell_acc["splits"] += 1
                cell_acc["n_splits_screen"] += 1
                stats["n_total_splits"] += 1
                stats["n_screen_bisect_splits"] += 1
                split_records.append(dict(cell_index=cell_index, t_start=float(t_start),
                                          duration=float(duration), depth=ev_d,
                                          reason="post_screen_split", screen_stage="post",
                                          friction_split=bool(fr_bad)))
                left = solve_interval(state_start, t_start, half, ev_d, nf_d, scr_d + 1,
                                      cell_index, cell_acc)
                if left[0] != "OK":
                    return left
                return solve_interval(left[1], t_start + half, half, ev_d, nf_d, scr_d + 1,
                                      cell_index, cell_acc)

        # 7. Commit leaf
        st_next = commit_leaf(res, state_start, t_start, duration, ev_d, nf_d, scr_d,
                              cell_index, is_min_bracket, an_om_post, an_la_post, cell_acc)
        return ("OK", st_next)

    t_wall0 = time.perf_counter()
    t_proc0 = time.process_time()
    n_nom_completed = 0
    try:
        for n_nom in range(N_nom):
            t_nom0 = t0 + n_nom * k_cell
            t_nom1 = t0 + (n_nom + 1) * k_cell
            qs_pre, _ = pair_q_and_d(cur, p)
            q_pre_min = min(qs_pre.values())
            sub_before = sub_count[0]
            minbr_before = n_min_bracket_total[0]
            cell_acc = dict(acc=dict(R_disc=0.0, W_drive=0.0, D_resp=0.0, D_contact_n=0.0,
                                     D_contact_t=0.0, delta_E=0.0),
                            splits=0, n_splits_ev=0, n_splits_newton=0, n_splits_screen=0,
                            n_splits_kink=0, n_pre_rej=0, n_post_rej=0,
                            newton_fail=0, n_min_br=0, n_sub=0, min_k=float("inf"),
                            max_depth=0, iters_sum=0, max_resid=0.0,
                            max_ev_acc=0, max_nf_acc=0, max_scr_acc=0,
                            max_ev_used=0, max_nf_used=0, max_scr_used=0,
                            min_attempted_k=float("inf"),
                            q_min_sub=q_pre_min, q_max_sub=q_pre_min)
            outcome = solve_interval(cur, t_nom0, k_cell, 0, 0, 0, n_nom, cell_acc)
            cur = outcome[1]
            cell_ok = (outcome[0] == "OK")
            qs_post, _ = pair_q_and_d(cur, p)
            q_post_min = min(qs_post.values())
            n_sub_cell = sub_count[0] - sub_before
            min_k_cell = cell_acc["min_k"] if cell_acc["n_sub"] > 0 else 0.0
            status = "OK" if cell_ok else "FAILED"
            acc = cell_acc["acc"]
            cell_row = dict(
                cell_index=n_nom, t_cell_start=float(t_nom0), t_cell_end=float(t_nom1),
                t_actual_end=float(cur_t[0]), dt_nom=float(k_cell), status=status,
                q_pre_min=float(q_pre_min), q_post_min=float(q_post_min),
                n_substeps=int(n_sub_cell), n_splits_total=int(cell_acc["splits"]),
                n_event_switch_splits=int(cell_acc["n_splits_ev"]),
                n_newton_bisect_splits=int(cell_acc["n_splits_newton"]),
                n_screen_splits=int(cell_acc["n_splits_screen"]),
                n_kink_splits=int(cell_acc["n_splits_kink"]),
                n_min_bracket_substeps=int(cell_acc["n_min_br"]),
                min_k=float(min_k_cell), max_depth_used=int(cell_acc["max_depth"]),
                max_ev_depth_used=int(cell_acc["max_ev_acc"]),
                max_nf_depth_used=int(cell_acc["max_nf_acc"]),
                max_scr_depth_used=int(cell_acc["max_scr_acc"]),
                max_ev_depth_attempted=int(cell_acc["max_ev_used"]),
                max_nf_depth_attempted=int(cell_acc["max_nf_used"]),
                max_scr_depth_attempted=int(cell_acc["max_scr_used"]),
                newton_iters_sum=int(cell_acc["iters_sum"]),
                max_newton_scaled_resid=float(cell_acc["max_resid"]),
                R_disc_sum=float(acc["R_disc"]), W_drive_sum=float(acc["W_drive"]),
                D_resp_sum=float(acc["D_resp"]), D_contact_n_sum=float(acc["D_contact_n"]),
                D_contact_t_sum=float(acc["D_contact_t"]), delta_E_sum=float(acc["delta_E"]),
                newton_fail_candidates=int(cell_acc["newton_fail"]),
                n_recovered_cell=1 if (cell_acc["newton_fail"] > 0 and cell_ok) else 0,
                cum_R_disc=float(ledger["delta_E_sum"] - (ledger["W_drive"] - ledger["D_resp"]
                                                          - ledger["D_contact_n"] - ledger["D_contact_t"])),
                cum_W_drive=float(ledger["W_drive"]), cum_D_resp=float(ledger["D_resp"]),
                cum_D_contact_n=float(ledger["D_contact_n"]),
                cum_D_contact_t=float(ledger["D_contact_t"]),
                cum_delta_E=float(ledger["delta_E_sum"]))
            cell_row.update(state_cols_dict(cur))
            if save_csv:
                writers["cells"].writerow(clean_row(cell_row))
            if cell_acc["newton_fail"] > 0:
                n_cells_with_nf += 1
            if cell_acc["newton_fail"] > 0 and cell_ok:
                n_cells_recovered += 1
            if cell_ok:
                n_nom_completed = n_nom + 1
                write_ns_row(n_nom + 1, t_nom1, cur)
                nq = physics3.node_quantities3(cur["x"], cur["v"], cur["w"], cur["z"], c, p)
                max_p_drift = max(max_p_drift, float(np.linalg.norm(nq["P"] - P0)))
                max_l_drift = max(max_l_drift, float(np.linalg.norm(nq["L_tot"] - L0)))
            if save_csv:
                for h in handles:
                    h.flush()
            if not cell_ok:
                break

        final_q = physics3.node_quantities3(cur["x"], cur["v"], cur["w"], cur["z"], c, p)
        status = "COMPLETED" if failure_reason[0] is None else "FAILED"
        stats["n_cells_with_newton_failure"] = n_cells_with_nf
        stats["n_cells_recovered_from_newton_failure"] = n_cells_recovered
        stats["n_min_bracket_total"] = n_min_bracket_total[0]
        stats["n_total_splits"] = len(split_records)
        stats["n_event_switch_splits"] = sum(1 for x in split_records if x.get("reason") == "event_switch_split")
        stats["n_kink_splits"] = sum(1 for x in split_records if x.get("reason") == "command_kink")
        stats["n_screen_splits"] = sum(1 for x in split_records if "screen" in str(x.get("reason")))
        stats["n_friction_splits"] = sum(1 for x in split_records if x.get("friction_split"))
        stats["n_newton_splits"] = sum(1 for x in split_records if x.get("reason") == "newton_failure_bisect")

        event_counts = dict(contact_entries=0, contact_exits=0, contact_total_crossings=0,
                            contact_stage_excursions=0, cutoff_entries=0, cutoff_exits=0,
                            cutoff_total_crossings=0, cutoff_stage_excursions=0)
        for ev in events:
            et = ev["event_type"]
            if et == "contact_entry":
                event_counts["contact_entries"] += 1
            elif et == "contact_exit":
                event_counts["contact_exits"] += 1
            elif et == "contact_stage_excursion":
                event_counts["contact_stage_excursions"] += 1
            elif et == "cutoff_entry":
                event_counts["cutoff_entries"] += 1
            elif et == "cutoff_exit":
                event_counts["cutoff_exits"] += 1
            else:
                event_counts["cutoff_stage_excursions"] += 1
        event_counts["contact_total_crossings"] = (event_counts["contact_entries"]
                                                   + event_counts["contact_exits"])
        event_counts["cutoff_total_crossings"] = (event_counts["cutoff_entries"]
                                                  + event_counts["cutoff_exits"])

        summary = dict(
            program_label=label, run_id=run_id, case_id=case_j.get("case_id", run_id),
            grid_index=int(grid_index), k_cell=float(k_cell), lims=dict(lims),
            t0=float(t0), T_nom=float(T), t_reached=float(cur_t[0]),
            n_nominal_planned=int(N_nom), n_nominal_completed=int(n_nom_completed),
            n_cells_planned=int(N_nom), n_cells_completed=int(n_nom_completed),
            n_substeps=int(sub_count[0]), n_splits=int(len(split_records)),
            n_min_bracket_total=int(n_min_bracket_total[0]),
            status=status, failure_reason=failure_reason[0], failure_detail=failure_detail[0],
            initial_E=float(init_q["e_tot"]), final_E=float(final_q["e_tot"]),
            delta_E_endpoints=float(final_q["e_tot"] - init_q["e_tot"]),
            ledger_totals=dict(ledger),
            R_disc_sum_substeps=float(ledger["delta_E_sum"]
                                      - (ledger["W_drive"] - ledger["D_resp"]
                                         - ledger["D_contact_n"] - ledger["D_contact_t"])),
            ledger_identity_gap=float((final_q["e_tot"] - init_q["e_tot"])
                                      - (ledger["W_drive"] - ledger["D_resp"]
                                         - ledger["D_contact_n"] - ledger["D_contact_t"])),
            total_abs_work=float(ledger["abs_work_terms"]),
            per_particle_work=dict(W_drive_total=per_particle["W_drive"],
                                   W_drive_pos=per_particle["W_drive_pos"],
                                   W_drive_neg=per_particle["W_drive_neg"],
                                   D_resp_total=per_particle["D_resp"],
                                   W_drive_pos_sum=float(sum(per_particle["W_drive_pos"])),
                                   W_drive_neg_sum=float(sum(per_particle["W_drive_neg"]))),
            step_aggregate_work=dict(W_drive_pos_steps=float(step_agg["W_drive_pos"]),
                                     W_drive_neg_steps=float(step_agg["W_drive_neg"])),
            pair_totals=pair_totals,
            event_counts=event_counts,
            events_file=(prefix + "_events.json") if save_csv else None,
            max_abs_R_disc_sub=float(agg["max_abs_R_disc"]),
            max_newton_scaled_resid=float(agg["max_newton_resid"]),
            max_newton_iters_used=int(agg["max_iters_used"]),
            sum_newton_iters=int(agg["sum_newton_iters"]),
            max_dg_work_pair_resid=float(agg["max_abs_dg_pair_resid"]),
            max_damp_power_resid=float(agg["max_abs_damp_power_resid"]),
            max_dw_work_err=float(agg["max_abs_dw_work_err"]),
            max_dP_per_sub=float(agg["max_dP_per_sub"]),
            max_dL_per_sub=float(agg["max_dL_per_sub"]),
            P_init=[float(v) for v in init_q["P"]],
            P_final=[float(v) for v in final_q["P"]],
            L_init=[float(v) for v in init_q["L_tot"]],
            L_final=[float(v) for v in final_q["L_tot"]],
            max_norm_P_drift_from_init=float(max_p_drift),
            max_norm_L_drift_from_init=float(max_l_drift),
            min_d_nodes=float(agg["min_d_nodes"]), q_min_nodes=float(agg["q_min_nodes"]),
            q_max_nodes=float(agg["q_max_nodes"]), z_abs_max=float(agg["z_abs_max"]),
            max_k_omega=float(agg["max_k_omega"]), max_k_lambda=float(agg["max_k_lambda"]),
            max_k_omega_post=float(agg["max_k_omega_post"]),
            max_k_lambda_post=float(agg["max_k_lambda_post"]),
            max_fr_rate_stage=float(agg["max_fr_rate_stage"]),
            max_k_friction=float(agg["max_k_friction"]),
            max_pred_rel_motion=float(agg["max_pred_rel_motion"]),
            max_actual_rel_motion=float(agg["max_actual_rel_motion"]),
            max_speed=float(agg["max_speed"]), max_spin=float(agg["max_spin"]),
            max_simultaneous_contact_pairs=int(agg["max_simultaneous_contact_pairs"]),
            n_steps_ge2_contact=int(agg["n_steps_ge2_contact"]),
            n_steps_all3_contact=int(agg["n_steps_all3_contact"]),
            n_steps_any_friction=int(agg["n_steps_any_friction"]),
            min_D_resp_step=float(agg["min_D_resp_step"]),
            min_D_cn_pair=float(agg["min_D_cn_pair"]),
            min_D_ct_pair=float(agg["min_D_ct_pair"]),
            final_state=state_json(cur),
            stats=dict(stats),
        )
    finally:
        for h in handles:
            if not h.closed:
                h.close()

    summary["wall_time_s"] = float(time.perf_counter() - t_wall0)
    summary["process_time_s"] = float(time.process_time() - t_proc0)
    if save_csv:
        write_json_x(prefix + "_summary_core.json", summary)
        write_json_x(prefix + "_events.json", dict(
            run_id=run_id, case_id=case_j.get("case_id", run_id), grid_index=int(grid_index),
            n_events=len(events), event_counts=event_counts, events=events))
        write_json_x(prefix + "_newton_failures.json", newton_failures)
        write_json_x(prefix + "_splits.json", dict(
            run_id=run_id, n_splits=len(split_records), splits=split_records))
    return summary
