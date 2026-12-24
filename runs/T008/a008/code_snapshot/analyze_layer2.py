"""Corrected analysis and gating for T008 Layer 2 three-particle trajectories (attempt a008).

Reads frozen raw run outputs of attempt a005 read-only (including run_index.csv
from a005 data/) and reapplies the same preregistered gates. Derived from a007
analyzer with only the run_index.csv path fixed to RAW_ROOT.parent. Corrections relative to a005
analyze_layer2.py (sha256 cae6e68b...):
  1. CSV writer uses union of row keys so mixed-schema tables keep all columns.
  2. exp4 symmetry compares simultaneous pair entry times per contact epoch
     instead of max-min across separate epochs.
  3. invariance baseline events and ledger are truncated to t <= T_inv.
"""
import sys
sys.dont_write_bytecode = True

import csv
import importlib.util
import json
import math
from pathlib import Path

import numpy as np

from common_t008 import attempt_root, write_json_x, write_csv_x, sha256_file
import physics3
import engine3_c as eng

REPO = Path(__file__).resolve().parents[4]
T006_ROOT = REPO / "runs" / "T006" / "a005"
T007_RUNS = REPO / "runs" / "T007" / "a004" / "data" / "runs"
RAW_ROOT = REPO / "runs" / "T008" / "a005" / "data" / "runs"

PAIR_IDS = ("01", "02", "12")
PAIR_PARTICLES = {"01": (0, 1), "02": (0, 2), "12": (1, 2)}
PID_BY_PARTICLES = {(0, 1): "01", (0, 2): "02", (1, 2): "12"}


def write_table(rel, rows):
    fields = []
    for r in rows:
        for k in r.keys():
            if k not in fields:
                fields.append(k)
    write_csv_x(rel, fields, rows)


def jload(path):
    with open(path, "r", encoding="ascii") as fh:
        return json.load(fh)


def read_csv(path):
    with open(path, "r", encoding="ascii", newline="") as fh:
        return list(csv.DictReader(fh))


def run_files(run_id):
    base = RAW_ROOT / run_id
    return dict(summary=Path(str(base) + "_summary_core.json"),
                substeps=Path(str(base) + "_substeps.csv"),
                nominal=Path(str(base) + "_nominal_states.csv"),
                events=Path(str(base) + "_events.json"),
                cells=Path(str(base) + "_cells.csv"),
                rejected=Path(str(base) + "_rejected.csv"))


def state_from_nominal_row(row):
    x = np.zeros((3, 3))
    v = np.zeros((3, 3))
    w = np.zeros((3, 3))
    z = np.zeros(3)
    for i in range(3):
        for k in range(3):
            x[i, k] = float(row["x%d_%d" % (i, k)])
            v[i, k] = float(row["v%d_%d" % (i, k)])
            w[i, k] = float(row["w%d_%d" % (i, k)])
        z[i] = float(row["z%d" % i])
    return dict(t=float(row["t"]), x=x, v=v, w=w, z=z)


def load_nominal(run_id):
    rows = read_csv(run_files(run_id)["nominal"])
    return [state_from_nominal_row(r) for r in rows]


def diff_states_series(A, B, fields=("x", "v", "w", "z"), tol=1e-10):
    out = {}
    matched = 0
    missing = 0
    for st in A:
        cand = [sb for sb in B if abs(sb["t"] - st["t"]) <= tol]
        if not cand:
            missing += 1
            continue
        sb = cand[0]
        matched += 1
        for f in fields:
            d = np.asarray(st[f], float) - np.asarray(sb[f], float)
            out.setdefault(f, []).append(d.reshape(-1))
    res = dict(matched=matched, missing=missing, nA=len(A), nB=len(B))
    for f in fields:
        if f in out:
            arr = np.concatenate(out[f])
            res[f + "_rms"] = float(np.sqrt(np.mean(arr * arr)))
            res[f + "_max"] = float(np.max(np.abs(arr)))
        else:
            res[f + "_rms"] = None
            res[f + "_max"] = None
    return res


def energy_substep_metrics(run_id):
    rows = read_csv(run_files(run_id)["substeps"])
    max_norm_energy = 0.0
    max_net_f = 0.0
    max_net_t = 0.0
    max_pproj = 0.0
    max_pair_res = 0.0
    max_newton = 0.0
    n = len(rows)
    for r in rows:
        ws = float(r["work_scale"])
        rd = float(r["R_disc"])
        de = float(r["delta_E"])
        ledger = float(r["W_drive"]) - float(r["D_resp"]) - float(r["D_contact_n"]) - float(r["D_contact_t"])
        val = max(abs(rd), abs(de - ledger)) / (1.0 + ws)
        max_norm_energy = max(max_norm_energy, val)
        max_net_f = max(max_net_f, abs(float(r["net_stage_force_norm"])))
        max_net_t = max(max_net_t, abs(float(r["net_stage_torque_norm"])))
        max_pproj = max(max_pproj, abs(float(r["P_proj"])))
        max_pair_res = max(max_pair_res, abs(float(r["dg_work_pair_resid"])),
                           abs(float(r["damp_power_resid"])), abs(float(r["dw_work_err"])))
        max_newton = max(max_newton, float(r["newton_scaled_resid"]))
    return dict(n=n, max_per_step_norm_energy=max_norm_energy,
                max_net_force_norm=max_net_f, max_net_torque_norm=max_net_t,
                max_abs_P_proj=max_pproj, max_pair_resid=max_pair_res,
                max_newton_from_rows=max_newton)


def numeric_gate(run_id, case_j, grid, gates):
    p = gates["rp"]  # physics dict placeholder; passed separately below
    return None


def check_run_numeric(run_id, case_j, grid, gates, physics):
    g = gates["run_numeric"]
    s = jload(run_files(run_id)["summary"])
    checks = {}
    metrics = {}
    fails = []
    checks["completed"] = (s["status"] == "COMPLETED" and s["failure_reason"] is None)
    if not checks["completed"]:
        fails.append("status=%s reason=%s" % (s["status"], s["failure_reason"]))
    newton = float(s["max_newton_scaled_resid"])
    metrics["max_newton_scaled_resid"] = newton
    checks["newton_1e-12"] = newton <= g["newton_resid_max"]
    checks["newton_manuscript_1e-8"] = newton <= g["manuscript_newton_resid_max"]
    em = energy_substep_metrics(run_id)
    metrics.update(em)
    checks["per_step_norm_energy"] = em["max_per_step_norm_energy"] <= g["per_step_norm_energy_max"]
    norm_cum = abs(float(s["ledger_identity_gap"])) / (1.0 + float(s["total_abs_work"]))
    metrics["cumulative_norm_energy"] = norm_cum
    checks["cumulative_norm_energy"] = norm_cum <= g["cumulative_norm_energy_max"]
    checks["pairing_resid"] = em["max_pair_resid"] <= g["pairing_resid_max_abs"]
    checks["net_force_abs"] = em["max_net_force_norm"] <= g["max_net_force_abs"]
    checks["net_torque_abs"] = em["max_net_torque_norm"] <= g["max_net_torque_abs"]
    checks["P_proj_zero"] = em["max_abs_P_proj"] == 0.0
    h = physics["h"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    m = physics["rho"] * vol
    I = 0.4 * m * h * h
    x0 = np.asarray(case_j["initial_state"]["x"], float)
    v0 = np.asarray(case_j["initial_state"]["v"], float)
    w0 = np.asarray(case_j["initial_state"]["w"], float)
    P0 = np.asarray(s["P_init"], float)
    L0 = np.asarray(s["L_init"], float)
    vchar = float(np.max(np.linalg.norm(v0, axis=1)))
    Pscale = max(float(np.linalg.norm(P0)), m * float(np.sum(np.linalg.norm(v0, axis=1))),
                 m * float(g["momentum_floor_v_char"]))
    cm = np.mean(x0, axis=0)
    Lscale = max(float(np.linalg.norm(L0)),
                 float(sum(m * np.linalg.norm(x0[i] - cm) * np.linalg.norm(v0[i])
                           + I * np.linalg.norm(w0[i]) for i in range(3))),
                 m * h * max(vchar, 0.01), I * 1.0)
    p_drift = float(s["max_norm_P_drift_from_init"])
    l_drift = float(s["max_norm_L_drift_from_init"])
    metrics.update(P0_norm=float(np.linalg.norm(P0)), P_scale=Pscale, P_drift=p_drift,
                   L0_norm=float(np.linalg.norm(L0)), L_scale=Lscale, L_drift=l_drift)
    checks["momentum_rel"] = p_drift <= g["momentum_rel_max"] * Pscale
    checks["angular_rel"] = l_drift <= g["angular_rel_max"] * Lscale
    tol = 1.0 + g["local_screen_rel_tol"]
    metrics.update(max_k_omega=float(s["max_k_omega"]), max_k_lambda=float(s["max_k_lambda"]),
                   max_k_omega_post=float(s["max_k_omega_post"]),
                   max_k_lambda_post=float(s["max_k_lambda_post"]),
                   max_pred_rel_motion=float(s["max_pred_rel_motion"]),
                   max_actual_rel_motion=float(s["max_actual_rel_motion"]))
    checks["screen_omega"] = (metrics["max_k_omega"] <= grid["lim_omega"] * tol
                              and metrics["max_k_omega_post"] <= grid["lim_omega"] * tol)
    checks["screen_lambda"] = (metrics["max_k_lambda"] <= grid["lim_lambda"] * tol
                               and metrics["max_k_lambda_post"] <= grid["lim_lambda"] * tol)
    checks["screen_rel_motion"] = (metrics["max_pred_rel_motion"] <= grid["lim_rel_motion"] * tol
                                   and metrics["max_actual_rel_motion"] <= grid["lim_rel_motion"] * tol)
    metrics["z_abs_max"] = float(s["z_abs_max"])
    metrics["min_d_nodes"] = float(s["min_d_nodes"])
    checks["z_lt_1"] = metrics["z_abs_max"] < g["z_abs_max_less_than"]
    checks["core_min_d"] = metrics["min_d_nodes"] >= g["core_min_d"] - 1e-15
    checks["dissipation_nonneg"] = (float(s["min_D_resp_step"]) >= 0.0
                                    and float(s["min_D_cn_pair"]) >= 0.0
                                    and float(s["min_D_ct_pair"]) >= 0.0)
    metrics["min_D_resp_step"] = float(s["min_D_resp_step"])
    metrics["min_D_cn_pair"] = float(s["min_D_cn_pair"])
    metrics["min_D_ct_pair"] = float(s["min_D_ct_pair"])
    passed = all(checks.values())
    for k, v in checks.items():
        if not v:
            fails.append(k)
    return dict(run_id=run_id, case_id=case_j["case_id"], grid=grid["grid"],
                status=s["status"], run_numeric_pass=passed,
                failed_checks=";".join(fails), checks=checks, metrics=metrics, summary=s)


def convergence_analysis(params, gates):
    pr = dict(physics=params["physics"], solver=params["solver"],
              common_solver=params["common_solver"])
    fl = gates["convergence"]["floors"]
    ft = gates["convergence"]["finest_tol"]
    formal_cases = sorted(set(r["case_id"] for r in params["run_plan"]
                              if r["group"].startswith("formal")))
    rows = []
    all_pass = True
    details = {}
    for cid in formal_cases:
        nom = {g: load_nominal("%s_g%d" % (cid, g)) for g in (1, 2, 3)}
        d12 = diff_states_series(nom[1], nom[2])
        d23 = diff_states_series(nom[2], nom[3],)
        # compare at g1 times: recompute d23 at g1 times by using g3 rows matched against g1 times
        d23g1 = diff_states_series(nom[1], nom[3])
        # We want D23 evaluated at common g1 times: use diff between g2 and g3 at g1 times.
        # Build subset of g2/g3 at g1 times.
        g2sub = [st for st in nom[2] if any(abs(st["t"] - st1["t"]) <= 1e-10 for st1 in nom[1])]
        g3sub = [st for st in nom[3] if any(abs(st["t"] - st1["t"]) <= 1e-10 for st1 in nom[1])]
        d12c = diff_states_series(nom[1], g2sub)
        d23c = diff_states_series(g2sub, g3sub)
        field_pass = {}
        for f in ("x", "v", "w", "z"):
            if d12c.get(f + "_rms") is None or d23c.get(f + "_rms") is None:
                field_pass[f] = False
                continue
            a = d12c[f + "_rms"]
            b = d23c[f + "_rms"]
            rule_ok = (b < a) or (a <= fl[f])
            finest_ok = b <= ft[f]
            field_pass[f] = bool(rule_ok and finest_ok)
        ok = (d12c["missing"] == 0 and d23c["missing"] == 0 and all(field_pass.values()))
        all_pass = all_pass and ok
        row = dict(case_id=cid, pass_=bool(ok),
                   matched_g1_times=d12c["matched"], missing_g2=d12c["missing"],
                   missing_g3=d23c["missing"],
                   D12_x=d12c["x_rms"], D23_x=d23c["x_rms"],
                   D12_v=d12c["v_rms"], D23_v=d23c["v_rms"],
                   D12_w=d12c["w_rms"], D23_w=d23c["w_rms"],
                   D12_z=d12c["z_rms"], D23_z=d23c["z_rms"],
                   maxD23_x=d23c["x_max"], maxD23_v=d23c["v_max"],
                   maxD23_w=d23c["w_max"], maxD23_z=d23c["z_max"],
                   pass_x=field_pass["x"], pass_v=field_pass["v"],
                   pass_w=field_pass["w"], pass_z=field_pass["z"])
        rows.append(row)
        details[cid] = row
    return rows, all_pass, details


def events_of(run_id):
    ef = run_files(run_id)["events"]
    if not ef.is_file():
        return []
    return jload(ef)["events"]


def mirror_vec(a):
    out = np.asarray(a, float).copy()
    out[..., 0] = -out[..., 0]
    return out


def axial_mirror(a):
    out = np.asarray(a, float).copy()
    out[..., 0] = -out[..., 0]
    return out


def event_entry_exit(summary, pid):
    pt = summary["pair_totals"][pid]
    return (int(pt["contact_entries"]), int(pt["contact_exits"]),
            int(pt["cutoff_entries"]), int(pt["cutoff_exits"]))


def symmetry_analysis(params, gates, summaries):
    gs = gates["symmetry"]
    rows = []
    all_pass = True
    # EXP2
    for g in (1, 2, 3):
        rid = "exp2_symmetric_squeeze_g%d" % g
        states = load_nominal(rid)
        max_xB = max(float(np.linalg.norm(s["x"][1])) for s in states)
        max_vB = max(float(np.linalg.norm(s["v"][1])) for s in states)
        max_mx = max(float(np.max(np.abs(s["x"][0] - mirror_vec(s["x"][2])))) for s in states)
        max_mv = max(float(np.max(np.abs(s["v"][0] - mirror_vec(s["v"][2])))) for s in states)
        max_mw = max(float(np.max(np.abs(s["w"][0] - axial_mirror(s["w"][2])))) for s in states)
        max_mz = max(abs(s["z"][0] - s["z"][2]) for s in states)
        ev = events_of(rid)
        ent01 = [e for e in ev if e["pair_id"] == "01" and e["event_type"] == "contact_entry"]
        ent12 = [e for e in ev if e["pair_id"] == "12" and e["event_type"] == "contact_entry"]
        ex01 = [e for e in ev if e["pair_id"] == "01" and e["event_type"] == "contact_exit"]
        ex12 = [e for e in ev if e["pair_id"] == "12" and e["event_type"] == "contact_exit"]
        time_match = 0.0
        if ent01 and ent12:
            time_match = max(abs(ent01[0]["t_est"] - ent12[0]["t_est"]), time_match)
        ok = (max_xB <= gs["exp2_xB_pos_abs"] and max_vB <= gs["exp2_xB_vel_abs"]
              and max_mx <= gs["exp2_mirror_x"] and max_mv <= gs["exp2_mirror_v"]
              and max_mw <= gs["exp2_mirror_w"] and max_mz <= gs["exp2_mirror_z"]
              and len(ent01) == len(ent12) >= 1 and len(ex01) == len(ex12) >= 1
              and time_match <= gs["event_time_match_abs"])
        all_pass = all_pass and ok
        rows.append(dict(check="exp2_symmetry", case="exp2_symmetric_squeeze", grid=g,
                         pass_=bool(ok), max_xB_pos=max_xB, max_vB=max_vB,
                         mirror_x=max_mx, mirror_v=max_mv, mirror_w=max_mw, mirror_z=max_mz,
                         n_entries_01=len(ent01), n_entries_12=len(ent12),
                         n_exits_01=len(ex01), n_exits_12=len(ex12),
                         entry_time_match=time_match))
    # EXP4
    for g in (1, 2, 3):
        rid = "exp4_triangle_contraction_g%d" % g
        states = load_nominal(rid)
        max_side_diff = 0.0
        max_z_diff = 0.0
        max_com_pos = 0.0
        max_com_vel = 0.0
        for s in states:
            d01 = float(np.linalg.norm(s["x"][1] - s["x"][0]))
            d02 = float(np.linalg.norm(s["x"][2] - s["x"][0]))
            d12 = float(np.linalg.norm(s["x"][2] - s["x"][1]))
            sides = (d01, d02, d12)
            max_side_diff = max(max_side_diff, max(sides) - min(sides))
            max_z_diff = max(max_z_diff, max(s["z"]) - min(s["z"]))
            max_com_pos = max(max_com_pos, float(np.linalg.norm(np.mean(s["x"], axis=0))))
            max_com_vel = max(max_com_vel, float(np.linalg.norm(np.mean(s["v"], axis=0))))
        s4 = summaries[rid]
        pt = s4["pair_totals"]
        entries = [int(pt[pid]["contact_entries"]) for pid in PAIR_IDS]
        ev = events_of(rid)
        ent_by_pair = {}
        for pid in PAIR_IDS:
            ent_by_pair[pid] = sorted(float(e["t_est"]) for e in ev
                                      if e["pair_id"] == pid
                                      and e["event_type"] == "contact_entry")
        counts_equal = (len(ent_by_pair["01"]) == len(ent_by_pair["02"])
                        == len(ent_by_pair["12"]))
        n_epochs = len(ent_by_pair["01"]) if counts_equal else 0
        ent_match = 1.0e9
        if n_epochs >= 1:
            ent_match = 0.0
            for k in range(n_epochs):
                spread = (max(ent_by_pair[pid][k] for pid in PAIR_IDS)
                          - min(ent_by_pair[pid][k] for pid in PAIR_IDS))
                ent_match = max(ent_match, spread)
        ok = (max_side_diff <= gs["exp4_side_equal_abs"] and max_z_diff <= gs["exp4_z_equal_abs"]
              and max_com_pos <= gs["exp4_com_pos_abs"] and max_com_vel <= gs["exp4_com_vel_abs"]
              and all(e >= 1 for e in entries) and counts_equal and n_epochs >= 1
              and ent_match <= gs["event_time_match_abs"]
              and int(s4["n_steps_all3_contact"]) >= 1)
        all_pass = all_pass and ok
        rows.append(dict(check="exp4_symmetry", case="exp4_triangle_contraction", grid=g,
                         pass_=bool(ok), max_side_diff=max_side_diff, max_z_diff=max_z_diff,
                         max_com_pos=max_com_pos, max_com_vel=max_com_vel,
                         pair_entries=";".join(str(e) for e in entries),
                         entry_time_spread=ent_match,
                         n_entry_epochs=n_epochs,
                         entry_counts_equal=bool(counts_equal),
                         n_steps_all3_contact=int(s4["n_steps_all3_contact"])))
    # EXP7 mirror relation and asymmetry
    for g in (1, 2, 3):
        ra = "exp7_a_in_g%d" % g
        rm = "exp7_c_in_mirror_g%d" % g
        ro = "exp7_a_out_g%d" % g
        Sa = load_nominal(ra)
        Sm = load_nominal(rm)
        So = load_nominal(ro)
        matched = 0
        max_x = max_v = max_w = max_z = 0.0
        asym_v_a = 0.0
        asym_v_m = 0.0
        for sa in Sa:
            cand = [sm for sm in Sm if abs(sm["t"] - sa["t"]) <= 1e-10]
            if not cand:
                continue
            sm = cand[0]
            matched += 1
            # T(s): swap 0<->2, reflect x, velocity; axial pseudo-spin reflection
            x0t = mirror_vec(sa["x"][2])
            x1t = mirror_vec(sa["x"][1])
            x2t = mirror_vec(sa["x"][0])
            v0t = mirror_vec(sa["v"][2])
            v1t = mirror_vec(sa["v"][1])
            v2t = mirror_vec(sa["v"][0])
            w0t = axial_mirror(sa["w"][2])
            w1t = axial_mirror(sa["w"][1])
            w2t = axial_mirror(sa["w"][0])
            z0t, z1t, z2t = sa["z"][2], sa["z"][1], sa["z"][0]
            max_x = max(max_x, float(np.max(np.abs(sm["x"] - np.array([x0t, x1t, x2t])))))
            max_v = max(max_v, float(np.max(np.abs(sm["v"] - np.array([v0t, v1t, v2t])))))
            max_w = max(max_w, float(np.max(np.abs(sm["w"] - np.array([w0t, w1t, w2t])))))
            max_z = max(max_z, float(np.max(np.abs(sm["z"] - np.array([z0t, z1t, z2t])))))
            asym_v_a = max(asym_v_a, float(np.linalg.norm(sa["v"][1])))
            asym_v_m = max(asym_v_m, float(np.linalg.norm(sm["v"][1])))
        out_v_end = max(float(np.linalg.norm(so["v"][1])) for so in So)
        sign_flip = None
        if Sa and So:
            va_end = Sa[-1]["v"][1][0]
            vo_end = So[-1]["v"][1][0]
            sign_flip = (va_end * vo_end <= 0.0)
        ok = (matched > 0 and max_x <= gs["exp7_mirror_x"] and max_v <= gs["exp7_mirror_v"]
              and max_w <= gs["exp7_mirror_w"] and max_z <= gs["exp7_mirror_z"]
              and asym_v_a >= gs["exp7_min_asym_vel"] and asym_v_m >= gs["exp7_min_asym_vel"])
        all_pass = all_pass and ok
        rows.append(dict(check="exp7_mirror", case="exp7", grid=g, pass_=bool(ok),
                         matched=matched, mirror_x=max_x, mirror_v=max_v, mirror_w=max_w,
                         mirror_z=max_z, max_vB_a_in=asym_v_a, max_vB_mirror=asym_v_m,
                         max_vB_end_a_out=out_v_end, opposite_sign_vB=sign_flip))
    return rows, all_pass


def coverage_and_specific(params, gates, summaries, nom_cache):
    cov = gates["coverage"]
    gs = gates["symmetry"]
    rows = []
    all_pass = True
    # EXP1 far particle and side coverage
    for cid in ("exp1_enter", "exp1_drive_near"):
        for g in (1, 2, 3):
            rid = "%s_g%d" % (cid, g)
            s = summaries[rid]
            far_ok = True
            far_min_q = 1e9
            for pid in ("02", "12"):
                far_min_q = min(far_min_q, float(s["pair_totals"][pid]["min_q"]))
                if (int(s["pair_totals"][pid]["contact_entries"]) != 0
                        or int(s["pair_totals"][pid]["contact_exits"]) != 0
                        or int(s["pair_totals"][pid]["cutoff_entries"]) != 0
                        or int(s["pair_totals"][pid]["cutoff_exits"]) != 0):
                    far_ok = False
            far_ok = far_ok and far_min_q > 1.2
            ent01 = int(s["pair_totals"]["01"]["contact_entries"])
            ex01 = int(s["pair_totals"]["01"]["contact_exits"])
            ok = far_ok and ent01 >= 1 and ex01 >= 1
            all_pass = all_pass and ok
            rows.append(dict(check="exp1_coverage", case=cid, grid=g, pass_=bool(ok),
                             far_min_q=far_min_q, far_no_events=far_ok,
                             pair01_entries=ent01, pair01_exits=ex01))
    # EXP3 sequential order
    for g in (1, 2, 3):
        rid = "exp3_sequential_collision_g%d" % g
        s = summaries[rid]
        ev = events_of(rid)
        ent01 = sorted(e["t_est"] for e in ev if e["pair_id"] == "01" and e["event_type"] == "contact_entry")
        ent12 = sorted(e["t_est"] for e in ev if e["pair_id"] == "12" and e["event_type"] == "contact_entry")
        ent02 = [e for e in ev if e["pair_id"] == "02" and e["event_type"].startswith("contact")]
        ok = (len(ent01) >= 1 and len(ent12) >= 1 and ent01[0] < ent12[0] and len(ent02) == 0)
        all_pass = all_pass and ok
        rows.append(dict(check="exp3_sequence", case="exp3_sequential_collision", grid=g,
                         pass_=bool(ok), n_entries_01=len(ent01), n_entries_12=len(ent12),
                         first_entry_01=(ent01[0] if ent01 else None),
                         first_entry_12=(ent12[0] if ent12 else None),
                         pair02_contact_events=len(ent02),
                         all_entries_12_after_01=(bool(ent01 and ent12) and ent01[0] < ent12[0])))
        # ordering check: every 01 entry before first 12 entry? report
    # EXP4 coverage all3 simultaneous
    for g in (1, 2, 3):
        rid = "exp4_triangle_contraction_g%d" % g
        s = summaries[rid]
        nall = int(s["n_steps_all3_contact"])
        entries = [int(s["pair_totals"][pid]["contact_entries"]) for pid in PAIR_IDS]
        ok = nall >= cov["exp4_min_all3_contact_steps"] and all(e >= 1 for e in entries)
        all_pass = all_pass and ok
        rows.append(dict(check="exp4_coverage", case="exp4_triangle_contraction", grid=g,
                         pass_=bool(ok), n_steps_all3_contact=nall,
                         entries_01=entries[0], entries_02=entries[1], entries_12=entries[2]))
    # EXP5 multi-contact friction/spin coverage
    for g in (1, 2, 3):
        rid = "exp5_friction_spin_g%d" % g
        s = summaries[rid]
        max_sim = int(s["max_simultaneous_contact_pairs"])
        n_fric_pairs = sum(1 for pid in PAIR_IDS if int(s["pair_totals"][pid]["friction_steps"]) > 0)
        max_spin = float(s["max_spin"])
        max_dt_pair = max(float(s["pair_totals"][pid]["D_ct"]) for pid in PAIR_IDS)
        max_wt = max(float(s["pair_totals"][pid]["max_wt_slip"]) for pid in PAIR_IDS)
        ok = (max_sim >= cov["exp5_min_simultaneous_pairs"]
              and n_fric_pairs >= cov["exp5_min_friction_pairs"]
              and max_spin >= cov["exp5_min_spin_norm"]
              and max_dt_pair > 0.0 and max_wt > 0.0)
        all_pass = all_pass and ok
        rows.append(dict(check="exp5_coverage", case="exp5_friction_spin", grid=g,
                         pass_=bool(ok), max_simultaneous_contact_pairs=max_sim,
                         n_friction_pairs=n_fric_pairs, max_spin=max_spin,
                         max_wt_slip=max_wt, max_pair_D_ct=max_dt_pair,
                         n_steps_ge2_contact=int(s["n_steps_ge2_contact"])))
    # EXP6 coverage and work accounting presence
    for g in (1, 2, 3):
        rid = "exp6_broadcast_drive_g%d" % g
        s = summaries[rid]
        nom = load_nominal(rid)
        z_end = nom[-1]["z"]
        z_spread = float(np.max(z_end) - np.min(z_end))
        ec = s["event_counts"]
        trans = int(ec["contact_entries"]) + int(ec["contact_exits"]) + int(ec["cutoff_entries"]) + int(ec["cutoff_exits"])
        w_tot = s["per_particle_work"]["W_drive_total"]
        w_pos = s["per_particle_work"]["W_drive_pos"]
        w_neg = s["per_particle_work"]["W_drive_neg"]
        step = s["step_aggregate_work"]
        ok = (trans >= 1 and z_spread >= cov["exp6_min_z_spread"]
              and len(w_tot) == 3 and len(step) == 2
              and all(math.isfinite(float(x)) for x in w_tot + w_pos + w_neg))
        all_pass = all_pass and ok
        rows.append(dict(check="exp6_coverage", case="exp6_broadcast_drive", grid=g,
                         pass_=bool(ok), z_spread_end=z_spread,
                         z_end_0=float(z_end[0]), z_end_1=float(z_end[1]), z_end_2=float(z_end[2]),
                         n_contact_entries=int(ec["contact_entries"]),
                         n_contact_exits=int(ec["contact_exits"]),
                         n_cutoff_entries=int(ec["cutoff_entries"]),
                         n_cutoff_exits=int(ec["cutoff_exits"]),
                         W_drive_total_0=float(w_tot[0]), W_drive_total_1=float(w_tot[1]),
                         W_drive_total_2=float(w_tot[2]),
                         W_drive_pos_sum=float(s["per_particle_work"]["W_drive_pos_sum"]),
                         W_drive_neg_sum=float(s["per_particle_work"]["W_drive_neg_sum"]),
                         step_agg_pos=float(step["W_drive_pos_steps"]),
                         step_agg_neg=float(step["W_drive_neg_steps"])))
    # EXP2/EXP4 coverage already partly in symmetry; add explicit exp2 both pairs contact
    for g in (1, 2, 3):
        rid = "exp2_symmetric_squeeze_g%d" % g
        s = summaries[rid]
        e01 = int(s["pair_totals"]["01"]["contact_entries"])
        e12 = int(s["pair_totals"]["12"]["contact_entries"])
        x01 = int(s["pair_totals"]["01"]["contact_exits"])
        x12 = int(s["pair_totals"]["12"]["contact_exits"])
        ok = e01 >= 1 and e12 >= 1 and x01 >= 1 and x12 >= 1 and e01 == e12
        all_pass = all_pass and ok
        rows.append(dict(check="exp2_coverage", case="exp2_symmetric_squeeze", grid=g,
                         pass_=bool(ok), entries_01=e01, entries_12=e12,
                         exits_01=x01, exits_12=x12))
    # EXP7 coverage
    for g in (1, 2, 3):
        rid = "exp7_a_in_g%d" % g
        s = summaries[rid]
        e01 = int(s["pair_totals"]["01"]["contact_entries"])
        e12 = int(s["pair_totals"]["12"]["contact_entries"])
        ok = e01 >= 1 and e12 >= 1
        all_pass = all_pass and ok
        rows.append(dict(check="exp7_coverage", case="exp7_a_in", grid=g, pass_=bool(ok),
                         entries_01=e01, entries_12=e12,
                         n_events=int(s["event_counts"]["contact_total_crossings"])))
    # EXP1 reference event counts vs T007 need T007 summaries loaded in reference check
    return rows, all_pass


def same_step_test(params, gates):
    g = gates["same_step"]
    k = float(g["k_step"])
    dg_path = T006_ROOT / "src" / "dg_solver.py"
    spec = importlib.util.spec_from_file_location("t006_dg_solver_t008_analysis", str(dg_path))
    dg = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(dg)
    t6_cases = {c["id"]: c for c in jload(T006_ROOT / "params" / "cases.json")["cases"]}
    t6_pr = jload(T006_ROOT / "params" / "t006_params.json")
    p6 = t6_pr["physics"]
    settings6 = t6_pr["solver"]
    pr = dict(physics=params["physics"], solver=params["solver"],
              common_solver=params["common_solver"])
    p3 = pr["physics"]
    settings3 = pr["solver"]
    rows = []
    all_pass = True
    for cid in g["cases"]:
        c6 = t6_cases[cid]
        st6 = c6["initial_state"]
        state2 = dict(x=[np.asarray(st6["x"][0], float), np.asarray(st6["x"][1], float)],
                      v=[np.asarray(st6["v"][0], float), np.asarray(st6["v"][1], float)],
                      w=[np.asarray(st6["w"][0], float), np.asarray(st6["w"][1], float)],
                      z=[float(st6["z"][0]), float(st6["z"][1])])
        case2 = dg.make_runtime_case(c6, k)
        case2["dt_nom_current"] = k
        res2 = dg.attempt_substep(state2, 0.0, k, case2, p6, settings6)
        cid3 = "exp1_" + cid
        case_j = params["cases"][cid3]
        state3 = eng.state_np(case_j["initial_state"])
        case3 = eng.make_runtime_case(case_j, k)
        res3 = physics3.attempt_substep3(state3, 0.0, k, case3, p3, settings3)
        acc2 = bool(res2.get("accepted"))
        acc3 = bool(res3.get("accepted"))
        row = dict(case_id=cid, k=k, accepted_two=acc2, accepted_three=acc3, pass_=False)
        if acc2 and acc3:
            sp2 = res2["state_p"]
            sp3 = res3["state_p"]
            dx = max(float(np.max(np.abs(np.asarray(sp3["x"][i], float)
                                         - np.asarray(sp2["x"][i], float)))) for i in (0, 1))
            dv = max(float(np.max(np.abs(np.asarray(sp3["v"][i], float)
                                         - np.asarray(sp2["v"][i], float)))) for i in (0, 1))
            dw = max(float(np.max(np.abs(np.asarray(sp3["w"][i], float)
                                         - np.asarray(sp2["w"][i], float)))) for i in (0, 1))
            dz = max(abs(float(sp3["z"][i]) - float(sp2["z"][i])) for i in (0, 1))
            ok = (dx <= g["x_abs"] and dv <= g["v_abs"] and dw <= g["w_abs"] and dz <= g["z_abs"])
            row.update(diff_x_max=dx, diff_v_max=dv, diff_w_max=dw, diff_z_max=dz,
                       newton_two=float(res2["row"]["newton_scaled_resid"]),
                       newton_three=float(res3["row"]["newton_scaled_resid"]), pass_=bool(ok))
        all_pass = all_pass and row["pass_"]
        rows.append(row)
    return rows, all_pass, sha256_file(dg_path)


def reference_two_particle_check(params, gates, summaries):
    g = gates["reference_two_particle"]
    rows = []
    all_pass = True
    for cid in g["cases"]:
        for grid in (1, 2, 3):
            rid = "exp1_%s_g%d" % (cid, grid)
            nom = load_nominal(rid)
            last3 = nom[-1]
            ref_path = T007_RUNS / ("C_%s_g%d_nominal_states.csv" % (cid, grid))
            ref_rows = read_csv(ref_path)
            ref_last = None
            Tref = None
            for rr in ref_rows:
                if ref_last is None or float(rr["t"]) >= float(ref_last["t"]):
                    ref_last = rr
                    Tref = float(rr["t"])
            dx = 0.0
            dv = 0.0
            dw = 0.0
            dz = 0.0
            for i in (0, 1):
                for k in range(3):
                    dx = max(dx, abs(float(ref_last["x%d_%d" % (i, k)]) - last3["x"][i, k]))
                    dv = max(dv, abs(float(ref_last["v%d_%d" % (i, k)]) - last3["v"][i, k]))
                    dw = max(dw, abs(float(ref_last["w%d_%d" % (i, k)]) - last3["w"][i, k]))
                dz = max(dz, abs(float(ref_last["z%d" % i]) - last3["z"][i]))
            ok_time = abs(Tref - last3["t"]) <= 1e-10
            # T007 event counts
            t7s = jload(T007_RUNS / ("C_%s_g%d_summary_core.json" % (cid, grid)))
            s = summaries[rid]
            ec = s["event_counts"]
            ev_ok = (int(ec["contact_entries"]) == int(t7s["n_cross_q1_down"])
                     and int(ec["contact_exits"]) == int(t7s["n_cross_q1_up"]))
            ok = (ok_time and dx <= g["x_abs"] and dv <= g["v_abs"] and dw <= g["w_abs"]
                  and dz <= g["z_abs"] and ev_ok)
            all_pass = all_pass and ok
            rows.append(dict(case_id=cid, grid=grid, pass_=bool(ok),
                             time_match=ok_time, ref_T=Tref, our_T=last3["t"],
                             diff_x_max=dx, diff_v_max=dv, diff_w_max=dw, diff_z_max=dz,
                             our_contact_entries=int(ec["contact_entries"]),
                             ref_contact_entries=int(t7s["n_cross_q1_down"]),
                             our_contact_exits=int(ec["contact_exits"]),
                             ref_contact_exits=int(t7s["n_cross_q1_up"]),
                             events_match=ev_ok))
    return rows, all_pass


def invariance_analysis(params, gates, summaries):
    g = gates["invariance"]
    base_id = "exp5_friction_spin_g1"
    base = load_nominal(base_id)
    T_inv = params["invariance"]["T_inv"]
    base = [s for s in base if s["t"] <= T_inv + 1e-12]
    base_summary = summaries[base_id]
    rows = []
    all_pass = True
    # Corrected: baseline ledger accumulated only over substeps ending at or before T_inv.
    terms = list(g["energy_terms"])
    term_col = {"delta_E_sum": "delta_E"}
    base_ledger = {t: 0.0 for t in terms}
    for rr in read_csv(run_files(base_id)["substeps"]):
        if float(rr["t_end"]) <= T_inv + 1e-12:
            for t in terms:
                base_ledger[t] += float(rr[term_col.get(t, t)])

    def compare_state(rid, transform_state=None):
        states = load_nominal(rid)
        states = [s for s in states if s["t"] <= T_inv + 1e-12]
        mx = mv = mw = mz = 0.0
        matched = 0
        for sb in base:
            cand = [s for s in states if abs(s["t"] - sb["t"]) <= 1e-10]
            if not cand:
                continue
            sn = transform_state(cand[0]) if transform_state else cand[0]
            matched += 1
            mx = max(mx, float(np.max(np.abs(sn["x"] - sb["x"]))))
            mv = max(mv, float(np.max(np.abs(sn["v"] - sb["v"]))))
            mw = max(mw, float(np.max(np.abs(sn["w"] - sb["w"]))))
            mz = max(mz, float(np.max(np.abs(sn["z"] - sb["z"]))))
        return matched, mx, mv, mw, mz

    def ledger_diff(rid):
        s = summaries[rid]
        max_rel = 0.0
        max_abs = 0.0
        for term in g["energy_terms"]:
            a = float(base_ledger[term])
            b = float(s["ledger_totals"][term])
            d = abs(a - b)
            max_abs = max(max_abs, d)
            max_rel = max(max_rel, d / max(1e-14, abs(a)))
        return max_rel, max_abs

    def event_compare(rid, pair_map=None):
        # Corrected: baseline events restricted to the invariance time window.
        base_ev = [e for e in events_of(base_id)
                   if float(e["t_est"]) <= T_inv + 1e-12]
        ev = events_of(rid)
        # map events of rid to baseline labels
        mapped = []
        for e in ev:
            i, j = e["pair_particles"]
            if pair_map is not None:
                i, j = pair_map[i], pair_map[j]
            else:
                i, j = int(i), int(j)
            a, b = (i, j) if i < j else (j, i)
            pid = PID_BY_PARTICLES[(a, b)]
            mapped.append((pid, e["event_type"], float(e["t_est"])))
        be = []
        for e in base_ev:
            i, j = sorted(int(v) for v in e["pair_particles"])
            pid = PID_BY_PARTICLES[(i, j)]
            be.append((pid, e["event_type"], float(e["t_est"])))
        mapped.sort()
        be.sort()
        same_keys = [(x[0], x[1]) for x in mapped] == [(x[0], x[1]) for x in be]
        max_dt = 0.0
        if same_keys:
            for a, b in zip(mapped, be):
                max_dt = max(max_dt, abs(a[2] - b[2]))
        ok = same_keys and max_dt <= g["event_time_abs"]
        return len(mapped), len(be), same_keys, max_dt, ok

    # permutations (including identity)
    for cid, perm in params["invariance"]["permutations"].items():
        rid = cid + "_g1"
        def tr(st, perm=perm):
            x = np.zeros((3, 3)); v = np.zeros((3, 3)); w = np.zeros((3, 3)); z = np.zeros(3)
            for k in range(3):
                old = perm[k]
                x[old] = st["x"][k]
                v[old] = st["v"][k]
                w[old] = st["w"][k]
                z[old] = st["z"][k]
            return dict(t=st["t"], x=x, v=v, w=w, z=z)
        pair_map = {k: perm[k] for k in range(3)}
        matched, mx, mv, mw, mz = compare_state(rid, tr)
        pred, pe, keys_ok, dt_max, ev_ok = event_compare(rid, pair_map)
        lrel, labs = ledger_diff(rid)
        ok = (matched == len(base) and mx <= g["x_abs"] and mv <= g["v_abs"]
              and mw <= g["w_abs"] and mz <= g["z_abs"] and lrel <= g["ledger_rel"]
              and labs <= g["ledger_abs"] and ev_ok)
        all_pass = all_pass and ok
        rows.append(dict(check="permutation", case=cid, grid=1,
                         permutation="".join(str(v) for v in perm), pass_=bool(ok),
                         matched_times=matched, expected_times=len(base),
                         max_dx=mx, max_dv=mv, max_dw=mw, max_dz=mz,
                         ledger_rel=lrel, ledger_abs=labs,
                         n_events_run=pred, n_events_base=pe, event_keys_equal=keys_ok,
                         event_time_abs=dt_max))
    # pair reverse
    rid = "inv_pair_rev_g1"
    matched, mx, mv, mw, mz = compare_state(rid)
    pred, pe, keys_ok, dt_max, ev_ok = event_compare(rid)
    lrel, labs = ledger_diff(rid)
    ok = (matched == len(base) and mx <= g["x_abs"] and mv <= g["v_abs"]
          and mw <= g["w_abs"] and mz <= g["z_abs"] and lrel <= g["ledger_rel"]
          and labs <= g["ledger_abs"] and ev_ok)
    all_pass = all_pass and ok
    rows.append(dict(check="pair_order_reverse", case="inv_pair_rev", grid=1, pass_=bool(ok),
                     matched_times=matched, expected_times=len(base),
                     max_dx=mx, max_dv=mv, max_dw=mw, max_dz=mz,
                     ledger_rel=lrel, ledger_abs=labs,
                     n_events_run=pred, n_events_base=pe, event_keys_equal=keys_ok,
                     event_time_abs=dt_max))
    # rigid transform
    rid = "inv_rigid_g1"
    Rm = np.asarray(params["invariance"]["rigid"]["rotation_matrix"], float)
    trans = np.asarray(params["invariance"]["rigid"]["translation"], float)

    def inv_tr(st):
        x = (st["x"] - trans) @ Rm
        v = st["v"] @ Rm
        w = st["w"] @ Rm
        return dict(t=st["t"], x=x, v=v, w=w, z=st["z"])

    matched, mx, mv, mw, mz = compare_state(rid, inv_tr)
    pred, pe, keys_ok, dt_max, ev_ok = event_compare(rid)
    lrel, labs = ledger_diff(rid)
    ok = (matched == len(base) and mx <= g["x_abs"] and mv <= g["v_abs"]
          and mw <= g["w_abs"] and mz <= g["z_abs"] and lrel <= g["ledger_rel"]
          and labs <= g["ledger_abs"] and ev_ok)
    all_pass = all_pass and ok
    rows.append(dict(check="rigid_transform", case="inv_rigid", grid=1, pass_=bool(ok),
                     matched_times=matched, expected_times=len(base),
                     max_dx=mx, max_dv=mv, max_dw=mw, max_dz=mz,
                     ledger_rel=lrel, ledger_abs=labs,
                     n_events_run=pred, n_events_base=pe, event_keys_equal=keys_ok,
                     event_time_abs=dt_max))
    return rows, all_pass


def cost_analysis(params, summaries):
    rows = []
    map_cases = {"enter": "exp1_enter", "drive_near": "exp1_drive_near"}
    for cid, ours_prefix in map_cases.items():
        for grid in (1, 2, 3):
            ours = summaries["%s_g%d" % (ours_prefix, grid)]
            ref_path = T007_RUNS / ("C_%s_g%d_summary_core.json" % (cid, grid))
            ref = jload(ref_path)
            rows.append(dict(case=cid, grid=grid,
                             three_wall_s=float(ours["wall_time_s"]),
                             two_wall_s=float(ref["wall_time_s"]),
                             wall_ratio=float(ours["wall_time_s"] / ref["wall_time_s"]),
                             three_proc_s=float(ours["process_time_s"]),
                             two_proc_s=float(ref["process_time_s"]),
                             proc_ratio=float(ours["process_time_s"] / ref["process_time_s"]),
                             three_substeps=int(ours["n_substeps"]),
                             two_substeps=int(ref["n_substeps"]),
                             substep_ratio=float(ours["n_substeps"] / ref["n_substeps"]),
                             three_solves=int(ours["stats"]["n_solve_calls"]),
                             two_solves=int(ref["stats"]["n_solve_calls"]),
                             solve_ratio=float(ours["stats"]["n_solve_calls"] / ref["stats"]["n_solve_calls"]),
                             three_newton_iters=int(ours["sum_newton_iters"]),
                             two_newton_iters=int(ref["sum_newton_iters"]),
                             iters_ratio=float(ours["sum_newton_iters"] / ref["sum_newton_iters"]),
                             three_max_nf_attempted=int(ours["stats"]["max_nf_depth_attempted"]),
                             two_max_nf_attempted=int(ref["stats"]["max_nf_depth_attempted"]),
                             three_newton_fail=int(ours["stats"]["n_newton_fail_candidates"]),
                             two_newton_fail=int(ref["stats"]["n_newton_fail_candidates"])))
    return rows


def main():
    root = attempt_root()
    params = jload(root / "params" / "experiment_params.json")
    gates = jload(root / "params" / "gates_layer2.json")
    index_rows = read_csv(RAW_ROOT.parent / "run_index.csv")
    summaries = {}
    for r in index_rows:
        summaries[r["run_id"]] = jload(run_files(r["run_id"])["summary"])
    grids = {g["grid"]: g for g in params["grids"]}

    # 1. per run numeric gates
    run_rows = []
    all_runs_numeric = True
    for rp in params["run_plan"]:
        rid = rp["run_id"]
        cid = rp["case_id"]
        grid = grids[int(rp["grid"])]
        res = check_run_numeric(rid, params["cases"][cid], grid, gates, params["physics"])
        res["group"] = rp["group"]
        run_rows.append(dict(
            run_id=rid, case_id=cid, grid=int(rp["grid"]), group=rp["group"],
            status=res["status"], run_numeric_pass=res["run_numeric_pass"],
            failed_checks=res["failed_checks"],
            max_newton_scaled_resid=res["metrics"]["max_newton_scaled_resid"],
            max_per_step_norm_energy=res["metrics"]["max_per_step_norm_energy"],
            cumulative_norm_energy=res["metrics"]["cumulative_norm_energy"],
            max_pair_resid=res["metrics"]["max_pair_resid"],
            wave=res["metrics"]["max_k_omega"], wlambda=res["metrics"]["max_k_lambda"],
            P_drift=res["metrics"]["P_drift"], P_scale=res["metrics"]["P_scale"],
            L_drift=res["metrics"]["L_drift"], L_scale=res["metrics"]["L_scale"],
            z_abs_max=res["metrics"]["z_abs_max"], min_d_nodes=res["metrics"]["min_d_nodes"],
            max_net_force_norm=res["metrics"]["max_net_force_norm"],
            max_net_torque_norm=res["metrics"]["max_net_torque_norm"],
            wall_time_s=float(summaries[rid]["wall_time_s"])))
        all_runs_numeric = all_runs_numeric and res["run_numeric_pass"]
    write_table("data/gates_by_run.csv", run_rows)

    # 2. convergence
    conv_rows, conv_all, _ = convergence_analysis(params, gates)
    write_table("data/convergence.csv", conv_rows)

    # 3. symmetry
    sym_rows, sym_all = symmetry_analysis(params, gates, summaries)
    write_table("data/symmetry.csv", sym_rows)

    # 4. coverage
    cov_rows, cov_all = coverage_and_specific(params, gates, summaries, None)
    write_table("data/coverage.csv", cov_rows)

    # 5. same step consistency
    ss_rows, ss_all, dg_sha = same_step_test(params, gates)
    ss_rows2 = []
    for r in ss_rows:
        r2 = dict(r)
        r2["dg_solver_sha256"] = dg_sha
        ss_rows2.append(r2)
    write_table("data/same_step_consistency.csv", ss_rows2)

    # 6. T007 reference check
    ref_rows, ref_all = reference_two_particle_check(params, gates, summaries)
    write_table("data/two_particle_reference_compare.csv", ref_rows)

    # 7. invariance
    inv_rows, inv_all = invariance_analysis(params, gates, summaries)
    write_table("data/invariance.csv", inv_rows)

    # 8. cost
    cost_rows = cost_analysis(params, summaries)
    write_table("data/cost_comparison.csv", cost_rows)

    # event per run summary
    ev_rows = []
    for rp in params["run_plan"]:
        rid = rp["run_id"]
        s = summaries[rid]
        ec = s["event_counts"]
        pt = s["pair_totals"]
        ev_rows.append(dict(
            run_id=rid, case_id=rp["case_id"], grid=int(rp["grid"]),
            contact_entries=int(ec["contact_entries"]),
            contact_exits=int(ec["contact_exits"]),
            contact_total_crossings=int(ec["contact_total_crossings"]),
            contact_stage_excursions=int(ec["contact_stage_excursions"]),
            cutoff_entries=int(ec["cutoff_entries"]),
            cutoff_exits=int(ec["cutoff_exits"]),
            cutoff_total_crossings=int(ec["cutoff_total_crossings"]),
            cutoff_stage_excursions=int(ec["cutoff_stage_excursions"]),
            pair01_entries=int(pt["01"]["contact_entries"]),
            pair01_exits=int(pt["01"]["contact_exits"]),
            pair02_entries=int(pt["02"]["contact_entries"]),
            pair02_exits=int(pt["02"]["contact_exits"]),
            pair12_entries=int(pt["12"]["contact_entries"]),
            pair12_exits=int(pt["12"]["contact_exits"]),
            max_simultaneous_contact_pairs=int(s["max_simultaneous_contact_pairs"]),
            n_steps_ge2_contact=int(s["n_steps_ge2_contact"]),
            n_steps_all3_contact=int(s["n_steps_all3_contact"]),
            n_steps_any_friction=int(s["n_steps_any_friction"]),
            max_nf_depth_attempted=int(s["stats"]["max_nf_depth_attempted"]),
            max_nf_depth_accepted=int(s["stats"]["max_nf_depth_accepted"]),
            n_newton_fail_candidates=int(s["stats"]["n_newton_fail_candidates"]),
            n_newton_bisect_splits=int(s["stats"]["n_newton_bisect_splits"]),
            n_pre_screen_rejects=int(s["stats"]["n_pre_screen_rejects"]),
            n_post_screen_rejects=int(s["stats"]["n_post_screen_rejects"]),
            wall_time_s=float(s["wall_time_s"])))
    write_table("data/events_by_run.csv", ev_rows)

    all_layer2 = bool(all_runs_numeric and conv_all and sym_all and cov_all
                      and ss_all and ref_all and inv_all)
    summary = dict(
        task="T008", attempt="a008",
        all_runs_numeric_pass=bool(all_runs_numeric),
        convergence_all_pass=bool(conv_all),
        symmetry_all_pass=bool(sym_all),
        coverage_all_pass=bool(cov_all),
        same_step_all_pass=bool(ss_all),
        two_particle_reference_all_pass=bool(ref_all),
        invariance_all_pass=bool(inv_all),
        all_layer2_pass=all_layer2,
        n_runs=len(params["run_plan"]),
        n_runs_numeric_pass=sum(1 for r in run_rows if r["run_numeric_pass"]),
        run_index_failures=[r["run_id"] for r in run_rows if not r["run_numeric_pass"]],
        convergence_table="data/convergence.csv",
        symmetry_table="data/symmetry.csv",
        coverage_table="data/coverage.csv",
        same_step_table="data/same_step_consistency.csv",
        reference_table="data/two_particle_reference_compare.csv",
        invariance_table="data/invariance.csv",
        cost_table="data/cost_comparison.csv",
        events_table="data/events_by_run.csv",
        gates_file="params/gates_layer2.json",
        dg_solver_sha256=dg_sha,
        raw_runs_source="runs/T008/a005/data/runs (read-only)",
        raw_attempt_manifest_sha256="9b5800546a20dadfc03d5d950626fa29c23fb11b17bf1a1f2e7344c27d129f73",
        corrected_from_analyzer_sha256="cae6e68be382d43d19d82ebf50c6f0050d4735bf62ee7702af8537c26aac8b2d",
        corrections=["union-schema CSV writer", "exp4 entry-time check per simultaneous epoch",
                     "invariance baseline events and ledger truncated to t<=T_inv"],
    )
    write_json_x("data/analysis_summary.json", summary)
    print("all_layer2_pass", all_layer2)
    print("flags", {k: v for k, v in summary.items()
                    if isinstance(v, bool)})
    print("run_index_failures", summary["run_index_failures"])
    if not all_layer2:
        print("conv_fail", [r["case_id"] for r in conv_rows if not r["pass_"]])
        print("sym_fail", [(r["check"], r["grid"]) for r in sym_rows if not r["pass_"]])
        print("cov_fail", [(r["check"], r.get("case"), r["grid"]) for r in cov_rows if not r["pass_"]])
        print("inv_fail", [(r["check"], r.get("case")) for r in inv_rows if not r["pass_"]])
        print("ss_fail", [r["case_id"] for r in ss_rows if not r["pass_"]])
        print("ref_fail", [(r["case_id"], r["grid"]) for r in ref_rows if not r["pass_"]])
    return 0 if all_layer2 else 1


if __name__ == "__main__":
    raise SystemExit(main())
