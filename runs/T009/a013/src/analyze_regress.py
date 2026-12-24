"""T009 a013 Part 10 regression analysis.

Reads read-only T008 a005 baselines (exp2, exp4, exp6, exp1_enter g2/g3) and
a012 regression runs (candidate T009-C and R1 baseline). Writes symmetry,
two-particle degeneracy, numerical health, cost and accuracy tables plus two
figures. No trajectory is run here.
"""
import sys
sys.dont_write_bytecode = True

import csv
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[4]
T008 = REPO / "runs" / "T008" / "a005"
A012 = REPO / "runs" / "T009" / "a012"
sys.path.insert(0, str(ROOT / "src"))
from common_t008 import write_csv_x, write_json_x  # noqa: E402
import svgplot  # noqa: E402

FIELDS = ("x", "v", "w", "z")
TOL = dict(x=1e-5, v=1e-3, w=1e-2, z=1e-5)
FLOOR = dict(x=1e-13, v=1e-12, w=1e-10, z=1e-12)
T_EARLY = 0.0003125


def read_csv(path):
    with open(path, "r", encoding="ascii", newline="") as fh:
        return list(csv.DictReader(fh))


def load_states(path):
    rows = read_csv(path)
    n = len(rows)
    t = np.zeros(n)
    x = np.zeros((n, 3, 3))
    v = np.zeros((n, 3, 3))
    w = np.zeros((n, 3, 3))
    z = np.zeros((n, 3))
    for ri, r in enumerate(rows):
        t[ri] = float(r["t"])
        for i in range(3):
            for k in range(3):
                x[ri, i, k] = float(r["x%d_%d" % (i, k)])
                v[ri, i, k] = float(r["v%d_%d" % (i, k)])
                w[ri, i, k] = float(r["w%d_%d" % (i, k)])
            z[ri, i] = float(r["z%d" % i])
    return dict(t=t, x=x, v=v, w=w, z=z, n=n)


def align(A, B, tol=1e-11):
    ia, ib = [], []
    tb = B["t"]
    for i, tt in enumerate(A["t"]):
        j = int(np.searchsorted(tb, tt))
        best = None
        for jj in (j - 1, j):
            if 0 <= jj < len(tb):
                e = abs(tb[jj] - tt)
                if best is None or e < best[0]:
                    best = (e, jj)
        if best is not None and best[0] <= tol:
            ia.append(i)
            ib.append(best[1])
    return np.array(ia, dtype=int), np.array(ib, dtype=int)


def interp_exact_sq(t, s, lo, hi):
    total = 0.0
    for k in range(len(t) - 1):
        ta, tb = t[k], t[k + 1]
        a, b = max(ta, lo), min(tb, hi)
        if b <= a:
            continue
        dt = tb - ta
        s0, s1 = s[k], s[k + 1]
        fa = s0 + (s1 - s0) * (a - ta) / dt
        fb = s0 + (s1 - s0) * (b - ta) / dt
        total += (b - a) * (fa * fa + fa * fb + fb * fb) / 3.0
    return float(total)


def diff_metrics(A, B, f, tlim=None):
    ia, ib = align(A, B)
    t = A["t"][ia]
    if tlim is not None:
        keep = t <= tlim
        ia, ib, t = ia[keep], ib[keep], t[keep]
    nt = len(t)
    if nt == 0:
        return dict(n_times=0, rms=0.0, rms_tw=0.0, max_abs=0.0, max_abs_t=0.0)
    D = A[f][ia] - B[f][ib]
    comp = D.reshape(nt, -1)
    spatial = np.mean(comp * comp, axis=1)
    absd = np.abs(comp)
    rms = float(np.sqrt(np.mean(comp * comp)))
    dur = float(t[-1] - t[0]) if nt >= 2 else 0.0
    rms_tw = rms
    if nt >= 2 and dur > 0:
        rms_tw = float(math.sqrt(max(0.0, interp_exact_sq(t, spatial, t[0], t[-1]) / dur)))
    max_abs = float(np.max(absd))
    ti, _ = np.unravel_index(int(np.argmax(absd)), absd.shape)
    return dict(n_times=int(nt), rms=rms, rms_tw=rms_tw, max_abs=max_abs, max_abs_t=float(t[ti]))


def sym_exp2(S):
    M = np.array([-1.0, 1.0, 1.0])
    W = np.array([1.0, -1.0, -1.0])
    x, v, w, z = S["x"], S["v"], S["w"], S["z"]
    return dict(
        mirror_x=float(max(np.max(np.abs(x[:, 0, :] - x[:, 2, :] * M)),
                           np.max(np.abs(x[:, 1, 0])))),
        mirror_v=float(max(np.max(np.abs(v[:, 0, :] - v[:, 2, :] * M)),
                           np.max(np.abs(v[:, 1, 0])))),
        mirror_w=float(max(np.max(np.abs(w[:, 0, :] - w[:, 2, :] * W)),
                           np.max(np.abs(w[:, 1, 1:])) )),
        mirror_z=float(np.max(np.abs(z[:, 0] - z[:, 2]))))


def sym_exp4(S):
    ang = 2.0 * math.pi / 3.0
    R = np.array([[math.cos(ang), -math.sin(ang), 0.0],
                  [math.sin(ang), math.cos(ang), 0.0],
                  [0.0, 0.0, 1.0]])
    x, v, w, z = S["x"], S["v"], S["w"], S["z"]
    mx = mv = mw = 0.0
    for i in range(3):
        j = (i + 1) % 3
        mx = max(mx, float(np.max(np.abs(x[:, j, :] - x[:, i, :] @ R.T))))
        mv = max(mv, float(np.max(np.abs(v[:, j, :] - v[:, i, :] @ R.T))))
        mw = max(mw, float(np.max(np.abs(w[:, j, :] - w[:, i, :] @ R.T))))
    mz = float(max(np.max(np.abs(z[:, 1] - z[:, 0])), np.max(np.abs(z[:, 2] - z[:, 0]))))
    d01 = np.linalg.norm(x[:, 0, :] - x[:, 1, :], axis=1)
    d02 = np.linalg.norm(x[:, 0, :] - x[:, 2, :], axis=1)
    d12 = np.linalg.norm(x[:, 1, :] - x[:, 2, :], axis=1)
    side = float(max(np.max(np.abs(d01 - d02)), np.max(np.abs(d01 - d12)),
                     np.max(np.abs(d02 - d12))))
    com_p = float(np.max(np.linalg.norm(x.mean(axis=1), axis=1)))
    com_v = float(np.max(np.linalg.norm(v.mean(axis=1), axis=1)))
    return dict(c3_x=mx, c3_v=mv, c3_w=mw, c3_z=mz, side=side, com_pos=com_p, com_vel=com_v)


def spatial_series(A, B, f, tlim):
    ia, ib = align(A, B)
    t = A["t"][ia]
    keep = t <= tlim
    ia, ib, t = ia[keep], ib[keep], t[keep]
    D = A[f][ia] - B[f][ib]
    s = np.sqrt(np.mean(D.reshape(len(t), -1) ** 2, axis=1))
    return t.tolist(), s.tolist()


def main():
    base_nom = lambda cid, g: T008 / "data" / "runs" / ("%s_g%d_nominal_states.csv" % (cid, g))
    base_tr = lambda cid, g: T008 / "data" / "runs" / ("%s_g%d_trajectory.csv" % (cid, g))
    base_sum = lambda cid, g: json.loads((T008 / "data" / "runs" / (
        "%s_g%d_summary_core.json" % (cid, g))).read_text(encoding="ascii"))
    reg_nom = lambda rid: A012 / "data" / "runs" / (rid + "_nominal_states.csv")
    reg_tr = lambda rid: A012 / "data" / "runs" / (rid + "_trajectory.csv")
    reg_sum = lambda rid: json.loads((A012 / "data" / "runs" / (
        rid + "_summary_core.json")).read_text(encoding="ascii"))

    idx = {r["run_id"]: r for r in read_csv(A012 / "data" / "regress_run_index.csv")}

    # ---------------- symmetry ----------------
    sym_rows = []
    sym = {}
    pairs = [("exp2_symmetric_squeeze", 3, "exp2_symmetric_squeeze_g3", "reg_exp2_fric_g3"),
             ("exp4_triangle_contraction", 3, "exp4_triangle_contraction_g3", "reg_exp4_fric_g3")]
    for cid, g, base_id, cand_id in pairs:
        for role, path in (("baseline_T008", base_tr(cid, g)), ("candidate_T009C", reg_tr(cand_id))):
            S = load_states(path)
            m = sym_exp2(S) if cid.startswith("exp2") else sym_exp4(S)
            m["case"] = cid
            m["grid"] = g
            m["role"] = role
            m["run_id"] = base_id if role.startswith("baseline") else cand_id
            sym_rows.append(m)
            sym[(cid, role)] = m
    sym_fields = ["case", "grid", "role", "run_id", "mirror_x", "mirror_v", "mirror_w", "mirror_z",
                  "c3_x", "c3_v", "c3_w", "c3_z", "side", "com_pos", "com_vel"]
    write_csv_x("data/regress_symmetry.csv", sym_fields, sym_rows)

    # ---------------- two-particle degeneracy ----------------
    two_rows = []
    two = {}
    cand_s = {g: load_states(reg_nom("reg_exp1_fric_g%d" % g)) for g in (2, 3)}
    base_s = {g: load_states(base_nom("exp1_enter", g)) for g in (2, 3)}
    for role, s in (("cand_g2", cand_s[2]), ("cand_g3", cand_s[3])):
        two_rows.append(dict(
            check="inert_far_particle", run=role,
            far_x_disp=float(np.max(np.linalg.norm(s["x"][:, 2, :] - s["x"][0, 2, :], axis=1))),
            far_v_abs=float(np.max(np.abs(s["v"][:, 2, :]))),
            far_w_abs=float(np.max(np.abs(s["w"][:, 2, :]))),
            far_z_abs=float(np.max(np.abs(s["z"][:, 2])))))
    for tag, A, B, f in (
            ("cand_g3_vs_base_g3", cand_s[3], base_s[3], None),
            ("base_g2_vs_base_g3", base_s[2], base_s[3], None),
            ("cand_g2_vs_cand_g3", cand_s[2], cand_s[3], None)):
        for fld in FIELDS:
            m = diff_metrics(A, B, fld)
            two_rows.append(dict(check="diff_" + tag + "_" + fld, run=tag,
                                 n_times=m["n_times"], rms=m["rms"], max_abs=m["max_abs"],
                                 max_abs_t=m["max_abs_t"]))
    write_csv_x("data/regress_two_particle.csv",
                ["check", "run", "far_x_disp", "far_v_abs", "far_w_abs", "far_z_abs",
                 "n_times", "rms", "max_abs", "max_abs_t"], two_rows)

    # ---------------- health and cost ----------------
    cand_ids = ["reg_exp2_fric_g3", "reg_exp4_fric_g3", "reg_exp6_fric_g2",
                "reg_exp6_fric_g3", "reg_exp1_fric_g2", "reg_exp1_fric_g3",
                "reg_r1_base_g3", "reg_r1_base_g4", "reg_r1_fric_g3", "reg_r1_fric_g4"]
    health_rows = []
    for rid in cand_ids:
        s = reg_sum(rid)
        st = s["stats"]
        health_rows.append(dict(
            run_id=rid, case=s["case_id"], grid=s["grid_index"], status=s["status"],
            n_substeps=s["n_substeps"], n_solve_calls=st["n_solve_calls"],
            n_newton_fail=st["n_newton_fail_candidates"],
            max_newton_scaled_resid=s["max_newton_scaled_resid"],
            ledger_identity_gap=s["ledger_identity_gap"],
            max_abs_R_disc_sub=s["max_abs_R_disc_sub"],
            min_d_nodes=s["min_d_nodes"], z_abs_max=s["z_abs_max"],
            max_norm_P_drift=s["max_norm_P_drift_from_init"],
            max_norm_L_drift=s["max_norm_L_drift_from_init"],
            max_k_friction=s.get("max_k_friction", 0.0),
            n_friction_pre=st.get("n_friction_pre_rejects", 0),
            n_friction_post=st.get("n_friction_post_rejects", 0),
            contact_exits=s["event_counts"]["contact_exits"],
            cutoff_exits=s["event_counts"]["cutoff_exits"],
            D_ct_total=sum(float(s["pair_totals"][p]["D_ct"]) for p in ("01", "02", "12")),
            D_cn_total=sum(float(s["pair_totals"][p]["D_cn"]) for p in ("01", "02", "12")),
            max_spin=s["max_spin"], max_speed=s["max_speed"],
            n_steps_all3_contact=s["n_steps_all3_contact"],
            n_steps_ge2_contact=s["n_steps_ge2_contact"],
            n_steps_any_friction=s["n_steps_any_friction"],
            q_min=s["q_min_nodes"]))
    write_csv_x("data/regress_health.csv", list(health_rows[0].keys()), health_rows)

    base_meta = {}
    for cid, g in (("exp2_symmetric_squeeze", 2), ("exp2_symmetric_squeeze", 3),
                   ("exp4_triangle_contraction", 2), ("exp4_triangle_contraction", 3),
                   ("exp6_broadcast_drive", 2), ("exp6_broadcast_drive", 3),
                   ("exp1_enter", 2), ("exp1_enter", 3)):
        base_meta[(cid, g)] = base_sum(cid, g)

    cost_rows = []
    cost_map = {}
    for cid, bid, cid2 in (
            ("exp2_symmetric_squeeze", "exp2_symmetric_squeeze", "reg_exp2_fric_g3"),
            ("exp4_triangle_contraction", "exp4_triangle_contraction", "reg_exp4_fric_g3"),
            ("exp6_broadcast_drive", "exp6_broadcast_drive", "reg_exp6_fric_g3"),
            ("exp1_enter", "exp1_enter", "reg_exp1_fric_g3")):
        g = 3
        b = base_meta[(cid, g)]
        c = reg_sum(cid2)
        row = dict(case=cid, grid=g, base_run="%s_g3" % bid, cand_run=cid2,
                   base_substeps=int(b["n_substeps"]), cand_substeps=int(c["n_substeps"]),
                   sub_ratio=float(c["n_substeps"]) / float(b["n_substeps"]),
                   base_solve=int(b["stats"]["n_solve_calls"]),
                   cand_solve=int(c["stats"]["n_solve_calls"]),
                   solve_ratio=float(c["stats"]["n_solve_calls"]) / float(b["stats"]["n_solve_calls"]),
                   base_wall=float(b["wall_time_s"]), cand_wall=float(c["wall_time_s"]),
                   wall_ratio=float(c["wall_time_s"]) / float(b["wall_time_s"]),
                   base_newton_fail=int(b["stats"]["n_newton_fail_candidates"]),
                   cand_newton_fail=int(c["stats"]["n_newton_fail_candidates"]),
                   cand_max_newton_resid=float(c["max_newton_scaled_resid"]),
                   cand_ledger_gap=float(c["ledger_identity_gap"]),
                   cand_max_k_friction=float(c.get("max_k_friction", 0.0)),
                   cand_friction_pre=int(c["stats"].get("n_friction_pre_rejects", 0)),
                   cand_friction_post=int(c["stats"].get("n_friction_post_rejects", 0)),
                   excessive_sub=bool(float(c["n_substeps"]) / float(b["n_substeps"]) > 2.0),
                   excessive_wall=bool(float(c["wall_time_s"]) / float(b["wall_time_s"]) > 3.0))
        row["excessive_any"] = bool(row["excessive_sub"] or row["excessive_wall"])
        cost_rows.append(row)
        cost_map[cid] = row
    write_csv_x("data/regress_cost.csv", list(cost_rows[0].keys()), cost_rows)

    # ---------------- accuracy ----------------
    acc_rows = []
    acc = {}

    def add_acc(tag, A, B, mode_label):
        for fld in FIELDS:
            full = diff_metrics(A, B, fld)
            early = diff_metrics(A, B, fld, T_EARLY)
            acc_rows.append(dict(comparison=tag, mode=mode_label, field=fld,
                                 n_times=full["n_times"], rms=full["rms"],
                                 rms_tw=full["rms_tw"], max_abs=full["max_abs"],
                                 max_abs_t=full["max_abs_t"],
                                 early_rms=early["rms"], early_max_abs=early["max_abs"],
                                 early_max_abs_t=early["max_abs_t"],
                                 tol=TOL[fld], within_tol=bool(full["rms"] <= TOL[fld]),
                                 early_within_tol=bool(early["rms"] <= TOL[fld])))
            acc[(tag, fld)] = dict(rms=full["rms"], max_abs=full["max_abs"],
                                   early_rms=early["rms"], early_max_abs=early["max_abs"])

    # exp6
    add_acc("exp6_cand_g2_vs_g3", load_states(reg_nom("reg_exp6_fric_g2")),
            load_states(reg_nom("reg_exp6_fric_g3")), "exp6")
    add_acc("exp6_base_g2_vs_g3", load_states(base_nom("exp6_broadcast_drive", 2)),
            load_states(base_nom("exp6_broadcast_drive", 3)), "exp6")
    add_acc("exp6_cand_g3_vs_base_g3", load_states(reg_nom("reg_exp6_fric_g3")),
            load_states(base_nom("exp6_broadcast_drive", 3)), "exp6")
    # R1
    r1 = {k: load_states(p) for k, p in (
        ("base_g3", reg_nom("reg_r1_base_g3")), ("base_g4", reg_nom("reg_r1_base_g4")),
        ("cand_g3", reg_nom("reg_r1_fric_g3")), ("cand_g4", reg_nom("reg_r1_fric_g4")))}
    add_acc("R1_base_g3_vs_g4", r1["base_g3"], r1["base_g4"], "R1")
    add_acc("R1_cand_g3_vs_g4", r1["cand_g3"], r1["cand_g4"], "R1")
    add_acc("R1_cand_g3_vs_base_g3", r1["cand_g3"], r1["base_g3"], "R1")
    add_acc("R1_cand_g4_vs_base_g4", r1["cand_g4"], r1["base_g4"], "R1")
    # exp1 two-particle comparisons recorded in accuracy table too
    add_acc("exp1_cand_g3_vs_base_g3", cand_s[3], base_s[3], "exp1")
    add_acc("exp1_cand_g2_vs_cand_g3", cand_s[2], cand_s[3], "exp1")
    add_acc("exp1_base_g2_vs_base_g3", base_s[2], base_s[3], "exp1")
    write_csv_x("data/regress_accuracy.csv",
                ["comparison", "mode", "field", "n_times", "rms", "rms_tw", "max_abs",
                 "max_abs_t", "early_rms", "early_max_abs", "early_max_abs_t", "tol",
                 "within_tol", "early_within_tol"], acc_rows)

    # ---------------- checks table ----------------
    chk = []

    def add_chk(name, value, threshold, passed, note=""):
        chk.append(dict(check=name, value=value, threshold=threshold,
                        passed=bool(passed), note=note))

    e2 = sym[("exp2_symmetric_squeeze", "candidate_T009C")]
    b2 = sym[("exp2_symmetric_squeeze", "baseline_T008")]
    add_chk("sym_exp2_mirror_x", e2["mirror_x"], 1e-9, e2["mirror_x"] <= 1e-9,
            "baseline %.3e" % b2["mirror_x"])
    add_chk("sym_exp2_mirror_v", e2["mirror_v"], 1e-8, e2["mirror_v"] <= 1e-8,
            "baseline %.3e" % b2["mirror_v"])
    add_chk("sym_exp2_mirror_w", e2["mirror_w"], 1e-7, e2["mirror_w"] <= 1e-7,
            "baseline %.3e" % b2["mirror_w"])
    add_chk("sym_exp2_mirror_z", e2["mirror_z"], 1e-9, e2["mirror_z"] <= 1e-9,
            "baseline %.3e" % b2["mirror_z"])
    e4 = sym[("exp4_triangle_contraction", "candidate_T009C")]
    b4 = sym[("exp4_triangle_contraction", "baseline_T008")]
    add_chk("sym_exp4_c3_x", e4["c3_x"], 1e-9, e4["c3_x"] <= 1e-9, "baseline %.3e" % b4["c3_x"])
    add_chk("sym_exp4_c3_v", e4["c3_v"], 1e-8, e4["c3_v"] <= 1e-8, "baseline %.3e" % b4["c3_v"])
    add_chk("sym_exp4_c3_w", e4["c3_w"], 1e-7, e4["c3_w"] <= 1e-7, "baseline %.3e" % b4["c3_w"])
    add_chk("sym_exp4_c3_z", e4["c3_z"], 1e-9, e4["c3_z"] <= 1e-9, "baseline %.3e" % b4["c3_z"])
    add_chk("sym_exp4_side", e4["side"], 1e-9, e4["side"] <= 1e-9, "baseline %.3e" % b4["side"])
    add_chk("sym_exp4_com_pos", e4["com_pos"], 1e-10, e4["com_pos"] <= 1e-10,
            "baseline %.3e" % b4["com_pos"])
    add_chk("sym_exp4_com_vel", e4["com_vel"], 1e-9, e4["com_vel"] <= 1e-9,
            "baseline %.3e" % b4["com_vel"])
    # two particle
    for row in two_rows:
        if row["check"] == "inert_far_particle" and row["run"] == "cand_g3":
            add_chk("exp1_far_particle_displacement", row["far_x_disp"], 1e-10,
                    row["far_x_disp"] <= 1e-10, "v %.2e w %.2e z %.2e" % (
                        row["far_v_abs"], row["far_w_abs"], row["far_z_abs"]))
    for fld in FIELDS:
        a = acc.get(("exp1_cand_g3_vs_base_g3", fld))
        if a is not None:
            add_chk("exp1_cand_g3_vs_base_g3_" + fld, a["rms"], TOL[fld], a["rms"] <= TOL[fld], "")
        a = acc.get(("exp1_cand_g2_vs_cand_g3", fld))
        if a is not None:
            add_chk("exp1_cand_g2_vs_g3_" + fld, a["rms"], TOL[fld], a["rms"] <= TOL[fld], "")
    # health
    hmap = {h["run_id"]: h for h in health_rows}
    for rid in cand_ids:
        h = hmap[rid]
        add_chk("health_status_" + rid, h["status"], "COMPLETED", h["status"] == "COMPLETED", "")
        add_chk("health_newton_resid_" + rid, h["max_newton_scaled_resid"], 1e-12,
                h["max_newton_scaled_resid"] <= 1e-12, "newton_fail %d" % h["n_newton_fail"])
        add_chk("health_energy_gap_" + rid, abs(h["ledger_identity_gap"]), 1e-10,
                abs(h["ledger_identity_gap"]) <= 1e-10, "")
        add_chk("health_R_disc_" + rid, h["max_abs_R_disc_sub"], 1e-10,
                h["max_abs_R_disc_sub"] <= 1e-10, "")
        add_chk("health_min_d_" + rid, h["min_d_nodes"], 0.035, h["min_d_nodes"] >= 0.035, "")
        add_chk("health_zmax_" + rid, h["z_abs_max"], 1.0, h["z_abs_max"] < 1.0, "")
    # no-newton-failure strict check (pre-registered C)
    for rid in cand_ids:
        h = hmap[rid]
        add_chk("strict_zero_newton_fail_" + rid, h["n_newton_fail"], 0, h["n_newton_fail"] == 0,
                "baseline_compare_required_for_exp6")
    # no new numerical failures vs baseline
    for cid, cid2 in (("exp2_symmetric_squeeze", "reg_exp2_fric_g3"),
                      ("exp4_triangle_contraction", "reg_exp4_fric_g3"),
                      ("exp6_broadcast_drive", "reg_exp6_fric_g3"),
                      ("exp1_enter", "reg_exp1_fric_g3")):
        b = base_meta[(cid, 3)]
        c = reg_sum(cid2)
        add_chk("no_new_newton_fail_vs_base_" + cid,
                int(c["stats"]["n_newton_fail_candidates"]),
                int(b["stats"]["n_newton_fail_candidates"]),
                int(c["stats"]["n_newton_fail_candidates"]) == int(b["stats"]["n_newton_fail_candidates"]),
                "baseline %d" % int(b["stats"]["n_newton_fail_candidates"]))
    # cost
    for cid in ("exp2_symmetric_squeeze", "exp4_triangle_contraction",
                "exp6_broadcast_drive", "exp1_enter"):
        cr = cost_map[cid]
        add_chk("cost_sub_ratio_" + cid, cr["sub_ratio"], 2.0, not cr["excessive_sub"],
                "wall_ratio %.3f" % cr["wall_ratio"])
        add_chk("cost_wall_ratio_" + cid, cr["wall_ratio"], 3.0, not cr["excessive_wall"],
                "sub_ratio %.3f" % cr["sub_ratio"])
    # accuracy exp6
    for fld in FIELDS:
        a = acc.get(("exp6_cand_g2_vs_g3", fld))
        if a is not None:
            add_chk("exp6_cand_g2_vs_g3_dense_" + fld, a["rms"], TOL[fld], a["rms"] <= TOL[fld], "")
        a = acc.get(("exp6_cand_g3_vs_base_g3", fld))
        if a is not None:
            add_chk("exp6_cand_g3_vs_base_g3_dense_" + fld, a["rms"], TOL[fld],
                    a["rms"] <= TOL[fld], "")
    # accuracy R1
    for fld in FIELDS:
        a = acc.get(("R1_cand_g3_vs_g4", fld))
        if a is not None:
            add_chk("R1_cand_g3_vs_g4_dense_" + fld, a["rms"], TOL[fld], a["rms"] <= TOL[fld], "")
    # activity R1
    hr1 = hmap["reg_r1_fric_g3"]
    add_chk("R1_activity_all3_contact", hr1["n_steps_all3_contact"], 0,
            hr1["n_steps_all3_contact"] > 0, "max_spin %.4g D_ct %.3e exits %d" % (
                hr1["max_spin"], hr1["D_ct_total"], hr1["contact_exits"]))
    add_chk("R1_activity_friction_work", hr1["D_ct_total"], 0.0, hr1["D_ct_total"] > 0.0, "")
    add_chk("R1_activity_spin", hr1["max_spin"], 1e-3, hr1["max_spin"] > 1e-3, "")

    write_csv_x("data/regress_checks.csv",
                ["check", "value", "threshold", "passed", "note"], chk)

    # ---------------- figures ----------------
    figs = []
    for f, tag in (("v", "v"), ("w", "w")):
        ser = []
        for label, A, B in (
                ("R1 baseline g3 vs g4", r1["base_g3"], r1["base_g4"]),
                ("R1 candidate g3 vs g4", r1["cand_g3"], r1["cand_g4"]),
                ("R1 candidate g3 vs baseline g3", r1["cand_g3"], r1["base_g3"])):
            xs, ys = spatial_series(A, B, f, 0.005)
            ser.append(dict(label=label, xs=xs, ys=ys))
        path = "data/figures/fig_reg_R1_%s_diff.svg" % tag
        svgplot.write_plot(path, "T009 a013: R1 spatial RMS of %s difference" % f,
                           "t (s)", "spatial RMS of %s difference" % f, ser, logy=True,
                           xlim=(0.0, 0.005))
        figs.append(path)
    e6c2 = load_states(reg_nom("reg_exp6_fric_g2"))
    e6c3 = load_states(reg_nom("reg_exp6_fric_g3"))
    e6b2 = load_states(base_nom("exp6_broadcast_drive", 2))
    e6b3 = load_states(base_nom("exp6_broadcast_drive", 3))
    for f, tag in (("v", "v"), ("w", "w")):
        ser = []
        for label, A, B in (
                ("exp6 baseline g2 vs g3", e6b2, e6b3),
                ("exp6 candidate g2 vs g3", e6c2, e6c3),
                ("exp6 candidate g3 vs baseline g3", e6c3, e6b3)):
            xs, ys = spatial_series(A, B, f, 0.2)
            ser.append(dict(label=label, xs=xs, ys=ys))
        path = "data/figures/fig_reg_exp6_%s_diff.svg" % tag
        svgplot.write_plot(path, "T009 a013: exp6 spatial RMS of %s difference" % f,
                           "t (s)", "spatial RMS of %s difference" % f, ser, logy=True,
                           xlim=(0.0, 0.2))
        figs.append(path)

    # ---------------- summary json ----------------
    summ = dict(task="T009", attempt="a013", part="Part 10 regression analysis",
                checks_failed=[c["check"] for c in chk if not c["passed"]],
                checks_total=len(chk),
                cost=cost_map,
                accuracy={k: v for k, v in acc.items()},
                symmetry={("%s_%s" % (k[0], k[1])): v for k, v in sym.items()},
                health={h["run_id"]: h for h in health_rows},
                figures=figs,
                files=["data/regress_symmetry.csv", "data/regress_two_particle.csv",
                       "data/regress_health.csv", "data/regress_cost.csv",
                       "data/regress_accuracy.csv", "data/regress_checks.csv"] + figs)
    write_json_x("data/regress_summary.json", summ)

    print("REG_ANALYSIS_DONE checks", len(chk), "failed", len(summ["checks_failed"]), "figs", len(figs))
    print("FAILED:", summ["checks_failed"])
    for cid in ("exp2_symmetric_squeeze", "exp4_triangle_contraction",
                "exp6_broadcast_drive", "exp1_enter"):
        cr = cost_map[cid]
        print("COST %-26s sub %d/%d (%.3f) wall %.2f/%.2f (%.3f) excessive %s/%s" % (
            cid, cr["cand_substeps"], cr["base_substeps"], cr["sub_ratio"],
            cr["cand_wall"], cr["base_wall"], cr["wall_ratio"],
            cr["excessive_sub"], cr["excessive_wall"]))
    for tag in ("exp6_cand_g2_vs_g3", "exp6_base_g2_vs_g3", "exp6_cand_g3_vs_base_g3",
                "R1_base_g3_vs_g4", "R1_cand_g3_vs_g4", "R1_cand_g3_vs_base_g3",
                "R1_cand_g4_vs_base_g4"):
        row = [r for r in acc_rows if r["comparison"] == tag]
        print("ACC %-24s %s" % (tag, " ".join("%s %.3e/%.3e" % (r["field"], r["rms"], r["early_rms"])
                                              for r in row)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
