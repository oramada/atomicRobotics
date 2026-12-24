"""Run frozen T005 instantaneous contact checks against author material.internal.

Author outputs come from atomlab.material.internal (Kit path only).
Expected values come only from ref_contact.py (pure Python stdlib formulas).
Never writes outside runs/T005/a001 and never overwrites existing output files.
"""
import csv
import hashlib
import json
import math
import sys
import traceback
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parents[1]
ROOT = BASE.parents[2]
KIT = ROOT / "Atomic_Robot_Execution_Kit" / "Atomic_Robot_Execution_Kit"
sys.path.insert(0, str(KIT))
sys.path.insert(0, str(BASE / "src"))

from atomlab import material  # noqa: E402
import ref_contact as ref  # noqa: E402


def sub(a, b):
    return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]


def add(a, b):
    return [a[0] + b[0], a[1] + b[1], a[2] + b[2]]


def scale(s, a):
    return [s * a[0], s * a[1], s * a[2]]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def norm2(a):
    return math.sqrt(dot(a, a))


def maxabs(a):
    return max(abs(v) for v in a)


def maxabs_mat(m):
    return max(abs(v) for row in m for v in row)


def mat_vec(R, v):
    return [sum(R[i][j] * v[j] for j in range(3)) for i in range(3)]


def clean_list(a):
    return [[float(x) for x in row] for row in a]


def ref_state_from(st):
    return {
        "x": st["x"], "v": st["v"], "spin": st["spin"], "z": st["z"],
        "b": st["b"], "kappa": st["kappa"],
    }


def author_call(st, p_proto, static=False):
    v = np.zeros((2, 3), dtype=float) if static else np.asarray(st["v"], dtype=float)
    spin = np.zeros((2, 3), dtype=float) if static else np.asarray(st["spin"], dtype=float)
    return material.internal(
        np.asarray(st["x"], dtype=float),
        v,
        spin,
        np.asarray(st["z"], dtype=float),
        np.asarray(st["c"], dtype=float),
        float(st["u"]),
        float(st["gamma"]),
        p_proto,
    )


def author_to_json(out):
    return {
        "force": clean_list(out["force"]),
        "moment": clean_list(out["moment"]),
        "rate": [float(x) for x in out["rate"]],
        "loss": float(out["loss"]),
        "energy": float(out["energy"]),
        "grad": [float(x) for x in out["grad"]],
        "power": float(out["power"]),
        "drive": [float(x) for x in out["drive"]],
    }


class GateBook:
    def __init__(self, torque_origins):
        self.rows = []
        self.torque_origins = torque_origins

    def add(self, case_id, gate, passed, value, budget, detail=""):
        v = float(value) if value is not None and math.isfinite(value) else str(value)
        b = float(budget) if budget is not None else ""
        self.rows.append({
            "case_id": str(case_id),
            "gate": str(gate),
            "passed": bool(passed),
            "value": v,
            "budget": b,
            "detail": str(detail).replace("\n", " "),
        })

    def gate_vec(self, case_id, name, got, refv, atol, rtol):
        md = max(abs(a - b) for ga, ra in zip(got, refv) for a, b in zip(ga, ra))
        rinf = maxabs_mat(refv)
        budget = atol + rtol * rinf
        self.add(case_id, name, md <= budget, md, budget, f"ref_inf={rinf!r}")


def general_gates(book, cid, out_m, out_b, r, st, tol, prefix="", include_all=True):
    mF_ref = [r["F0"], r["F1"]]
    mT_ref = [r["T0"], r["T1"]]
    mdF_ref = [r["dF0"], r["dF1"]]
    mdT_ref = [r["dT0"], r["dT1"]]
    has_b = out_b is not None
    dF_a = clean_list(out_m["force"] - out_b["force"]) if has_b else None
    dT_a = clean_list(out_m["moment"] - out_b["moment"]) if has_b else None

    nonfinite = 0
    for arr in (out_m["force"], out_m["moment"], out_m["rate"], out_m["grad"]):
        for v in np.asarray(arr).ravel():
            if not math.isfinite(float(v)):
                nonfinite += 1
    if not (math.isfinite(out_m["loss"]) and math.isfinite(out_m["energy"])):
        nonfinite += 2
    book.add(cid, prefix + "G1_finite", nonfinite == 0, nonfinite, 0.0, "count of nonfinite entries")

    if include_all and has_b:
        bl = abs(float(out_b["loss"]))
        book.add(cid, prefix + "G2_baseline_zero_loss", bl <= 1e-12, bl, 1e-12)

    book.gate_vec(cid, prefix + "G3_full_force_ref", clean_list(out_m["force"]), mF_ref, tol["force_abs"], tol["force_rel"])
    book.gate_vec(cid, prefix + "G4_full_moment_ref", clean_list(out_m["moment"]), mT_ref, tol["torque_abs"], tol["torque_rel"])
    if has_b:
        book.gate_vec(cid, prefix + "G5_dissip_force_ref", dF_a, mdF_ref, tol["force_abs"], tol["force_rel"])
        book.gate_vec(cid, prefix + "G6_dissip_moment_ref", dT_a, mdT_ref, tol["torque_abs"], tol["torque_rel"])
    loss_a = float(out_m["loss"])
    loss_r = r["loss_ref"]
    book.add(cid, prefix + "G7_loss_ref", abs(loss_a - loss_r) <= tol["loss_abs"] + tol["loss_rel"] * abs(loss_r),
             abs(loss_a - loss_r), tol["loss_abs"] + tol["loss_rel"] * abs(loss_r))
    book.add(cid, prefix + "G8_loss_nonneg", loss_a >= -1e-12, loss_a, -1e-12, "lower bound >= -1e-12")

    ea, er = float(out_m["energy"]), r["energy_ref"]
    eb = tol["energy_abs"] + tol["energy_rel"] * abs(er)
    book.add(cid, prefix + "G12_energy_independent_of_motion", abs(ea - er) <= eb, abs(ea - er), eb)

    if not include_all or not has_b:
        return dF_a, dT_a

    sF = [dF_a[0][k] + dF_a[1][k] for k in range(3)]
    fsum_budget = 1e-11 + 1e-11 * (maxabs(dF_a[0]) + maxabs(dF_a[1]))
    book.add(cid, prefix + "G9_force_sum_zero", maxabs(sF) <= fsum_budget, maxabs(sF), fsum_budget)

    for idx, O in enumerate(book.torque_origins):
        M_res = [0.0, 0.0, 0.0]
        M_scale = 0.0
        for i in range(2):
            rel_pos = sub(st["x"][i], O)
            orb = cross(rel_pos, dF_a[i])
            M_res = add(M_res, add(orb, dT_a[i]))
            M_scale += norm2(rel_pos) * norm2(dF_a[i]) + norm2(dT_a[i])
        mb = 1e-13 + 1e-11 * M_scale
        book.add(cid, prefix + f"G10_total_moment_about_origin_O{idx}", maxabs(M_res) <= mb, maxabs(M_res), mb,
                 f"M_scale={M_scale!r}")

    P_mech = 0.0
    P_scale = loss_a
    for i in range(2):
        pf = dot(dF_a[i], st["v"][i])
        pt = dot(dT_a[i], st["spin"][i])
        P_mech += pf + pt
        P_scale += abs(pf) + abs(pt)
    pb = 1e-12 + 1e-11 * P_scale
    book.add(cid, prefix + "G11_mechanical_power", abs(P_mech + loss_a) <= pb, abs(P_mech + loss_a), pb,
             f"P_mech={P_mech!r}, loss={loss_a!r}")
    return dF_a, dT_a


def tag_gates(book, case, out_m, dF_a, dT_a, r):
    cid = case["id"]
    st = case["state"]
    tags = case["tags"]
    loss_a = float(out_m["loss"])
    n_u = scale(1.0 / norm2(sub(st["x"][1], st["x"][0])), sub(st["x"][1], st["x"][0]))

    def tag_loss_zero():
        book.add(cid, "tag_loss_zero", abs(loss_a) <= 1e-12, abs(loss_a), 1e-12)

    def tag_dissip_zero():
        mf = maxabs_mat(dF_a)
        mt = maxabs_mat(dT_a)
        book.add(cid, "tag_dissip_zero_F", mf <= 1e-11, mf, 1e-11)
        book.add(cid, "tag_dissip_zero_T", mt <= 1e-12, mt, 1e-12)

    def tag_torque_zero():
        mm = maxabs_mat(clean_list(out_m["moment"]))
        mt = maxabs_mat(dT_a)
        book.add(cid, "tag_torque_zero_full_moment", mm <= 1e-12, mm, 1e-12)
        book.add(cid, "tag_torque_zero_dT", mt <= 1e-12, mt, 1e-12)

    def tag_friction_pos():
        nf = norm2(dF_a[0])
        book.add(cid, "tag_friction_loss_positive", loss_a > 1e-9, loss_a, 1e-9, "strict > lower bound")
        book.add(cid, "tag_friction_force_norm_positive", nf > 1e-4, nf, 1e-4, "strict > lower bound")

    for tg in tags:
        if tg == "loss_zero":
            tag_loss_zero()
        elif tg == "dissip_zero":
            tag_dissip_zero()
        elif tg == "torque_zero":
            tag_torque_zero()
        elif tg == "separation_zero_dissip":
            tag_loss_zero()
            tag_dissip_zero()
            tag_torque_zero()
            mf = maxabs_mat(clean_list(out_m["force"]))
            book.add(cid, "tag_separation_conservative_still_present", mf > 1e-3, mf, 1e-3, "strict > lower bound")
        elif tg == "approach_active":
            wn = r["wn"]
            book.add(cid, "tag_approach_ref_wn_negative", wn < 0.0, wn, 0.0, "strict < 0")
            book.add(cid, "tag_approach_loss_positive", loss_a > 1e-9, loss_a, 1e-9, "strict > lower bound")
            push = dot(dF_a[0], scale(-1.0, n_u))
            book.add(cid, "tag_approach_push_apart_on_i", push > 0.0, push, 0.0, "dot(dF_0, -n) strict > 0")
        elif tg == "normal_only":
            dF0 = dF_a[0]
            proj = dot(dF0, n_u)
            trans = sub(dF0, scale(proj, n_u))
            tn = norm2(trans)
            book.add(cid, "tag_normal_only_transverse_zero", tn <= 1e-11, tn, 1e-11)
            mt = maxabs_mat(dT_a)
            book.add(cid, "tag_normal_only_dT_zero", mt <= 1e-12, mt, 1e-12)
        elif tg == "tangential_only":
            wn = r["wn"]
            book.add(cid, "tag_tangential_ref_wn_zero", abs(wn) <= 1e-12, abs(wn), 1e-12)
            dF0 = dF_a[0]
            ncomp = abs(dot(dF0, n_u))
            ncomp_b = 1e-11 + 1e-11 * norm2(dF0)
            book.add(cid, "tag_tangential_normal_force_zero", ncomp <= ncomp_b, ncomp, ncomp_b)
            wt = r["wt"]
            denom = norm2(dF0) * norm2(wt)
            cosv = dot(dF0, wt) / denom if denom > 0 else -1.0
            book.add(cid, "tag_tangential_cos_alignment", denom > 0 and cosv >= 0.999999999999, cosv, 0.999999999999,
                     "cos >= lower bound")
        elif tg == "friction_positive_loss":
            tag_friction_pos()
        elif tg == "spin_only":
            vm = maxabs_mat(st["v"])
            book.add(cid, "tag_spin_only_input_v_zero", vm == 0.0, vm, 0.0)
            tag_friction_pos()
        elif tg == "no_slip_despite_motion":
            moving = max(maxabs_mat(st["v"]), maxabs_mat(st["spin"]))
            book.add(cid, "tag_motion_input_nonzero", moving > 0.0, moving, 0.0, "strict > 0")
            tag_loss_zero()
            tag_dissip_zero()
            tag_torque_zero()
        elif tg == "boundary_below_active":
            book.add(cid, "tag_boundary_below_loss_positive", loss_a > 1e-9, loss_a, 1e-9, "strict > lower bound")
            nf = norm2(dF_a[0])
            book.add(cid, "tag_boundary_below_force_positive", nf > 1e-4, nf, 1e-4, "strict > lower bound")
        elif tg == "at_q1_zero_dissip":
            tag_loss_zero()
            tag_dissip_zero()
            tag_torque_zero()
            mf = maxabs_mat(clean_list(out_m["force"]))
            book.add(cid, "tag_q1_conservative_force_zero", mf <= 1e-12, mf, 1e-12)
        elif tg == "above_q1_cohesive_no_dissip":
            tag_loss_zero()
            tag_dissip_zero()
            tag_torque_zero()
            coh_pull = dot(clean_list(out_m["force"])[0], n_u)
            book.add(cid, "tag_cohesive_attraction_present", coh_pull > 1e-9, coh_pull, 1e-9, "dot(F[0], n) strict > 1e-9")
        elif tg == "boundary_cutoff_no_dissip":
            tag_loss_zero()
            tag_dissip_zero()
            tag_torque_zero()
            mf = maxabs_mat(clean_list(out_m["force"]))
            book.add(cid, "tag_cutoff_conservative_force_zero", mf <= 1e-11, mf, 1e-11)
        elif tg == "far_noncontact":
            tag_loss_zero()
            tag_dissip_zero()
            tag_torque_zero()
            mf = maxabs_mat(clean_list(out_m["force"]))
            book.add(cid, "tag_far_conservative_force_zero", mf <= 1e-11, mf, 1e-11)
        elif tg in ("regularization_sweep", "u_pair_compare", "core_guard", "mixed_active"):
            # Descriptive category/group labels: prereg section 5 assigns them no extra tag gate.
            pass
        else:
            book.add(cid, "unknown_tag_" + tg, False, 1.0, 0.0, "unrecognized tag in frozen cases.json")


def transform_state(st, kind, meta):
    out = {k: (list(v) if isinstance(v, list) else v) for k, v in st.items()}
    out["x"] = [list(row) for row in st["x"]]
    out["v"] = [list(row) for row in st["v"]]
    out["spin"] = [list(row) for row in st["spin"]]
    out["c"] = [list(row) for row in st["c"]]
    out["b"] = list(st["b"])
    out["kappa"] = list(st["kappa"])
    if kind == "label_swap":
        for k in ("x", "v", "spin", "z", "c", "b", "kappa"):
            out[k] = out[k][::-1]
        return out
    if kind == "rigid_rotation":
        R = meta["rotation_matrix"]
        Or = meta["rotation_origin"]
        out["x"] = [add(Or, mat_vec(R, sub(xi, Or))) for xi in out["x"]]
        out["v"] = [mat_vec(R, vi) for vi in out["v"]]
        out["spin"] = [mat_vec(R, wi) for wi in out["spin"]]
        return out
    if kind == "velocity_boost":
        Vb = meta["velocity_boost"]
        out["v"] = [add(vi, Vb) for vi in out["v"]]
        return out
    raise ValueError("unknown symmetry kind " + kind)


def write_csv_new(path, fieldnames, rows):
    with open(path, "x", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for row in rows:
            w.writerow(row)


def write_json_new(path, obj):
    with open(path, "x", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, allow_nan=False)
        f.write("\n")


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    params = json.loads((BASE / "params/t005_params.json").read_text(encoding="utf-8"))
    bundle = json.loads((BASE / "params/cases.json").read_text(encoding="utf-8"))
    proto = json.loads((KIT / "protocol.json").read_text(encoding="utf-8"))
    p_proto = proto["physics"]
    tol = params["tolerances"]

    sc = ref.run_self_checks(p_proto, bundle["cases"])
    if not sc["pass"]:
        print(json.dumps(sc, indent=2))
        return 2

    book = GateBook(bundle["meta"]["torque_origins"])
    raw_cases = {}
    raw_sym = []
    exceptions = []
    cases = bundle["cases"]
    by_id = {c["id"]: c for c in cases}

    # Cache all main author runs for group/symmetry comparisons.
    author_main = {}
    author_base = {}

    for case in cases:
        cid = case["id"]
        st = case["state"]
        if case["expect_core_fault"]:
            try:
                out_fault = author_call(st, p_proto, static=False)
                book.add(cid, "G_guard_core_separation", False, 0.0, 1.0,
                         "expected ValueError but returned loss=" + repr(float(out_fault["loss"])))
                raw_cases[cid] = {"state": st, "guard_returned": author_to_json(out_fault)}
            except Exception as e:  # noqa: BLE001
                ok = isinstance(e, ValueError) and ("core separation" in str(e))
                book.add(cid, "G_guard_core_separation", ok, 1.0 if ok else 0.0, 1.0,
                         f"exception_type={type(e).__name__}; message={e}")
                raw_cases[cid] = {"state": st, "guard_exception_type": type(e).__name__, "guard_message": str(e)}
            continue

        try:
            out_m = author_call(st, p_proto, static=False)
            out_b = author_call(st, p_proto, static=True)
            author_main[cid] = out_m
            author_base[cid] = out_b
            r = ref.evaluate_state(ref_state_from(st), p_proto)
            dF_a, dT_a = general_gates(book, cid, out_m, out_b, r, st, tol)
            tag_gates(book, case, out_m, dF_a, dT_a, r)
            raw_cases[cid] = {
                "category": case["category"], "tags": case["tags"], "state": st,
                "author": author_to_json(out_m), "baseline": author_to_json(out_b),
                "reference": r,
            }
        except Exception as e:  # noqa: BLE001
            exceptions.append({"case_id": cid, "traceback": traceback.format_exc()})
            book.add(cid, "unexpected_exception", False, 1.0, 0.0, f"{type(e).__name__}: {e}")
            raw_cases[cid] = {"state": st, "exception": f"{type(e).__name__}: {e}"}

    # Regularization sweep group gates (pre-registered).
    sweep_ids = bundle["meta"]["sweep_case_ids"]
    sweep_lams = bundle["meta"]["sweep_lams"]
    sweep_rows_info = []
    sweep_ok_ids = all(sid in author_main for sid in sweep_ids)
    if sweep_ok_ids:
        norms = []
        losses = []
        for sid, lam in zip(sweep_ids, sweep_lams):
            dFa = clean_list(author_main[sid]["force"] - author_base[sid]["force"])
            fnorm = norm2(dFa[0])
            lval = float(author_main[sid]["loss"])
            norms.append(fnorm)
            losses.append(lval)
            sweep_rows_info.append({"case_id": sid, "lam": lam, "dF0_norm": fnorm, "loss": lval})
        for idx in range(len(sweep_ids) - 1):
            target_id = sweep_ids[idx + 1]
            # Prereg non-decreasing rule: next + tol >= prev, i.e. prev - next <= tol.
            diff_f = norms[idx] - norms[idx + 1]
            book.add(target_id, f"sweep_monotone_force_after_{sweep_ids[idx]}",
                     diff_f <= 1e-11, diff_f, 1e-11, f"prev_norm={norms[idx]!r}, next_norm={norms[idx + 1]!r}")
            diff_l = losses[idx] - losses[idx + 1]
            book.add(target_id, f"sweep_monotone_loss_after_{sweep_ids[idx]}",
                     diff_l <= 1e-12, diff_l, 1e-12, f"prev_loss={losses[idx]!r}, next_loss={losses[idx + 1]!r}")
        # Zero-slip member Z_reg_0 explicitly checked under sweep gate names.
        z0_fn = norms[0]
        z0_ls = losses[0]
        book.add(sweep_ids[0], "sweep_zero_slip_force_zero", z0_fn <= 1e-11, z0_fn, 1e-11)
        book.add(sweep_ids[0], "sweep_zero_slip_loss_zero", abs(z0_ls) <= 1e-12, abs(z0_ls), 1e-12)
        # Linear regularization regime at lam = 1e-5 (index 1).
        lam1 = sweep_lams[1]
        r1_ref = ref.evaluate_state(ref_state_from(by_id[sweep_ids[1]]["state"]), p_proto)
        mu = p_proto["mu"]
        eps = p_proto["epsilon"]
        denom_lin = mu * r1_ref["Nij"] * lam1 / eps
        ratio_lin = norms[1] / denom_lin if denom_lin > 0 else float("nan")
        book.add(sweep_ids[1], "sweep_small_slip_linear_ratio_window",
                 (not math.isnan(ratio_lin)) and tol["small_slip_ratio_min"] <= ratio_lin <= tol["small_slip_ratio_max"],
                 ratio_lin, tol["small_slip_ratio_max"], "window [0.999, 1.001]")

    # u-pair invariance comparison C_mix_1 (u=0) vs C_mix_1_u065 (u=0.65).
    u_ids = bundle["meta"]["u_compare_pair"]
    if all(uid in author_main for uid in u_ids):
        uo, ub = author_main[u_ids[0]], author_main[u_ids[1]]
        book.gate_vec(u_ids[0], "pair_u_independence_force", clean_list(uo["force"]), clean_list(ub["force"]),
                      tol["force_abs"], tol["force_rel"])
        book.gate_vec(u_ids[0], "pair_u_independence_moment", clean_list(uo["moment"]), clean_list(ub["moment"]),
                      tol["torque_abs"], tol["torque_rel"])
        la, lb = float(uo["loss"]), float(ub["loss"])
        book.add(u_ids[0], "pair_u_independence_loss", abs(la - lb) <= tol["loss_abs"] + tol["loss_rel"] * abs(la),
                 abs(la - lb), tol["loss_abs"] + tol["loss_rel"] * abs(la))

    # Symmetry specs.
    meta = bundle["meta"]
    for spec in bundle["symmetry_specs"]:
        sid = spec["id"]
        kind = spec["kind"]
        base_st = by_id[spec["base_case_id"]]["state"]
        st_t = transform_state(base_st, kind, meta)
        try:
            out_orig = author_main.get(spec["base_case_id"]) or author_call(base_st, p_proto, static=False)
            out_s = author_call(st_t, p_proto, static=False)
            out_sb = author_call(st_t, p_proto, static=True)
            rt = ref.evaluate_state(ref_state_from(st_t), p_proto)
            # Independent reference checks G1, G3-G8, G12 on transformed state (with baseline for G5/G6).
            general_gates(book, sid, out_s, out_sb, rt, st_t, tol, prefix="ref_", include_all=False)
            F_orig = clean_list(out_orig["force"])
            T_orig = clean_list(out_orig["moment"])
            if kind == "label_swap":
                exp_F = F_orig[::-1]
                exp_T = T_orig[::-1]
            elif kind == "rigid_rotation":
                R = meta["rotation_matrix"]
                exp_F = [mat_vec(R, row) for row in F_orig]
                exp_T = [mat_vec(R, row) for row in T_orig]
            else:
                exp_F = F_orig
                exp_T = T_orig
            book.gate_vec(sid, "sym_transform_force", clean_list(out_s["force"]), exp_F, tol["force_abs"], tol["force_rel"])
            book.gate_vec(sid, "sym_transform_moment", clean_list(out_s["moment"]), exp_T, tol["torque_abs"], tol["torque_rel"])
            lo, ls = float(out_orig["loss"]), float(out_s["loss"])
            lbudget = tol["loss_abs"] + tol["loss_rel"] * abs(lo)
            book.add(sid, "sym_transform_loss", abs(ls - lo) <= lbudget, abs(ls - lo), lbudget)
            raw_sym.append({
                "id": sid, "kind": kind, "base_case_id": spec["base_case_id"],
                "transformed_state": st_t, "author": author_to_json(out_s),
                "baseline": author_to_json(out_sb), "reference": rt,
            })
        except Exception as e:  # noqa: BLE001
            exceptions.append({"case_id": sid, "traceback": traceback.format_exc()})
            book.add(sid, "sym_unexpected_exception", False, 1.0, 0.0, f"{type(e).__name__}: {e}")

    # Per-case and per-symmetry pass rollups.
    failed_rows = [r for r in book.rows if not r["passed"]]
    case_results = []
    per_category = {}
    for case in cases:
        cid = case["id"]
        cat = case["category"]
        crows = [r for r in book.rows if r["case_id"] == cid]
        cfail = [r["gate"] for r in crows if not r["passed"]]
        ok = len(crows) > 0 and len(cfail) == 0
        rc = raw_cases.get(cid, {})
        rr = rc.get("reference", {})
        au = rc.get("author", {})
        ba = rc.get("baseline", {})
        loss_a = au.get("loss", float("nan"))
        entry = {
            "case_id": cid, "category": cat, "q_label": case["q_label"], "pass": ok,
            "gate_count": len(crows), "failed_gates": ";".join(cfail),
            "loss_author": loss_a, "loss_ref": rr.get("loss_ref", float("nan")),
            "q_ref": rr.get("q", float("nan")), "wn_ref": rr.get("wn", float("nan")),
            "wt_norm_ref": rr.get("wt_norm", float("nan")), "Nij_ref": rr.get("Nij", float("nan")),
        }
        case_results.append(entry)
        pc = per_category.setdefault(cat, {"total": 0, "passed": 0})
        pc["total"] += 1
        if ok:
            pc["passed"] += 1

    sym_results = []
    sym_passed = 0
    for spec in bundle["symmetry_specs"]:
        sid = spec["id"]
        srows = [r for r in book.rows if r["case_id"] == sid]
        sfail = [r["gate"] for r in srows if not r["passed"]]
        ok = len(srows) > 0 and len(sfail) == 0
        if ok:
            sym_passed += 1
        sym_results.append({
            "id": sid, "kind": spec["kind"], "base_case_id": spec["base_case_id"],
            "pass": ok, "gate_count": len(srows), "failed_gates": ";".join(sfail),
        })

    # Aggregate max errors and residuals for transparent reporting.
    max_errs = {k: 0.0 for k in ["force_full", "force_dissip", "moment_full", "moment_dissip", "loss", "energy"]}
    max_resid = {k: 0.0 for k in ["force_sum", "moment_sum", "power"]}
    for cid, rc in raw_cases.items():
        if "author" not in rc:
            continue
        au, ba, rr = rc["author"], rc["baseline"], rc["reference"]
        st = rc["state"]
        mF_ref = [rr["F0"], rr["F1"]]
        mT_ref = [rr["T0"], rr["T1"]]
        max_errs["force_full"] = max(max_errs["force_full"], max(abs(a - b) for ga, ra in zip(au["force"], mF_ref) for a, b in zip(ga, ra)))
        max_errs["moment_full"] = max(max_errs["moment_full"], max(abs(a - b) for ga, ra in zip(au["moment"], mT_ref) for a, b in zip(ga, ra)))
        max_errs["loss"] = max(max_errs["loss"], abs(au["loss"] - rr["loss_ref"]))
        max_errs["energy"] = max(max_errs["energy"], abs(au["energy"] - rr["energy_ref"]))
        dFa = [[au["force"][i][k] - ba["force"][i][k] for k in range(3)] for i in range(2)]
        dTa = [[au["moment"][i][k] - ba["moment"][i][k] for k in range(3)] for i in range(2)]
        max_errs["force_dissip"] = max(max_errs["force_dissip"], max(abs(a - b) for ga, ra in zip(dFa, [rr["dF0"], rr["dF1"]]) for a, b in zip(ga, ra)))
        max_errs["moment_dissip"] = max(max_errs["moment_dissip"], max(abs(a - b) for ga, ra in zip(dTa, [rr["dT0"], rr["dT1"]]) for a, b in zip(ga, ra)))
        max_resid["force_sum"] = max(max_resid["force_sum"], maxabs([dFa[0][k] + dFa[1][k] for k in range(3)]))
        for O in meta["torque_origins"]:
            M_res = [0.0, 0.0, 0.0]
            for i in range(2):
                M_res = add(M_res, add(cross(sub(st["x"][i], O), dFa[i]), dTa[i]))
            max_resid["moment_sum"] = max(max_resid["moment_sum"], maxabs(M_res))
        P_mech = sum(dot(dFa[i], st["v"][i]) + dot(dTa[i], st["spin"][i]) for i in range(2))
        max_resid["power"] = max(max_resid["power"], abs(P_mech + au["loss"]))

    all_pass = (len(failed_rows) == 0 and len(exceptions) == 0
                and all(r["pass"] for r in case_results) and sym_passed == len(bundle["symmetry_specs"]))

    env = {
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "executable": sys.executable,
        "material_module_file": str(Path(material.__file__).resolve()),
        "material_module_sha256": sha256(material.__file__),
    }
    summary = {
        "all_pass": all_pass,
        "environment": env,
        "frozen_hashes": {
            "pre_registration.md": sha256(BASE / "pre_registration.md"),
            "params/t005_params.json": sha256(BASE / "params/t005_params.json"),
            "params/cases.json": sha256(BASE / "params/cases.json"),
            "src/ref_contact.py": sha256(BASE / "src/ref_contact.py"),
        },
        "counts": {
            "cases_total": len(case_results),
            "cases_passed": sum(1 for r in case_results if r["pass"]),
            "symmetry_total": len(sym_results),
            "symmetry_passed": sym_passed,
            "gate_total": len(book.rows),
            "gate_passed": len(book.rows) - len(failed_rows),
            "gate_failed": len(failed_rows),
            "unexpected_exceptions": len(exceptions),
        },
        "per_category": per_category,
        "max_abs_errors": max_errs,
        "max_conservation_residuals": max_resid,
        "sweep_table": sweep_rows_info,
        "first_discrepancy": failed_rows[0] if failed_rows else None,
        "prereg_gate_failures": failed_rows,
    }

    write_json_new(BASE / "data/raw_outputs.json", {
        "cases": raw_cases, "symmetry": raw_sym, "exceptions": exceptions, "reference_selfcheck": sc,
    })
    write_csv_new(BASE / "data/case_results.csv",
                  ["case_id", "category", "q_label", "q_ref", "pass", "gate_count", "failed_gates",
                   "loss_author", "loss_ref", "wn_ref", "wt_norm_ref", "Nij_ref"], case_results)
    write_csv_new(BASE / "data/gate_results.csv",
                  ["case_id", "gate", "passed", "value", "budget", "detail"], book.rows)
    write_csv_new(BASE / "data/symmetry_results.csv",
                  ["id", "kind", "base_case_id", "pass", "gate_count", "failed_gates"], sym_results)
    write_json_new(BASE / "data/summary.json", summary)

    print(json.dumps({k: summary[k] for k in ("all_pass", "counts", "per_category", "max_abs_errors", "max_conservation_residuals", "first_discrepancy")}, indent=2))
    return 0 if all_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
