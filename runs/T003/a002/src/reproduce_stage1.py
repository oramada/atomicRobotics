"""T003 Stage 1: reproduce T002 scenario A at T=0.2 and compare every step."""
import csv
import json
import os
import sys

import numpy as np

import common

DEAD = 1e-12
TOL = 1e-12


def old_turns(rows):
    qs = [r["q"] for r in rows]
    turns = []
    for i in range(1, len(rows) - 1):
        kind = None
        if qs[i] <= qs[i - 1] and qs[i] <= qs[i + 1] and qs[i] < 0.999:
            kind = "qmin"
        elif qs[i] >= qs[i - 1] and qs[i] >= qs[i + 1] and qs[i] > 1.0:
            kind = "qmax"
        if kind is not None:
            turns.append({"kind": kind, "step": rows[i]["step"], "t": rows[i]["t"],
                          "q": qs[i], "E_minus_E0": rows[i]["E_minus_E0"], "KE": rows[i]["KE"]})
    return turns


def crossing_counts(rows):
    q = [r["q"] for r in rows]
    down = 0
    up = 0
    first = None
    for i in range(1, len(rows)):
        if q[i - 1] >= 1.0 and q[i] < 1.0:
            down += 1
            if first is None:
                first = {"step_before": rows[i - 1]["step"], "step_after": rows[i]["step"],
                         "t_before": rows[i - 1]["t"], "t_after": rows[i]["t"],
                         "q_before": q[i - 1], "q_after": q[i]}
        if q[i - 1] < 1.0 and q[i] >= 1.0:
            up += 1
    return {"down": down, "up": up, "first_down": first}


def trend_sequence(vals):
    out = []
    for i in range(1, len(vals)):
        diff = vals[i] - vals[i - 1]
        if diff > DEAD:
            out.append("rising")
        elif diff < -DEAD:
            out.append("falling")
        else:
            out.append("flat")
    return out


def main():
    params = common.load_json(common.PARAMS)
    p, m, s = common.load_physics()
    st1 = params["stage1"]
    old_derived = common.load_json(os.path.join(common.T002, "data", "derived_checks.json"))
    old_metrics = {}
    with open(os.path.join(common.T002, "data", "release_metrics.csv"), newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["case"] == "A":
                old_metrics[r["dt_tag"]] = r
    out = {"task": "T003", "stage": "stage1_reproduction", "tolerance": TOL, "dead_zone": DEAD,
           "cases": {}, "all_pass": True, "first_mismatch": None, "worst_diff": None}
    field_rows = []
    k2_first7 = {}
    for tag, nsteps, dt in zip(st1["dt_tags"], st1["steps"], st1["dt"]):
        rows, anomaly, e0 = common.run_traj(dt, int(nsteps), p, m, s, q0=st1["q0"], b_list=st1["b"])
        if anomaly is not None:
            out["anomaly"] = {"tag": tag, "anomaly": anomaly}
            out["all_pass"] = False
            break
        common.write_rows(os.path.join(common.DATA, "repro_A_%s.csv" % tag), rows)
        old_rows = common.read_old_rows(os.path.join(common.T002, "data", "release_A_%s.csv" % tag))
        case = {"tag": tag, "nsteps": int(nsteps), "dt": dt, "rows_new": len(rows),
                "rows_old": len(old_rows), "row_count_equal": len(rows) == len(old_rows),
                "step_sequence_equal": [r["step"] for r in rows] == [r["step"] for r in old_rows],
                "E0_new": e0, "E0_old": old_rows[0]["PE"], "fields": {}}
        worst_abs = 0.0
        worst_detail = None
        first_bad = None
        if case["row_count_equal"]:
            for col in common.COLUMNS:
                if col == "step":
                    continue
                mx = 0.0
                mx_step = None
                for rn, ro in zip(rows, old_rows):
                    diff = abs(float(rn[col]) - float(ro[col]))
                    if diff > mx:
                        mx = diff
                        mx_step = rn["step"]
                    if diff > TOL and first_bad is None:
                        first_bad = {"tag": tag, "step": rn["step"], "column": col,
                                     "new": float(rn[col]), "old": float(ro[col]), "abs_diff": diff}
                case["fields"][col] = {"max_abs_diff": mx, "step": mx_step}
                field_rows.append({"tag": tag, "column": col, "max_abs_diff": repr(mx), "step": mx_step})
                if mx > worst_abs:
                    worst_abs = mx
                    worst_detail = {"tag": tag, "column": col, "step": mx_step, "abs_diff": mx}
        case["max_abs_diff_all_fields"] = worst_abs
        case["worst_field"] = worst_detail
        if first_bad is not None and out["first_mismatch"] is None:
            out["first_mismatch"] = first_bad
        if out["worst_diff"] is None or worst_abs > out["worst_diff"]["abs_diff"]:
            out["worst_diff"] = worst_detail
        case["crossings_new"] = crossing_counts(rows)
        case["crossings_old"] = crossing_counts(old_rows)
        om = old_metrics[tag]
        case["crossings_t002_metrics"] = {
            "down": int(om["downward_cross_count"]), "up": int(om["upward_cross_count"]),
            "first_t_before": float(om["first_cross_t_before"]),
            "first_t_after": float(om["first_cross_t_after"])}
        old_t = old_turns(old_rows)
        new_t = old_turns(rows)
        case["turns_old_count"] = len(old_t)
        case["turns_new_count"] = len(new_t)
        turn_ok = len(old_t) == len(new_t)
        turn_max = 0.0
        if turn_ok:
            for a, b in zip(old_t, new_t):
                if a["kind"] != b["kind"] or a["step"] != b["step"]:
                    turn_ok = False
                    break
                for key in ("t", "q", "E_minus_E0", "KE"):
                    turn_max = max(turn_max, abs(a[key] - b[key]))
        case["turn_lists_match"] = turn_ok
        case["turn_max_abs_diff"] = turn_max
        ref_t = [r for r in old_derived["stage2"]["turning_points"] if r["dt_tag"] == tag]
        case["t002_derived_turn_count"] = len(ref_t)
        ref_ok = len(ref_t) == len(new_t)
        ref_max = 0.0
        if ref_ok:
            for a, b in zip(ref_t, new_t):
                if a["kind"] != b["kind"]:
                    ref_ok = False
                    break
                for key in ("t", "q", "E_minus_E0", "KE"):
                    ref_max = max(ref_max, abs(a[key] - b[key]))
        case["turn_vs_t002_derived_match"] = ref_ok
        case["turn_vs_t002_derived_max_diff"] = ref_max
        if tag == "k2":
            for kind in ("qmin", "qmax"):
                vals = [r["E_minus_E0"] for r in new_t if r["kind"] == kind]
                old_vals = [r["E_minus_E0"] for r in old_t if r["kind"] == kind]
                first7 = vals[:7]
                old_first7 = old_vals[:7]
                trends = trend_sequence(first7)
                diffs = [first7[i] - first7[i - 1] for i in range(1, len(first7))]
                k2_first7[kind] = {
                    "values": first7, "old_values": old_first7, "diffs": diffs, "trends": trends,
                    "all_rising": len(first7) == 7 and all(t == "rising" for t in trends),
                    "max_abs_diff_old": max(abs(a - b) for a, b in zip(first7, old_first7))}
        cross_same = (case["crossings_new"]["down"] == case["crossings_old"]["down"]
                      and case["crossings_new"]["up"] == case["crossings_old"]["up"]
                      and case["crossings_old"]["down"] == case["crossings_t002_metrics"]["down"]
                      and case["crossings_old"]["up"] == case["crossings_t002_metrics"]["up"])
        case["crossings_same"] = cross_same
        case["turn_ok"] = (turn_ok and ref_ok and turn_max <= TOL and ref_max <= TOL)
        case["pass"] = bool(case["row_count_equal"] and case["step_sequence_equal"]
                            and worst_abs <= TOL and first_bad is None and cross_same and case["turn_ok"])
        out["cases"][tag] = case
        if not case["pass"]:
            out["all_pass"] = False
    out["k2_first7"] = k2_first7
    if k2_first7:
        out["k2_first7_all_rising"] = all(v["all_rising"] for v in k2_first7.values())
        if not out["k2_first7_all_rising"]:
            out["all_pass"] = False
    out["all_pass"] = bool(out["all_pass"] and "anomaly" not in out)
    with open(os.path.join(common.DATA, "stage1_reproduction.json"), "w", encoding="ascii", newline="\n") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
        fh.write("\n")
    with open(os.path.join(common.DATA, "stage1_reproduction_fields.csv"), "w", newline="", encoding="ascii") as fh:
        w = csv.DictWriter(fh, fieldnames=["tag", "column", "max_abs_diff", "step"])
        w.writeheader()
        w.writerows(field_rows)
    if k2_first7:
        with open(os.path.join(common.DATA, "stage1_k2_first7.csv"), "w", newline="", encoding="ascii") as fh:
            w = csv.writer(fh)
            w.writerow(["kind", "index", "E_minus_E0", "old_E_minus_E0", "diff_from_prev", "trend"])
            for kind in ("qmin", "qmax"):
                v = k2_first7[kind]
                for i in range(len(v["values"])):
                    w.writerow([kind, i + 1, repr(v["values"][i]), repr(v["old_values"][i]),
                                repr(v["diffs"][i - 1]) if i > 0 else "",
                                v["trends"][i - 1] if i > 0 else ""])
    print("stage1 all_pass", out["all_pass"], "worst", out["worst_diff"], "first_mismatch", out["first_mismatch"])
    for tag, c in out["cases"].items():
        print(tag, "rows", c["rows_new"], "maxdiff", c["max_abs_diff_all_fields"], "cross", c["crossings_new"]["down"],
              c["crossings_new"]["up"], "turn_diff", c["turn_max_abs_diff"], c["turn_vs_t002_derived_max_diff"],
              "pass", c["pass"])
    print("k2 first7", k2_first7)
    return 0 if out["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
