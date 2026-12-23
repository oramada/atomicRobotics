"""T003 summarize raw results into derived tables and derived_summary.json."""
import csv
import json
import math
import os
import sys

import common

N_LIST = [6400, 12640, 12800, 12960, 25600]


def read_csv(name):
    with open(os.path.join(common.DATA, name), newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def load(name):
    return common.load_json(os.path.join(common.DATA, name))


def build_stage1():
    s = load("stage1_reproduction.json")
    cases = []
    overall_max = 0.0
    for tag in ["k", "k2", "k4"]:
        c = s["cases"][tag]
        overall_max = max(overall_max, c["max_abs_diff_all_fields"])
        cases.append({
            "tag": tag, "rows_new": c["rows_new"], "rows_old": c["rows_old"],
            "row_count_equal": c["row_count_equal"], "step_sequence_equal": c["step_sequence_equal"],
            "max_abs_diff_all_fields": c["max_abs_diff_all_fields"],
            "worst_field": c["worst_field"], "crossings_new": c["crossings_new"],
            "crossings_t002_metrics": c["crossings_t002_metrics"],
            "turns_new_count": c["turns_new_count"], "turn_max_abs_diff": c["turn_max_abs_diff"],
            "turn_vs_t002_derived_max_diff": c["turn_vs_t002_derived_max_diff"],
            "pass": c["pass"]})
    return {"all_pass": s["all_pass"], "overall_max_abs_diff": overall_max,
            "first_mismatch": s["first_mismatch"], "worst_diff": s["worst_diff"],
            "cases": cases, "k2_first7": s["k2_first7"],
            "k2_first7_all_rising": s.get("k2_first7_all_rising")}


def build_stage2():
    lw = load("long_window_summary.json")
    trows = read_csv("turning_all.csv")
    keyed = {}
    for r in trows:
        key = (r["definition"], r["kind"], int(r["index"]))
        keyed.setdefault(key, {})[int(r["N"])] = r
    fields = ["definition", "kind", "index"]
    for N in N_LIST:
        fields += ["dE_%d" % N, "t_%d" % N, "q_%d" % N]
    fields += ["dE_min", "dE_max", "dE_range", "n_present"]
    pivot_rows = []
    for key in sorted(keyed.keys(), key=lambda k: (k[0], k[1], k[2])):
        d = keyed[key]
        out = {"definition": key[0], "kind": key[1], "index": key[2]}
        vals = []
        for N in N_LIST:
            if N in d:
                de = float(d[N]["E_minus_E0"])
                vals.append(de)
                out["dE_%d" % N] = repr(de)
                out["t_%d" % N] = d[N]["t"]
                out["q_%d" % N] = d[N]["q"]
            else:
                out["dE_%d" % N] = ""
                out["t_%d" % N] = ""
                out["q_%d" % N] = ""
        out["dE_min"] = repr(min(vals)) if vals else ""
        out["dE_max"] = repr(max(vals)) if vals else ""
        out["dE_range"] = repr(max(vals) - min(vals)) if vals else ""
        out["n_present"] = len(vals)
        pivot_rows.append(out)
    with open(os.path.join(common.DATA, "turning_pivot.csv"), "w", newline="", encoding="ascii") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(pivot_rows)
    seqs = {}
    for s in lw["turn_sequences"]:
        key = (int(s["N"]), s["definition"], s["kind"])
        seqs[key] = s
    seq_rows = []
    seq_slim = []
    for key in sorted(seqs.keys()):
        s = seqs[key]
        N = key[0]
        post = [r for r in trows if int(r["N"]) == N and r["definition"] == key[1]
                and r["kind"] == key[2] and int(r["index"]) > 7]
        pvals = [float(r["E_minus_E0"]) for r in post]
        if pvals:
            imin = pvals.index(min(pvals)) + 8
            imax = pvals.index(max(pvals)) + 8
            post_min = min(pvals)
            post_max = max(pvals)
            post_min_idx = imin
            post_max_idx = imax
        else:
            post_min = post_max = None
            post_min_idx = post_max_idx = None
        slim = {"N": N, "dt": s["dt"], "definition": key[1], "kind": key[2],
                "n_points": s["n_points"], "first_seven": s["first_seven"],
                "first_seven_diffs": s["first_seven_diffs"],
                "first_seven_trends": s["first_seven_trends"],
                "first_seven_all_rising": s["first_seven_all_rising"],
                "first_clear_fall_after_7": s["first_clear_fall_after_7"],
                "longest_rising_run": s["longest_rising_run"], "last": s["last"],
                "fell_below_seventh": s["fell_below_seventh"],
                "first_below_seventh": s["first_below_seventh"],
                "has_clear_fall_in_window": s["has_clear_fall_in_window"],
                "post7_min": post_min, "post7_min_index": post_min_idx,
                "post7_max": post_max, "post7_max_index": post_max_idx}
        seq_slim.append(slim)
        ff = s["first_clear_fall_after_7"]
        bl = s["first_below_seventh"]
        lr = s["longest_rising_run"]
        seq_rows.append({
            "N": N, "dt": repr(s["dt"]), "definition": key[1], "kind": key[2],
            "n_points": s["n_points"],
            "first_seven_all_rising": s["first_seven_all_rising"],
            "first_fall_index": "" if ff is None else ff["index"],
            "first_fall_value": "" if ff is None else repr(ff["value"]),
            "first_fall_diff": "" if ff is None else repr(ff["diff"]),
            "longest_rising_len": lr["len"], "longest_rising_start": lr["start_index"],
            "longest_rising_end": lr["end_index"],
            "last_index": s["last"]["index"], "last_t": repr(s["last"]["t"]),
            "last_value": repr(s["last"]["value"]),
            "fell_below_seventh": s["fell_below_seventh"],
            "first_below_index": "" if bl is None else bl["index"],
            "has_clear_fall": s["has_clear_fall_in_window"],
            "post7_min": "" if post_min is None else repr(post_min),
            "post7_min_index": "" if post_min_idx is None else post_min_idx,
            "post7_max": "" if post_max is None else repr(post_max),
            "post7_max_index": "" if post_max_idx is None else post_max_idx})
    with open(os.path.join(common.DATA, "turning_sequence_summary.csv"), "w", newline="", encoding="ascii") as fh:
        w = csv.DictWriter(fh, fieldnames=list(seq_rows[0].keys()))
        w.writeheader()
        w.writerows(seq_rows)
    mismatches = []
    max_val_diff = 0.0
    for N in N_LIST:
        for kind in ("inner", "outer"):
            a = seqs.get((N, "old_grid", kind))
            b = seqs.get((N, "hermite", kind))
            if a is None or b is None:
                continue
            fa = a["first_clear_fall_after_7"]
            fb = b["first_clear_fall_after_7"]
            if (a["n_points"] != b["n_points"] or a["first_seven_all_rising"] != b["first_seven_all_rising"]
                    or (None if fa is None else fa["index"]) != (None if fb is None else fb["index"])
                    or a["longest_rising_run"] != b["longest_rising_run"]
                    or a["last"]["index"] != b["last"]["index"]
                    or a["fell_below_seventh"] != b["fell_below_seventh"]
                    or (None if a["first_below_seventh"] is None else a["first_below_seventh"]["index"])
                    != (None if b["first_below_seventh"] is None else b["first_below_seventh"]["index"])):
                mismatches.append({"N": N, "kind": kind})
    for pair_key in sorted(set((k[1], k[2]) for k in keyed)):
        kind, idx = pair_key
        a = keyed.get(("old_grid", kind, idx), {})
        b = keyed.get(("hermite", kind, idx), {})
        for N in N_LIST:
            if N in a and N in b:
                diff = abs(float(a[N]["E_minus_E0"]) - float(b[N]["E_minus_E0"]))
                max_val_diff = max(max_val_diff, diff)
    metrics_out = []
    for m in lw["metrics"]:
        metrics_out.append({k: m[k] for k in m})
    stage2 = {"runs": lw["runs"], "metrics": metrics_out, "sequences": seq_slim,
              "definition_semantic_mismatches": mismatches,
              "definitions_same_classification": len(mismatches) == 0,
              "max_abs_turn_value_diff_old_vs_hermite": max_val_diff,
              "pivot_rows": len(pivot_rows)}
    return stage2


def build_stage3():
    acc = load("energy_accounting_summary.json")
    groups_raw = read_csv("energy_accounting_groups.csv")
    groups = []
    for r in groups_raw:
        g = {}
        for k, v in r.items():
            if k in ("split", "class"):
                g[k] = v
            elif k in ("N", "n_steps", "n_pos_dE", "n_neg_dE"):
                g[k] = int(v)
            else:
                g[k] = float(v)
        groups.append(g)
    split_rows = []
    for N in N_LIST:
        for split in ("all", "first_seven", "later"):
            sel = [g for g in groups if g["N"] == N and g["split"] == split]
            if not sel:
                continue
            sdE = math.fsum(g["sum_dE"] for g in sel)
            sabs = math.fsum(g["sum_abs_dE"] for g in sel)
            sdU = math.fsum(g["sum_dU"] for g in sel)
            sw = math.fsum(g["sum_work"] for g in sel)
            sf = math.fsum(g["sum_first_two"] for g in sel)
            sl = math.fsum(g["sum_last"] for g in sel)
            sr = math.fsum(g["sum_right"] for g in sel)
            split_rows.append({
                "N": N, "dt": 2.0 / N, "split": split,
                "n_steps": sum(g["n_steps"] for g in sel),
                "sum_dE": sdE, "sum_abs_dE": sabs, "sum_dU": sdU, "sum_work": sw,
                "sum_first_two": sf, "sum_last": sl, "sum_right": sr, "closure": sdE - sr,
                "n_pos_dE": sum(g["n_pos_dE"] for g in sel),
                "n_neg_dE": sum(g["n_neg_dE"] for g in sel),
                "net_over_abs": sdE / sabs if sabs > 0.0 else 0.0})
    with open(os.path.join(common.DATA, "derived_accounting_splits.csv"), "w", newline="", encoding="ascii") as fh:
        fields = ["N", "dt", "split", "n_steps", "sum_dE", "sum_abs_dE", "sum_dU", "sum_work",
                  "sum_first_two", "sum_last", "sum_right", "closure", "n_pos_dE", "n_neg_dE",
                  "net_over_abs"]
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in split_rows:
            w.writerow({k: (repr(r[k]) if isinstance(r[k], float) else r[k]) for k in fields})
    runs = []
    for run in acc["runs"]:
        runs.append({k: run[k] for k in ("N", "dt", "n_steps", "E0", "split_step", "split_t",
                                         "max_abs_residual", "sum_residual", "sum_abs_residual",
                                         "sum_left", "sum_right", "closure_full", "sum_last_term",
                                         "telescope_endpoint", "telescope_diff")})
    return {"gates": acc["gates"], "runs": runs, "split_totals": split_rows, "class_groups": groups}


def main():
    out = {"task": "T003", "attempt": "a001",
           "stage1": build_stage1(), "stage2": build_stage2(), "stage3": build_stage3(),
           "input_verification": load("input_verification.json")}
    with open(os.path.join(common.DATA, "derived_summary.json"), "w", encoding="ascii", newline="\n") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print("stage1 pass", out["stage1"]["all_pass"], "maxdiff", out["stage1"]["overall_max_abs_diff"])
    print("stage2 runs", [(r["N"], r["rows"], r["q_min"], r["q_max"]) for r in out["stage2"]["runs"]])
    print("stage2 def mismatches", out["stage2"]["definition_semantic_mismatches"],
          "max val diff", out["stage2"]["max_abs_turn_value_diff_old_vs_hermite"])
    print("stage3 gates", out["stage3"]["gates"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
