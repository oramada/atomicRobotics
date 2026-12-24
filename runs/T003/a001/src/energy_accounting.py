"""T003 Stage 3: offline step-wise energy accounting on the five T=2.0 trajectories."""
import csv
import json
import math
import os
import sys

import common
import turning

CLASSES = ["inward_cross", "outward_cross", "pure_low", "pure_high", "exact_hit"]
SPLITS = ["all", "first_seven", "later"]
STEP_FIELDS = ["N", "dt", "step", "t_n", "q_n", "q_next", "class", "subtype", "frac", "t_cross",
               "xi_x_cross", "xj_x_cross", "dU", "work", "last_term", "first_two", "right", "left",
               "residual", "split"]
GROUP_FIELDS = ["N", "dt", "split", "class", "n_steps", "sum_dE", "sum_abs_dE", "sum_dU",
                "sum_work", "sum_first_two", "sum_last", "sum_right", "closure", "n_pos_dE",
                "n_neg_dE", "net_over_abs"]


def dot3(ax, ay, az, bx, by, bz):
    return ax * bx + ay * by + az * bz


def n2(x, y, z):
    return x * x + y * y + z * z


def classify(q0, q1):
    if q0 == 1.0 or q1 == 1.0:
        if q0 == 1.0 and q1 == 1.0:
            sub = "both_equal_1"
        elif q0 == 1.0:
            sub = "start_eq_1_next_low" if q1 < 1.0 else "start_eq_1_next_high"
        else:
            sub = "end_eq_1_from_low" if q0 < 1.0 else "end_eq_1_from_high"
        return "exact_hit", sub
    if q0 >= 1.0 and q1 < 1.0:
        return "inward_cross", ""
    if q0 < 1.0 and q1 >= 1.0:
        return "outward_cross", ""
    if q0 < 1.0 and q1 < 1.0:
        return "pure_low", ""
    return "pure_high", ""


def process_N(N, params, p, m):
    rows = common.read_new_rows(os.path.join(common.DATA, "long_A_N%d.csv" % int(N)))
    E0 = rows[0]["E"]
    turns = turning.old_grid_turns(rows)
    inner = [x for x in turns if x["kind"] == "inner"]
    if len(inner) < 7:
        raise RuntimeError("fewer than 7 inner turns for N=%d" % N)
    split_step = int(inner[6]["step_before"])
    split_t = float(inner[6]["t"])
    dt = 2.0 / float(N)
    steps = []
    for n in range(len(rows) - 1):
        r0 = rows[n]
        r1 = rows[n + 1]
        q_n = r0["q"]
        q_n1 = r1["q"]
        cls, sub = classify(q_n, q_n1)
        dU = r1["PE"] - r0["PE"]
        w_i = dot3(r1["xi_x"] - r0["xi_x"], r1["xi_y"] - r0["xi_y"], r1["xi_z"] - r0["xi_z"],
                   0.5 * (r0["Fi_x"] + r1["Fi_x"]), 0.5 * (r0["Fi_y"] + r1["Fi_y"]),
                   0.5 * (r0["Fi_z"] + r1["Fi_z"]))
        w_j = dot3(r1["xj_x"] - r0["xj_x"], r1["xj_y"] - r0["xj_y"], r1["xj_z"] - r0["xj_z"],
                   0.5 * (r0["Fj_x"] + r1["Fj_x"]), 0.5 * (r0["Fj_y"] + r1["Fj_y"]),
                   0.5 * (r0["Fj_z"] + r1["Fj_z"]))
        work = w_i + w_j
        f2_i0 = n2(r0["Fi_x"], r0["Fi_y"], r0["Fi_z"])
        f2_i1 = n2(r1["Fi_x"], r1["Fi_y"], r1["Fi_z"])
        f2_j0 = n2(r0["Fj_x"], r0["Fj_y"], r0["Fj_z"])
        f2_j1 = n2(r1["Fj_x"], r1["Fj_y"], r1["Fj_z"])
        last_term = dt * dt * ((f2_i1 - f2_i0) + (f2_j1 - f2_j0)) / (8.0 * m)
        first_two = dU + work
        right = first_two + last_term
        left = r1["E"] - r0["E"]
        residual = left - right
        frac = None
        t_cross = None
        xi_cross = None
        xj_cross = None
        if (cls in ("inward_cross", "outward_cross", "exact_hit")) and q_n != q_n1:
            frac = (q_n - 1.0) / (q_n - q_n1)
            t_cross = r0["t"] + frac * dt
            xi_cross = r0["xi_x"] + frac * (r1["xi_x"] - r0["xi_x"])
            xj_cross = r0["xj_x"] + frac * (r1["xj_x"] - r0["xj_x"])
        split = "first_seven" if n < split_step else "later"
        steps.append({
            "N": int(N), "dt": dt, "step": n, "t_n": r0["t"], "q_n": q_n, "q_next": q_n1,
            "class": cls, "subtype": sub, "frac": "" if frac is None else frac,
            "t_cross": "" if t_cross is None else t_cross,
            "xi_x_cross": "" if xi_cross is None else xi_cross,
            "xj_x_cross": "" if xj_cross is None else xj_cross,
            "dU": dU, "work": work, "last_term": last_term, "first_two": first_two,
            "right": right, "left": left, "residual": residual, "split": split})
    resids = [s["residual"] for s in steps]
    lefts = [s["left"] for s in steps]
    rights = [s["right"] for s in steps]
    max_abs_resid = max(abs(x) for x in resids)
    sum_resid = math.fsum(resids)
    sum_abs_resid = math.fsum(abs(x) for x in resids)
    sum_left = math.fsum(lefts)
    sum_right = math.fsum(rights)
    closure = sum_left - sum_right
    sum_last = math.fsum(s["last_term"] for s in steps)
    r_last = rows[-1]
    r_first = rows[0]
    endpoint = (n2(r_last["Fi_x"], r_last["Fi_y"], r_last["Fi_z"])
                + n2(r_last["Fj_x"], r_last["Fj_y"], r_last["Fj_z"])
                - n2(r_first["Fi_x"], r_first["Fi_y"], r_first["Fi_z"])
                - n2(r_first["Fj_x"], r_first["Fj_y"], r_first["Fj_z"]))
    telescope = dt * dt * endpoint / (8.0 * m)
    telescope_diff = sum_last - telescope
    groups = []
    for split in SPLITS:
        sel_split = steps if split == "all" else [s for s in steps if s["split"] == split]
        for cls in CLASSES:
            sel = [s for s in sel_split if s["class"] == cls]
            n = len(sel)
            if n == 0:
                groups.append({"N": int(N), "dt": dt, "split": split, "class": cls, "n_steps": 0,
                               "sum_dE": 0.0, "sum_abs_dE": 0.0, "sum_dU": 0.0, "sum_work": 0.0,
                               "sum_first_two": 0.0, "sum_last": 0.0, "sum_right": 0.0, "closure": 0.0,
                               "n_pos_dE": 0, "n_neg_dE": 0, "net_over_abs": 0.0})
                continue
            sdE = math.fsum(s["left"] for s in sel)
            sabs = math.fsum(abs(s["left"]) for s in sel)
            sdU = math.fsum(s["dU"] for s in sel)
            swork = math.fsum(s["work"] for s in sel)
            sfirst = math.fsum(s["first_two"] for s in sel)
            slast = math.fsum(s["last_term"] for s in sel)
            sright = math.fsum(s["right"] for s in sel)
            groups.append({"N": int(N), "dt": dt, "split": split, "class": cls, "n_steps": n,
                           "sum_dE": sdE, "sum_abs_dE": sabs, "sum_dU": sdU, "sum_work": swork,
                           "sum_first_two": sfirst, "sum_last": slast, "sum_right": sright,
                           "closure": sdE - sright,
                           "n_pos_dE": sum(1 for s in sel if s["left"] > 0.0),
                           "n_neg_dE": sum(1 for s in sel if s["left"] < 0.0),
                           "net_over_abs": (sdE / sabs) if sabs > 0.0 else 0.0})
    summary = {"N": int(N), "dt": dt, "n_steps": len(steps), "E0": E0,
               "split_step": split_step, "split_t": split_t,
               "max_abs_residual": max_abs_resid, "sum_residual": sum_resid,
               "sum_abs_residual": sum_abs_resid, "sum_left": sum_left, "sum_right": sum_right,
               "closure_full": closure, "sum_last_term": sum_last, "telescope_endpoint": telescope,
               "telescope_diff": telescope_diff, "groups": groups}
    return steps, groups, summary


def fmt_cell(v):
    if isinstance(v, str):
        return v
    if isinstance(v, int):
        return v
    return repr(float(v))


def main():
    params = common.load_json(common.PARAMS)
    p, m, s = common.load_physics()
    st2 = params["stage2"]
    st3 = params["stage3"]
    all_groups = []
    summaries = []
    for N in st2["steps"]:
        steps, groups, summary = process_N(N, params, p, m)
        with open(os.path.join(common.DATA, "accounting_N%d.csv" % int(N)), "w", newline="", encoding="ascii") as fh:
            w = csv.DictWriter(fh, fieldnames=STEP_FIELDS)
            w.writeheader()
            for r in steps:
                w.writerow({k: fmt_cell(r[k]) for k in STEP_FIELDS})
        all_groups.extend(groups)
        summaries.append(summary)
        print("N", N, "steps", len(steps), "max_abs_resid", summary["max_abs_residual"],
              "sum_resid", summary["sum_residual"], "sum_abs_resid", summary["sum_abs_residual"],
              "telescope_diff", summary["telescope_diff"], "closure", summary["closure_full"])
    with open(os.path.join(common.DATA, "energy_accounting_groups.csv"), "w", newline="", encoding="ascii") as fh:
        w = csv.DictWriter(fh, fieldnames=GROUP_FIELDS)
        w.writeheader()
        for r in all_groups:
            w.writerow({k: fmt_cell(r[k]) for k in GROUP_FIELDS})
    out = {"task": "T003", "stage": "stage3_accounting", "runs": summaries,
           "gates": {"per_step_max_abs_residual_le_1e-12": all(x["max_abs_residual"] <= 1e-12 for x in summaries),
                     "sum_residual_abs_le_1e-10": all(abs(x["sum_residual"]) <= 1e-10 for x in summaries),
                     "sum_abs_residual_le_1e-10": all(x["sum_abs_residual"] <= 1e-10 for x in summaries),
                     "telescope_diff_abs_le_1e-10": all(abs(x["telescope_diff"]) <= 1e-10 for x in summaries),
                     "closure_full_abs_le_1e-10": all(abs(x["closure_full"]) <= 1e-10 for x in summaries)}}
    with open(os.path.join(common.DATA, "energy_accounting_summary.json"), "w", encoding="ascii", newline="\n") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print("gates", out["gates"])
    return 0 if all(out["gates"].values()) else 1


if __name__ == "__main__":
    sys.exit(main())
