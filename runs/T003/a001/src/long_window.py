"""T003 Stage 2: T=2.0 fixed-step runs at five total step counts."""
import csv
import json
import math
import os
import sys

import numpy as np

import common
import turning


def dist3(x, y):
    return math.sqrt((x[0] - y[0]) ** 2 + (x[1] - y[1]) ** 2 + (x[2] - y[2]) ** 2)


def window_metrics(rows, N, dt, windows, E0, m):
    out = []
    com0 = (rows[0]["COM_x"], rows[0]["COM_y"], rows[0]["COM_z"])
    for W in windows:
        idx = int(round(N * W / 2.0))
        if abs(rows[idx]["t"] - W) > 1e-15:
            raise RuntimeError("window grid mismatch N=%d W=%g idx=%d t=%r" % (N, W, idx, rows[idx]["t"]))
        max_abs = -1.0
        max_abs_t = None
        max_pos = -1.0
        max_pos_t = None
        min_neg = 1.0
        min_neg_t = None
        max_p = 0.0
        max_com = 0.0
        qmin = rows[0]["q"]
        qmax = rows[0]["q"]
        for r in rows[:idx + 1]:
            de = r["E"] - E0
            ae = abs(de)
            if ae > max_abs:
                max_abs = ae
                max_abs_t = r["t"]
            if de > max_pos:
                max_pos = de
                max_pos_t = r["t"]
            if de < min_neg:
                min_neg = de
                min_neg_t = r["t"]
            pn = math.sqrt(r["P_x"] ** 2 + r["P_y"] ** 2 + r["P_z"] ** 2)
            if pn > max_p:
                max_p = pn
            cn = dist3((r["COM_x"], r["COM_y"], r["COM_z"]), com0)
            if cn > max_com:
                max_com = cn
            qmin = min(qmin, r["q"])
            qmax = max(qmax, r["q"])
        end = rows[idx]
        de_end = end["E"] - E0
        out.append({
            "N": int(N), "dt": dt, "window_T": W, "step_idx": idx, "t_actual": end["t"],
            "E0": E0, "E_end": end["E"], "dE_end": de_end, "rel_dE_end": de_end / abs(E0),
            "max_abs_dE": max_abs, "t_at_max_abs": max_abs_t,
            "max_pos_dE": max_pos, "t_at_max_pos": max_pos_t,
            "min_neg_dE": min_neg, "t_at_min_neg": min_neg_t,
            "max_abs_P": max_p, "max_abs_COM": max_com,
            "q_min_window": qmin, "q_max_window": qmax, "q_end": end["q"]})
    return out


def build_turns(N, dt, rows, p, s, E0, b_list):
    out_rows = []
    seq_summary = []
    defs = {"old_grid": turning.old_grid_turns(rows),
            "hermite": turning.hermite_turns(rows, p, s, E0, b_list)}
    for dname in ("old_grid", "hermite"):
        pts = defs[dname]
        for kind in ("inner", "outer", "boundary"):
            sub = [x for x in pts if x["kind"] == kind]
            if not sub:
                continue
            ana = turning.analyze_sequence(sub)
            seq_summary.append(dict(N=int(N), dt=dt, definition=dname, kind=kind, **ana))
            prev = None
            for idx, pt in enumerate(sub, 1):
                if prev is None:
                    diff = None
                    trend = ""
                else:
                    diff = pt["E_minus_E0"] - prev["E_minus_E0"]
                    trend = "rising" if diff > turning.DEAD else ("falling" if diff < -turning.DEAD else "flat")
                row = dict(N=int(N), dt=dt, definition=dname, kind=kind, index=idx,
                           source=pt["source"], step_before=pt["step_before"], step_after=pt["step_after"],
                           t=pt["t"], q=pt["q"], d=pt["d"], E_turn=pt["E_turn"], KE=pt["KE"],
                           E_minus_E0=pt["E_minus_E0"], sfrac=pt["sfrac"])
                row["adjacent_diff"] = "" if diff is None else repr(float(diff))
                row["trend"] = trend
                for k, v in list(row.items()):
                    if k in ("definition", "kind", "source", "trend", "adjacent_diff", "N", "step_before", "step_after", "index"):
                        continue
                    row[k] = float(v)
                out_rows.append(row)
                prev = pt
    return out_rows, seq_summary


def main():
    params = common.load_json(common.PARAMS)
    p, m, s = common.load_physics()
    st2 = params["stage2"]
    windows = st2["window_times"]
    b_list = st2["b"]
    all_metrics = []
    all_turns = []
    all_seq = []
    run_info = []
    summary = {"task": "T003", "stage": "stage2_long_window", "physics": p, "mass": m, "s": s,
               "steps": st2["steps"], "final_time": st2["final_time"], "metrics": [], "runs": []}
    for N in st2["steps"]:
        dt = st2["final_time"] / float(N)
        rows, anomaly, E0 = common.run_traj(dt, int(N), p, m, s, q0=st2["q0"], b_list=b_list)
        info = {"N": int(N), "dt": dt, "rows": len(rows), "E0": E0, "anomaly": anomaly}
        if anomaly is not None:
            info["stop"] = True
            summary["runs"].append(info)
            with open(os.path.join(common.DATA, "long_window_summary.json"), "w", encoding="ascii", newline="\n") as fh:
                json.dump(summary, fh, indent=2, sort_keys=True)
                fh.write("\n")
            print("ANOMALY", info)
            return 3
        common.write_rows(os.path.join(common.DATA, "long_A_N%d.csv" % N), rows)
        wm = window_metrics(rows, N, dt, windows, E0, m)
        all_metrics.extend(wm)
        trows, tseq = build_turns(N, dt, rows, p, s, E0, b_list)
        all_turns.extend(trows)
        all_seq.extend(tseq)
        info["q_min"] = min(r["q"] for r in rows)
        info["q_max"] = max(r["q"] for r in rows)
        info["final_E_minus_E0"] = rows[-1]["E"] - E0
        run_info.append(info)
        summary["runs"].append(info)
        summary["metrics"].extend(wm)
        print("done N", N, "dt", dt, "rows", len(rows), "E0", E0, "final_dE", rows[-1]["E"] - E0,
              "turns", len(trows))
    summary["turn_sequences"] = all_seq
    summary["all_anomaly_none"] = True
    turn_fields = ["N", "dt", "definition", "kind", "index", "source", "step_before", "step_after",
                   "t", "q", "d", "E_turn", "KE", "E_minus_E0", "sfrac", "adjacent_diff", "trend"]
    with open(os.path.join(common.DATA, "turning_all.csv"), "w", newline="", encoding="ascii") as fh:
        w = csv.DictWriter(fh, fieldnames=turn_fields)
        w.writeheader()
        for r in all_turns:
            out = {}
            for k in turn_fields:
                v = r[k]
                out[k] = repr(float(v)) if isinstance(v, float) else v
            w.writerow(out)
    metric_fields = ["N", "dt", "window_T", "step_idx", "t_actual", "E0", "E_end", "dE_end", "rel_dE_end",
                     "max_abs_dE", "t_at_max_abs", "max_pos_dE", "t_at_max_pos", "min_neg_dE", "t_at_min_neg",
                     "max_abs_P", "max_abs_COM", "q_min_window", "q_max_window", "q_end"]
    with open(os.path.join(common.DATA, "long_window_metrics.csv"), "w", newline="", encoding="ascii") as fh:
        w = csv.DictWriter(fh, fieldnames=metric_fields)
        w.writeheader()
        for r in all_metrics:
            out = {}
            for k in metric_fields:
                v = r[k]
                out[k] = repr(float(v)) if isinstance(v, float) else v
            w.writerow(out)
    with open(os.path.join(common.DATA, "long_window_summary.json"), "w", encoding="ascii", newline="\n") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True)
        fh.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
