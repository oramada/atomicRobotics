"""T009 a011 Part 5/9 analysis: accuracy and cost of strategies A, B, C vs g7.

Reads only frozen a002 (T009-A g3-g7 and g7 reference), a010 (T009-B combined
and T009-C runs), and the copied params. Writes under data/.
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
A002 = REPO / "runs" / "T009" / "a002"
A010 = REPO / "runs" / "T009" / "a010"
sys.path.insert(0, str(ROOT / "src"))
from common_t008 import write_csv_x, write_json_x  # noqa: E402
import svgplot  # noqa: E402

FIELDS = ("x", "v", "w", "z")
PAIR_IDS = ("01", "02", "12")
TOL = dict(x=1e-5, v=1e-3, w=1e-2, z=1e-5)
FLOOR = dict(x=1e-13, v=1e-12, w=1e-10, z=1e-12)
T_END = 0.005
T_EARLY = 0.0003125
HIST_T = np.linspace(0.0, 0.005, 17)


def read_csv(path):
    with open(path, "r", encoding="ascii", newline="") as fh:
        return list(csv.DictReader(fh))


def load_nominal(path):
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
    ia = []
    ib = []
    tb = B["t"]
    for i, tt in enumerate(A["t"]):
        j = int(np.searchsorted(tb, tt))
        cands = []
        for jj in (j - 1, j):
            if 0 <= jj < len(tb):
                cands.append((abs(tb[jj] - tt), jj))
        if not cands:
            continue
        err, jj = min(cands)
        if err <= tol:
            ia.append(i)
            ib.append(jj)
    return np.array(ia, dtype=int), np.array(ib, dtype=int)


def interp_exact_sq(t, s, lo, hi):
    total = 0.0
    for k in range(len(t) - 1):
        ta, tb = t[k], t[k + 1]
        a = max(ta, lo)
        b = min(tb, hi)
        if b <= a:
            continue
        dt = tb - ta
        s0, s1 = s[k], s[k + 1]
        fa = s0 + (s1 - s0) * (a - ta) / dt
        fb = s0 + (s1 - s0) * (b - ta) / dt
        total += (b - a) * (fa * fa + fa * fb + fb * fb) / 3.0
    return float(total)


def diff_metrics(A, B, ia, ib, f, tlim=None):
    t = A["t"][ia]
    if tlim is not None:
        keep = t <= tlim
        ia = ia[keep]
        ib = ib[keep]
        t = t[keep]
    nt = len(t)
    if nt == 0:
        return dict(n_times=0, rms=0.0, rms_tw=0.0, max_abs=0.0, max_abs_t=0.0)
    D = A[f][ia] - B[f][ib]
    comp = D.reshape(nt, -1)
    spatial = np.mean(comp * comp, axis=1)
    absd = np.abs(comp)
    rms = float(np.sqrt(np.mean(comp * comp)))
    dur = float(t[-1] - t[0]) if nt >= 2 else 0.0
    if nt >= 2 and dur > 0:
        integ = interp_exact_sq(t, spatial, t[0], t[-1])
        rms_tw = float(math.sqrt(max(0.0, integ / dur)))
    else:
        rms_tw = rms
    max_abs = float(np.max(absd))
    ti, pi = np.unravel_index(int(np.argmax(absd)), absd.shape)
    return dict(n_times=int(nt), rms=rms, rms_tw=rms_tw, max_abs=max_abs,
                max_abs_t=float(t[ti]))


def metrics_modes(A, B, f):
    ia, ib = align(A, B)
    dense = diff_metrics(A, B, ia, ib, f)
    early = diff_metrics(A, B, ia, ib, f, T_EARLY)
    # historical 17 points restricted to common times
    ih = []
    for tt in HIST_T:
        k = int(np.argmin(np.abs(A["t"] - tt)))
        if abs(A["t"][k] - tt) <= 1e-11:
            ih.append(k)
    ih = np.array(ih, dtype=int)
    tb = B["t"]
    good_i, good_j = [], []
    for k in ih:
        tt = A["t"][k]
        j = int(np.argmin(np.abs(tb - tt)))
        if abs(tb[j] - tt) <= 1e-11:
            good_i.append(k)
            good_j.append(j)
    hist = diff_metrics(A, B, np.array(good_i, dtype=int), np.array(good_j, dtype=int), f)
    return dict(dense=dense, early=early, hist=hist)


def spatial_series(A, B, f, tlim):
    ia, ib = align(A, B)
    t = A["t"][ia]
    keep = t <= tlim
    ia, ib, t = ia[keep], ib[keep], t[keep]
    D = A[f][ia] - B[f][ib]
    s = np.sqrt(np.mean(D.reshape(len(t), -1) ** 2, axis=1))
    return t.tolist(), s.tolist()


def main():
    p5 = json.loads((ROOT / "params" / "part5_params.json").read_text(encoding="ascii"))
    idx = {}
    for r in read_csv(A010 / "data" / "part5_run_index.csv"):
        idx[r["run_id"]] = r

    ref = load_nominal(A002 / "data" / "runs" / "p1_exp5_g7_nominal_states.csv")
    runs = []
    for g in (3, 4, 5, 6, 7):
        rid = "p1_exp5_g%d" % g
        sm = json.loads((A002 / "data" / "runs" / (rid + "_summary_core.json")).read_text(encoding="ascii"))
        runs.append(dict(strategy="T009-A", run_id=rid, grid=g, role="uniform_refinement",
                         series=load_nominal(A002 / "data" / "runs" / (rid + "_nominal_states.csv")),
                         summary=sm))
    for base in (3, 4):
        rid = "b_g%d_combined" % base
        s1 = json.loads((A010 / "data" / "runs" / "b_win_g7_summary_core.json").read_text(encoding="ascii"))
        s2 = json.loads((A010 / "data" / "runs" / ("b_g%d_rest_summary_core.json" % base)).read_text(encoding="ascii"))
        summary = dict(combined=True, seg1=s1, seg2=s2,
                       status=idx[rid]["status"],
                       n_substeps=int(idx[rid]["n_substeps"]),
                       n_splits=int(idx[rid]["n_splits"]),
                       wall_time_s=float(idx[rid]["wall_time_s"]),
                       process_time_s=float(idx[rid]["process_time_s"]))
        runs.append(dict(strategy="T009-B", run_id=rid, grid=base, role="combined_diagnostic",
                         series=load_nominal(A010 / "data" / "runs" / (rid + "_nominal_states.csv")),
                         summary=summary))
    for base in (3, 4):
        rid = "c_g%d" % base
        sm = json.loads((A010 / "data" / "runs" / (rid + "_summary_core.json")).read_text(encoding="ascii"))
        runs.append(dict(strategy="T009-C", run_id=rid, grid=base, role="adaptive",
                         series=load_nominal(A010 / "data" / "runs" / (rid + "_nominal_states.csv")),
                         summary=sm))
    by_id = {r["run_id"]: r for r in runs}

    # ---------------- accuracy vs reference ----------------
    long_rows = []
    acc = {}
    for r in runs:
        for f in FIELDS:
            m = metrics_modes(r["series"], ref, f)
            acc[(r["run_id"], f)] = m
            for mode in ("dense", "early", "hist"):
                mm = m[mode]
                long_rows.append(dict(strategy=r["strategy"], run_id=r["run_id"],
                                      comparison="vs_ref_g7", grid_pair=str(r["grid"]),
                                      field=f, mode=mode, n_times=mm["n_times"],
                                      rms=mm["rms"], rms_tw=mm["rms_tw"],
                                      max_abs=mm["max_abs"], max_abs_t=mm["max_abs_t"],
                                      tol=TOL[f], within_tol=bool(mm["rms"] <= TOL[f])))

    # adjacent self-convergence
    adj_specs = [("T009-A", "p1_exp5_g3", "p1_exp5_g4", "34"),
                 ("T009-A", "p1_exp5_g4", "p1_exp5_g5", "45"),
                 ("T009-A", "p1_exp5_g5", "p1_exp5_g6", "56"),
                 ("T009-A", "p1_exp5_g6", "p1_exp5_g7", "67"),
                 ("T009-B", "b_g3_combined", "b_g4_combined", "34"),
                 ("T009-C", "c_g3", "c_g4", "34")]
    adj = {}
    for strat, rida, ridb, tag in adj_specs:
        A = by_id[rida]["series"]
        B = by_id[ridb]["series"]
        for f in FIELDS:
            m = metrics_modes(A, B, f)
            adj[(strat, tag, f)] = m
            for mode in ("dense", "early", "hist"):
                mm = m[mode]
                long_rows.append(dict(strategy=strat, run_id=rida + "_vs_" + ridb,
                                      comparison="adjacent", grid_pair=tag,
                                      field=f, mode=mode, n_times=mm["n_times"],
                                      rms=mm["rms"], rms_tw=mm["rms_tw"],
                                      max_abs=mm["max_abs"], max_abs_t=mm["max_abs_t"],
                                      tol=TOL[f], within_tol=bool(mm["rms"] <= TOL[f])))
    write_csv_x("data/p5_accuracy_long.csv", list(long_rows[0].keys()), long_rows)

    # ---------------- accuracy summary ----------------
    sum_rows = []
    acc_summary = {}
    for r in runs:
        row = dict(strategy=r["strategy"], run_id=r["run_id"], grid=r["grid"], role=r["role"])
        for f in FIELDS:
            row["rms_dense_" + f] = acc[(r["run_id"], f)]["dense"]["rms"]
            row["rms_tw_dense_" + f] = acc[(r["run_id"], f)]["dense"]["rms_tw"]
            row["rms_early_" + f] = acc[(r["run_id"], f)]["early"]["rms"]
            row["rms_hist_" + f] = acc[(r["run_id"], f)]["hist"]["rms"]
            row["maxabs_dense_" + f] = acc[(r["run_id"], f)]["dense"]["max_abs"]
            row["tmax_dense_" + f] = acc[(r["run_id"], f)]["dense"]["max_abs_t"]
        row["pass_dense"] = all(row["rms_dense_" + f] <= TOL[f] for f in FIELDS)
        row["pass_early"] = all(row["rms_early_" + f] <= TOL[f] for f in FIELDS)
        row["pass_primary"] = bool(row["pass_dense"] and row["pass_early"])
        row["within_tol_all"] = row["pass_primary"]
        row["reference"] = bool(r["run_id"] == "p1_exp5_g7")
        if row["reference"]:
            row["pass_primary"] = True
            row["within_tol_all"] = True
        sum_rows.append(row)
        acc_summary[r["run_id"]] = row

    for strat, rida, ridb, tag in adj_specs:
        row = dict(strategy=strat, run_id=rida + "_vs_" + ridb, grid=tag, role="adjacent")
        for f in FIELDS:
            row["rms_dense_" + f] = adj[(strat, tag, f)]["dense"]["rms"]
            row["rms_tw_dense_" + f] = adj[(strat, tag, f)]["dense"]["rms_tw"]
            row["rms_early_" + f] = adj[(strat, tag, f)]["early"]["rms"]
            row["rms_hist_" + f] = adj[(strat, tag, f)]["hist"]["rms"]
            row["maxabs_dense_" + f] = adj[(strat, tag, f)]["dense"]["max_abs"]
            row["tmax_dense_" + f] = adj[(strat, tag, f)]["dense"]["max_abs_t"]
        row["pass_dense"] = all(row["rms_dense_" + f] <= TOL[f] for f in FIELDS)
        row["pass_early"] = all(row["rms_early_" + f] <= TOL[f] for f in FIELDS)
        row["pass_primary"] = bool(row["pass_dense"] and row["pass_early"])
        row["within_tol_all"] = row["pass_primary"]
        row["reference"] = False
        sum_rows.append(row)
    write_csv_x("data/p5_accuracy_summary.csv", list(sum_rows[0].keys()), sum_rows)

    # ---------------- cost table ----------------
    cost_rows = []
    for r in runs:
        rid, g, s = r["run_id"], r["grid"], r["summary"]
        if r["strategy"] == "T009-B":
            s1, s2 = s["seg1"], s["seg2"]
            row = dict(strategy=r["strategy"], run_id=rid, grid=g, role=r["role"],
                       k_cell=float(s2["k_cell"]),
                       n_substeps=int(s["n_substeps"]), n_splits=int(s["n_splits"]),
                       n_solve_calls=int(s1["stats"]["n_solve_calls"]) + int(s2["stats"]["n_solve_calls"]),
                       n_newton_iters_all=int(s1["stats"]["n_newton_iters_all_calls"]) + int(s2["stats"]["n_newton_iters_all_calls"]),
                       sum_newton_iters=int(s1["sum_newton_iters"]) + int(s2["sum_newton_iters"]),
                       n_newton_fail=int(s1["stats"]["n_newton_fail_candidates"]) + int(s2["stats"]["n_newton_fail_candidates"]),
                       n_pre_rejects=int(s1["stats"]["n_pre_screen_rejects"]) + int(s2["stats"]["n_pre_screen_rejects"]),
                       n_post_rejects=int(s1["stats"]["n_post_screen_rejects"]) + int(s2["stats"]["n_post_screen_rejects"]),
                       n_friction_pre=0, n_friction_post=0, n_friction_splits=0,
                       n_screen_splits=int(s1["stats"]["n_screen_splits"]) + int(s2["stats"]["n_screen_splits"]),
                       max_nf_depth=max(int(s1["stats"]["max_nf_depth_attempted"]), int(s2["stats"]["max_nf_depth_attempted"])),
                       max_ev_depth=max(int(s1["stats"]["max_ev_depth_attempted"]), int(s2["stats"]["max_ev_depth_attempted"])),
                       max_scr_depth=max(int(s1["stats"]["max_scr_depth_attempted"]), int(s2["stats"]["max_scr_depth_attempted"])),
                       min_accepted_k=min(float(s1["stats"]["min_accepted_k"]), float(s2["stats"]["min_accepted_k"])),
                       max_newton_scaled_resid=max(float(s1["max_newton_scaled_resid"]), float(s2["max_newton_scaled_resid"])),
                       max_k_omega=max(s1["max_k_omega"], s1["max_k_omega_post"], s2["max_k_omega"], s2["max_k_omega_post"]),
                       max_k_lambda=max(s1["max_k_lambda"], s1["max_k_lambda_post"], s2["max_k_lambda"], s2["max_k_lambda_post"]),
                       max_k_friction=0.0, max_fr_rate_stage=0.0,
                       wall_time_s=float(s["wall_time_s"]), process_time_s=float(s["process_time_s"]),
                       wall_per_sim_s=float(s["wall_time_s"]) / T_END,
                       contact_exits=int(s1["event_counts"]["contact_exits"]) + int(s2["event_counts"]["contact_exits"]),
                       cutoff_exits=int(s1["event_counts"]["cutoff_exits"]) + int(s2["event_counts"]["cutoff_exits"]),
                       initial_E=float(s1["initial_E"]), final_E=float(s2["final_E"]),
                       delta_E_endpoints=float(s2["final_E"]) - float(s1["initial_E"]),
                       energy_boundary_jump=float(s2["initial_E"]) - float(s1["final_E"]),
                       ledger_identity_gap=float(s1["ledger_identity_gap"]) + float(s2["ledger_identity_gap"]),
                       max_norm_P_drift=max(float(s1["max_norm_P_drift_from_init"]), float(s2["max_norm_P_drift_from_init"])),
                       max_norm_L_drift=max(float(s1["max_norm_L_drift_from_init"]), float(s2["max_norm_L_drift_from_init"])),
                       min_d_nodes=min(float(s1["min_d_nodes"]), float(s2["min_d_nodes"])),
                       z_abs_max=max(float(s1["z_abs_max"]), float(s2["z_abs_max"])),
                       max_speed=max(float(s1["max_speed"]), float(s2["max_speed"])),
                       max_spin=max(float(s1["max_spin"]), float(s2["max_spin"])))
        else:
            st = s["stats"]
            row = dict(strategy=r["strategy"], run_id=rid, grid=g, role=r["role"],
                       k_cell=float(s["k_cell"]),
                       n_substeps=int(s["n_substeps"]), n_splits=int(s["n_splits"]),
                       n_solve_calls=int(st["n_solve_calls"]),
                       n_newton_iters_all=int(st["n_newton_iters_all_calls"]),
                       sum_newton_iters=int(s["sum_newton_iters"]),
                       n_newton_fail=int(st["n_newton_fail_candidates"]),
                       n_pre_rejects=int(st["n_pre_screen_rejects"]),
                       n_post_rejects=int(st["n_post_screen_rejects"]),
                       n_friction_pre=int(st.get("n_friction_pre_rejects", 0)),
                       n_friction_post=int(st.get("n_friction_post_rejects", 0)),
                       n_friction_splits=int(st.get("n_friction_splits", 0)),
                       n_screen_splits=int(st["n_screen_splits"]),
                       max_nf_depth=int(st["max_nf_depth_attempted"]),
                       max_ev_depth=int(st["max_ev_depth_attempted"]),
                       max_scr_depth=int(st["max_scr_depth_attempted"]),
                       min_accepted_k=float(st["min_accepted_k"]),
                       max_newton_scaled_resid=float(s["max_newton_scaled_resid"]),
                       max_k_omega=max(float(s["max_k_omega"]), float(s["max_k_omega_post"])),
                       max_k_lambda=max(float(s["max_k_lambda"]), float(s["max_k_lambda_post"])),
                       max_k_friction=float(s.get("max_k_friction", 0.0)),
                       max_fr_rate_stage=float(s.get("max_fr_rate_stage", 0.0)),
                       wall_time_s=float(s["wall_time_s"]), process_time_s=float(s["process_time_s"]),
                       wall_per_sim_s=float(s["wall_time_s"]) / T_END,
                       contact_exits=int(s["event_counts"]["contact_exits"]),
                       cutoff_exits=int(s["event_counts"]["cutoff_exits"]),
                       initial_E=float(s["initial_E"]), final_E=float(s["final_E"]),
                       delta_E_endpoints=float(s["delta_E_endpoints"]),
                       energy_boundary_jump=0.0,
                       ledger_identity_gap=float(s["ledger_identity_gap"]),
                       max_norm_P_drift=float(s["max_norm_P_drift_from_init"]),
                       max_norm_L_drift=float(s["max_norm_L_drift_from_init"]),
                       min_d_nodes=float(s["min_d_nodes"]),
                       z_abs_max=float(s["z_abs_max"]),
                       max_speed=float(s["max_speed"]),
                       max_spin=float(s["max_spin"]))
        cost_rows.append(row)
    write_csv_x("data/p5_cost.csv", list(cost_rows[0].keys()), cost_rows)

    # ---------------- energy terms ----------------
    en_rows = []
    for r in runs:
        rid, g, s = r["run_id"], r["grid"], r["summary"]
        if r["strategy"] == "T009-B":
            s1, s2 = s["seg1"], s["seg2"]
            rows_src = [("window", s1), ("remainder", s2)]
        else:
            rows_src = [("full", s)]
        for part, ss in rows_src:
            for pid in PAIR_IDS:
                pt = ss["pair_totals"][pid]
                en_rows.append(dict(strategy=r["strategy"], run_id=rid, grid=g, part=part,
                                    pair=pid, D_cn=float(pt["D_cn"]), D_ct=float(pt["D_ct"]),
                                    contact_steps=int(pt["contact_steps"]),
                                    friction_steps=int(pt["friction_steps"]),
                                    min_q=float(pt["min_q"]), max_wt_slip=float(pt["max_wt_slip"])))
    write_csv_x("data/p5_energy_terms.csv", list(en_rows[0].keys()), en_rows)

    # ---------------- event times ----------------
    ev_rows = []
    for r in runs:
        rid, g, s = r["run_id"], r["grid"], r["summary"]
        if r["strategy"] == "T009-B":
            ev_files = [("window", A010 / "data" / "runs" / "b_win_g7_events.json"),
                        ("remainder", A010 / "data" / "runs" / ("b_g%d_rest_events.json" % g))]
        elif r["strategy"] == "T009-A":
            ev_files = [("full", A002 / "data" / "runs" / (rid + "_events.json"))]
        else:
            ev_files = [("full", A010 / "data" / "runs" / (rid + "_events.json"))]
        for part, fp in ev_files:
            ev = json.loads(fp.read_text(encoding="ascii"))
            for e in ev["events"]:
                ev_rows.append(dict(strategy=r["strategy"], run_id=rid, grid=g,
                                    part=part, event_type=e["event_type"],
                                    pair_id=e.get("pair_id", ""), t_est=float(e["t_est"]),
                                    k_leaf=float(e["k_leaf"]),
                                    ev_depth=int(e.get("leaf_ev_depth", e.get("ev_depth", 0)))))
    write_csv_x("data/p5_event_times.csv", list(ev_rows[0].keys()), ev_rows)

    # ---------------- figures ----------------
    figs = []
    early_runs = [r for r in runs if r["run_id"] != "p1_exp5_g7"]
    for f, tlim, tag in (("v", 0.001, "early_v"), ("w", 0.001, "early_w"),
                         ("x", 0.005, "full_x"), ("z", 0.005, "full_z")):
        ser = []
        for r in early_runs:
            xs, ys = spatial_series(r["series"], ref, f, tlim)
            ser.append(dict(label=r["run_id"], xs=xs, ys=ys))
        path = "data/figures/fig_p5_%s_diff_vs_g7.svg" % tag
        svgplot.write_plot(path,
                           "T009 a011: spatial RMS of %s difference vs g7" % f,
                           "t (s)", "spatial RMS of %s difference" % f, ser,
                           logy=True, xlim=(0.0, tlim))
        figs.append(path)

    # ---------------- summary json ----------------
    summ = dict(task="T009", attempt="a011", part="Part 5/9",
                all_runs_completed=all(idx[k]["status"] == "COMPLETED" for k in idx),
                accuracy=acc_summary,
                adjacent={("%s_%s" % (strat, tag)): {f: dict(dense=adj[(strat, tag, f)]["dense"]["rms"],
                                                           early=adj[(strat, tag, f)]["early"]["rms"])
                                                    for f in FIELDS}
                          for strat, tag in set((a, d) for a, b, c, d in adj_specs)},
                cost={row["run_id"]: row for row in cost_rows},
                files=["data/p5_accuracy_long.csv", "data/p5_accuracy_summary.csv",
                       "data/p5_cost.csv", "data/p5_energy_terms.csv",
                       "data/p5_event_times.csv"] + figs)
    write_json_x("data/p5_summary.json", summ)

    print("P5_ANALYSIS_DONE runs", len(runs), "figs", len(figs))
    for r in runs:
        row = acc_summary[r["run_id"]]
        print("ACC %-16s dense(x %.2e v %.2e w %.2e z %.2e) early(x %.2e v %.2e w %.2e z %.2e) pass %s/%s" % (
            r["run_id"], row["rms_dense_x"], row["rms_dense_v"], row["rms_dense_w"],
            row["rms_dense_z"], row["rms_early_x"], row["rms_early_v"],
            row["rms_early_w"], row["rms_early_z"], row["pass_dense"], row["pass_early"]))
    for strat, rida, ridb, tag in adj_specs:
        row = [x for x in sum_rows if x["run_id"] == rida + "_vs_" + ridb][0]
        print("ADJ %-8s %s dense(x %.2e v %.2e w %.2e z %.2e) early(v %.2e w %.2e) pass %s" % (
            strat, tag, row["rms_dense_x"], row["rms_dense_v"], row["rms_dense_w"],
            row["rms_dense_z"], row["rms_early_v"], row["rms_early_w"], row["pass_primary"]))
    for row in cost_rows:
        print("COST %-16s sub %5d solve %5d wall %7.2f per_s %8.1f maxkfr %.4f max_newton %.2e dE %.2e gap %.2e" % (
            row["run_id"], row["n_substeps"], row["n_solve_calls"], row["wall_time_s"],
            row["wall_per_sim_s"], row["max_k_friction"], row["max_newton_scaled_resid"],
            row["delta_E_endpoints"], row["ledger_identity_gap"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
