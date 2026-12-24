"""T010 a005: refinement runs F-A_s/F-B_s/F-C_s/F-D_s (short) and F-B/F-C/F-D (full).

Uses frozen T009 a010 engine3_fric.py (scheme C + k*Lambda_f limit) unchanged,
with the exp5_friction_spin case and physics copied read-only from T009 a002.
Writes exclusively under this attempt's data/.
"""
import sys
sys.dont_write_bytecode = True

import copy
import csv
import json
import math
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[4]
A002 = REPO / "runs" / "T009" / "a002"
A010 = REPO / "runs" / "T009" / "a010"
sys.path.insert(0, str(ROOT / "src"))
import engine3_fric as eng  # noqa: E402


def read_csv(path):
    with open(path, "r", encoding="ascii", newline="") as fh:
        return list(csv.DictReader(fh))


def write_csv_x(rel, fields, rows):
    path = ROOT / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "x", encoding="ascii", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def write_json_x(rel, obj):
    path = ROOT / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "x", encoding="ascii", newline="\n") as fh:
        fh.write(json.dumps(obj, indent=2, ensure_ascii=True, sort_keys=True) + "\n")


def verify_frozen():
    import hashlib
    ch = json.loads((ROOT / "data" / "code_hashes.json").read_text(encoding="ascii"))
    bad = []
    for rel, h in ch["files_sha256"].items():
        got = hashlib.sha256((ROOT / rel).read_bytes()).hexdigest()
        if got != h:
            bad.append(rel)
    if bad:
        raise RuntimeError("frozen hash mismatch: " + ",".join(bad))
    return len(ch["files_sha256"])


def stats_from_sub(path):
    rows = read_csv(path)
    ks = np.array([float(r["k"]) for r in rows])
    return float(np.mean(ks)), float(np.median(ks)), len(ks)


def main():
    nfrozen = verify_frozen()
    print("FROZEN_HASHES_OK", nfrozen)
    fp = json.loads((ROOT / "params" / "f_params.json").read_text(encoding="ascii"))
    p1 = json.loads((A002 / "params" / "p1_params.json").read_text(encoding="ascii"))
    pr = dict(physics=p1["physics"], solver=p1["solver"], common_solver=p1["common_solver"])
    grids = {int(g["grid"]): g for g in p1["grids"]}
    base_case = p1["case"]

    def make_case(T, case_id):
        c = copy.deepcopy(base_case)
        c["T"] = float(T)
        c["t0"] = 0.0
        c["case_id"] = case_id
        return c

    rows = []

    def run_spec(spec):
        rid = spec["run_id"]
        g = int(spec["grid"])
        grid = grids[g]
        k_cell = float(grid["k_max"])
        lims = dict(lim_omega=float(grid["lim_omega"]),
                    lim_lambda=float(grid["lim_lambda"]),
                    lim_rel_motion=float(grid["lim_rel_motion"]),
                    lim_friction=float(spec["lim_friction"]))
        case = make_case(spec["T"], "exp5_" + rid)
        t0 = time.perf_counter()
        s = eng.run_trajectory_c(rid, g, k_cell, lims, case, pr,
                                 label="T010 a005 %s grid %d lim_fr %.2f T %.7g" % (
                                     spec["label"], g, spec["lim_friction"], spec["T"]))
        mean_k, med_k, nsub = stats_from_sub(ROOT / "data" / "runs" / (rid + "_substeps.csv"))
        st = s["stats"]
        row = dict(run_id=rid, label=spec["label"], phase=spec["role"], grid=g,
                   k_cell=k_cell, lim_friction=float(spec["lim_friction"]),
                   T=float(spec["T"]), status=s["status"],
                   failure_reason=s["failure_reason"] or "",
                   n_substeps=int(s["n_substeps"]), n_splits=int(s["n_splits"]),
                   n_solve_calls=int(st["n_solve_calls"]),
                   n_newton_iters_all=int(st["n_newton_iters_all_calls"]),
                   n_newton_iters_acc=int(st["n_newton_iters_accepted"]),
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
                   mean_accepted_k=mean_k, median_accepted_k=med_k,
                   max_newton_scaled_resid=float(s["max_newton_scaled_resid"]),
                   sum_newton_iters=int(s["sum_newton_iters"]),
                   max_k_friction=float(s.get("max_k_friction", 0.0)),
                   max_fr_rate_stage=float(s.get("max_fr_rate_stage", 0.0)),
                   max_k_omega=float(max(s["max_k_omega"], s["max_k_omega_post"])),
                   max_k_lambda=float(max(s["max_k_lambda"], s["max_k_lambda_post"])),
                   ledger_identity_gap=float(s["ledger_identity_gap"]),
                   delta_E_endpoints=float(s["delta_E_endpoints"]),
                   max_norm_P_drift=float(s["max_norm_P_drift_from_init"]),
                   max_norm_L_drift=float(s["max_norm_L_drift_from_init"]),
                   min_d_nodes=float(s["min_d_nodes"]), z_abs_max=float(s["z_abs_max"]),
                   contact_exits=int(s["event_counts"]["contact_exits"]),
                   cutoff_exits=int(s["event_counts"]["cutoff_exits"]),
                   wall_time_s=float(s["wall_time_s"]),
                   process_time_s=float(s["process_time_s"]),
                   harness_elapsed_s=float(time.perf_counter() - t0),
                   prefix_match="")
        print("RUN %-6s %-6s %-5s status %s sub %5d mean_k %.3e med_k %.3e max_kfr %.4f wall %.2f" % (
            rid, spec["label"], spec["role"], s["status"], row["n_substeps"], mean_k, med_k,
            row["max_k_friction"], row["wall_time_s"]), flush=True)
        return row, s

    # ---------------- phase 1: short ----------------
    meta = {}
    for spec in fp["phase1_short_runs"]:
        row, s = run_spec(spec)
        meta[spec["run_id"]] = (row, s)
        rows.append(row)
        if s["status"] != "COMPLETED":
            row["status"] = s["status"]

    # prefix consistency f_a_s vs sealed a010 c_g3
    def prefix_check():
        fa = read_csv(ROOT / "data" / "runs" / "f_a_s_substeps.csv")
        cg = read_csv(A010 / "data" / "runs" / "c_g3_substeps.csv")
        n = min(len(fa), len(cg))
        same_rows = 0
        maxdiff = 0.0
        cols = [c for c in fa[0].keys() if c in cg[0].keys()]
        for i in range(n):
            ok = all(fa[i][c] == cg[i][c] for c in cols)
            if ok:
                same_rows += 1
            else:
                for c in ("t_start", "t_end", "k", "q_pre_min", "newton_scaled_resid"):
                    try:
                        maxdiff = max(maxdiff, abs(float(fa[i][c]) - float(cg[i][c])))
                    except (KeyError, ValueError):
                        pass
        return dict(n_short=len(fa), n_c_g3_prefix=len([1 for r in cg if float(r["t_end"]) <= fp["T_short"] + 1e-14]),
                    same_rows=same_rows, max_numeric_diff=maxdiff,
                    match=bool(same_rows == len(fa) and len(fa) > 0))

    # compare f_a_s against c_g3 prefix by substep count directly
    fa_rows = read_csv(ROOT / "data" / "runs" / "f_a_s_substeps.csv")
    cg_rows = read_csv(A010 / "data" / "runs" / "c_g3_substeps.csv")
    npre = len(fa_rows)
    if npre <= len(cg_rows):
        cols = [c for c in fa_rows[0].keys() if c in cg_rows[0].keys()]
        same_rows = sum(1 for i in range(npre) if all(fa_rows[i][c] == cg_rows[i][c] for c in cols))
        maxdiff = 0.0
        for i in range(npre):
            for c in ("t_start", "t_end", "k", "q_pre_min", "newton_scaled_resid"):
                maxdiff = max(maxdiff, abs(float(fa_rows[i][c]) - float(cg_rows[i][c])))
        pref = dict(n_short=npre, same_rows=same_rows, max_numeric_diff=maxdiff,
                    match=bool(same_rows == npre))
    else:
        pref = dict(n_short=npre, same_rows=0, max_numeric_diff=None, match=False)
    for r in rows:
        if r["run_id"] == "f_a_s":
            r["prefix_match"] = str(pref["match"])
    print("PREFIX_CHECK", pref, flush=True)

    by = {r["run_id"]: r for r in rows}
    rule = fp["decision_rule"]
    all_completed = all(r["status"] == "COMPLETED" for r in rows)
    mean_order = (by["f_b_s"]["mean_accepted_k"] < by["f_a_s"]["mean_accepted_k"]
                  and by["f_c_s"]["mean_accepted_k"] < by["f_b_s"]["mean_accepted_k"]
                  and by["f_d_s"]["mean_accepted_k"] < by["f_a_s"]["mean_accepted_k"])
    med_order = (by["f_b_s"]["median_accepted_k"] < by["f_a_s"]["median_accepted_k"]
                 and by["f_c_s"]["median_accepted_k"] < by["f_b_s"]["median_accepted_k"])
    friction_active = all(by[k]["max_k_friction"] <= 1.0 + 1e-9 and
                          by[k]["n_friction_splits"] > 0
                          for k in ("f_a_s", "f_b_s", "f_c_s", "f_d_s"))
    ratio_sub = 2836.0 / 890.0
    est = {k: by[k]["wall_time_s"] * ratio_sub for k in ("f_b_s", "f_c_s", "f_d_s")}
    budget_ok = bool(all(v <= 600.0 for v in est.values()) and sum(est.values()) <= 1500.0)
    proceed = bool(all_completed and mean_order and med_order and friction_active
                   and pref["match"] and budget_ok)
    decision = dict(
        all_completed=all_completed, mean_order=mean_order, median_order=med_order,
        friction_active=friction_active, prefix_match=pref["match"], budget_ok=budget_ok,
        prefix=pref, projected_full_wall_s=est, projected_total_wall_s=sum(est.values()),
        short_means={k: by[k]["mean_accepted_k"] for k in ("f_a_s", "f_b_s", "f_c_s", "f_d_s")},
        short_medians={k: by[k]["median_accepted_k"] for k in ("f_a_s", "f_b_s", "f_c_s", "f_d_s")},
        short_wall={k: by[k]["wall_time_s"] for k in ("f_a_s", "f_b_s", "f_c_s", "f_d_s")},
        proceed_to_phase2=proceed,
    )
    write_json_x("data/phase_decision.json", decision)
    print("PHASE_DECISION proceed=%s est_full_wall=%s" % (proceed, est), flush=True)

    if proceed:
        for spec in fp["phase2_full_runs"]:
            row, s = run_spec(spec)
            meta[spec["run_id"]] = (row, s)
            rows.append(row)

    fields = ["run_id", "label", "phase", "grid", "k_cell", "lim_friction", "T", "status",
              "failure_reason", "n_substeps", "n_splits", "n_solve_calls",
              "n_newton_iters_all", "n_newton_iters_acc", "n_newton_fail", "n_pre_rejects",
              "n_post_rejects", "n_friction_pre", "n_friction_post", "n_friction_splits",
              "n_screen_splits", "max_nf_depth", "max_ev_depth", "max_scr_depth",
              "min_accepted_k", "mean_accepted_k", "median_accepted_k",
              "max_newton_scaled_resid", "sum_newton_iters", "max_k_friction",
              "max_fr_rate_stage", "max_k_omega", "max_k_lambda", "ledger_identity_gap",
              "delta_E_endpoints", "max_norm_P_drift", "max_norm_L_drift", "min_d_nodes",
              "z_abs_max", "contact_exits", "cutoff_exits", "wall_time_s",
              "process_time_s", "harness_elapsed_s", "prefix_match"]
    write_csv_x("data/f_runs_index.csv", fields, rows)
    sum_wall = sum(r["wall_time_s"] for r in rows)
    print("F_HARNESS_DONE rows %d proceed %s total_wall %.1f" % (len(rows), proceed, sum_wall))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
