"""T010 a011 Layer-2 production runs (original scheme C, N<=4).

Executes the 31-run matrix frozen in pre_registration.md, writes engine outputs
to data/runs/, a harness index data/l2_runs_index.csv and pre-run checks
data/l2_prechecks.csv. Read-only use of sealed Layer-1 solver code.
"""
import sys
sys.dont_write_bytecode = True

import csv
import json
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from common_t008 import write_csv_x  # noqa: E402
import physicsN as pn  # noqa: E402
import engineN as eN  # noqa: E402


def build_matrix():
    main = ["Q1", "Q2", "Q3", "Q4_S0", "Q4_S1", "Q4_D0", "Q4_D1", "Q5"]
    runs = []
    for c in main:
        for g in (1, 2, 3):
            runs.append(("l2_%s_g%d" % (c, g), c, g, "a011_L2_main"))
    for c in ("Q1_translate", "Q1_rotate", "Q1_mirror", "Q1_perm_fwd",
              "Q1_perm_rev"):
        runs.append(("l2_%s_g2" % c, c, 2, "a011_L2_invariance"))
    for c in ("COST_N2", "COST_N3"):
        runs.append(("l2_%s_g2" % c, c, 2, "a011_L2_cost"))
    return runs


def prechecks(P, p):
    q5 = P["cases"]["Q5"]
    x = np.asarray(q5["initial_state"]["x"], float)
    v = np.asarray(q5["initial_state"]["v"], float)
    w = np.asarray(q5["initial_state"]["w"], float)
    z = np.asarray(q5["initial_state"]["z"], float)
    rows = []
    ok_all = True
    for j in (1, 2, 3):
        sc = pn.stage_contact_pair(x[0], x[j], float(z[0]), float(z[j]),
                                   v[0], v[j], w[0], w[j], p, True)
        ok = bool(sc["wt_norm"] > 1e-3)
        ok_all = ok_all and ok
        rows.append(dict(check="Q5_initial_slip_wt_p0_p%d" % j,
                         value=float(sc["wt_norm"]), threshold=1e-3,
                         passed=ok, note=""));
    # initial pair q for Q1 and Q4_S0 (geometry sanity, informational)
    for cid in ("Q1", "Q4_S0"):
        cs = P["cases"][cid]
        xx = np.asarray(cs["initial_state"]["x"], float)
        zz = np.asarray(cs["initial_state"]["z"], float)
        for (i, j) in pn.pair_list(4):
            d = float(np.linalg.norm(xx[j] - xx[i]))
            s = p["h"] * np.exp(p["lambda"] * float(zz[i])) + \
                p["h"] * np.exp(p["lambda"] * float(zz[j]))
            rows.append(dict(check="initial_q_%s_%d%d" % (cid, i, j),
                             value=d / s, threshold=0.0, passed=True,
                             note="informational"))
    write_csv_x("data/l2_prechecks.csv", ["check", "value", "threshold", "passed",
                                          "note"], rows)
    return ok_all, rows


def main():
    t_harness0 = time.time()
    P = json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))
    p = P["physics"]
    pr = dict(physics=P["physics"], solver=P["solver"],
              common_solver=P["common_solver"])
    ok, _ = prechecks(P, p)
    if not ok:
        print("L2_PRECHECK_FAIL Q5 initial slip")
        return 1
    print("L2_PRECHECK_OK")
    runs = build_matrix()
    idx = []
    for n, (run_id, case_key, gno, label) in enumerate(runs, 1):
        case = P["cases"][case_key]
        g = P["grids"][gno - 1]
        if int(g["grid"]) != gno:
            raise RuntimeError("grid order mismatch")
        lims = dict(lim_omega=g["lim_omega"], lim_lambda=g["lim_lambda"],
                    lim_rel_motion=g["lim_rel_motion"])
        t0 = time.time()
        s = eN.run_trajectory_c(run_id, gno, g["k_max"], lims, case, pr,
                               label=label)
        dt = time.time() - t0
        ev = s["event_counts"]
        stats = s["stats"]
        row = dict(run_id=run_id, label=label, case_id=s["case_id"], N=s["N"],
                   grid=gno, k_cell=s["k_cell"], status=s["status"],
                   failure_reason="" if s["failure_reason"] is None
                   else str(s["failure_reason"]),
                   t_reached=s["t_reached"], n_substeps=s["n_substeps"],
                   n_splits=s["n_splits"], n_solve_calls=stats["n_solve_calls"],
                   n_newton_iters_all=stats["n_newton_iters_all_calls"],
                   sum_newton_iters=s["sum_newton_iters"],
                   n_newton_fail_candidates=stats["n_newton_fail_candidates"],
                   max_newton_iter=s["max_newton_iters_used"],
                   max_newton_scaled_resid=s["max_newton_scaled_resid"],
                   wall_time_s=s["wall_time_s"], process_time_s=s["process_time_s"],
                   harness_wall_s=dt,
                   ledger_identity_gap=s["ledger_identity_gap"],
                   max_norm_P_drift=s["max_norm_P_drift_from_init"],
                   max_norm_L_drift=s["max_norm_L_drift_from_init"],
                   min_d_nodes=s["min_d_nodes"], z_abs_max=s["z_abs_max"],
                   q_min_nodes=s["q_min_nodes"], q_max_nodes=s["q_max_nodes"],
                   max_simultaneous_contact_pairs=s["max_simultaneous_contact_pairs"],
                   n_steps_ge2_contact=s["n_steps_ge2_contact"],
                   n_steps_all_contact=s["n_steps_all_contact"],
                   n_steps_any_friction=s["n_steps_any_friction"],
                   contact_entries=ev["contact_entries"],
                   contact_exits=ev["contact_exits"],
                   cutoff_entries=ev["cutoff_entries"],
                   cutoff_exits=ev["cutoff_exits"])
        idx.append(row)
        print("L2_RUN %d/%d %s %s subs %d splits %d wall %.2f harness %.2f" % (
            n, len(runs), run_id, s["status"], s["n_substeps"], s["n_splits"],
            s["wall_time_s"], dt))
        sys.stdout.flush()
    cols = list(idx[0].keys())
    write_csv_x("data/l2_runs_index.csv", cols, idx)
    total = time.time() - t_harness0
    ncomp = sum(1 for r in idx if r["status"] == "COMPLETED")
    print("L2_DONE runs %d completed %d harness_wall %.1f" % (len(idx), ncomp, total))
    return 0 if ncomp == len(idx) else 1


if __name__ == "__main__":
    raise SystemExit(main())
