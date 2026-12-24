"""T010 a014 extension runs: G4 grid for the 8 main cases + 12 non-contacting
Q4F control runs (4 cases x G1-G3). Original scheme C, unchanged solver.
Writes engine outputs under data/runs/ and harness index data/l2x_runs_index.csv.
"""
import sys
sys.dont_write_bytecode = True

import json
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from common_t008 import write_csv_x  # noqa: E402
import engineN as eN  # noqa: E402

MAIN = ["Q1", "Q2", "Q3", "Q4_S0", "Q4_S1", "Q4_D0", "Q4_D1", "Q5"]
FCASES = ["Q4_S0F", "Q4_S1F", "Q4_D0F", "Q4_D1F"]


def main():
    t0 = time.time()
    P = json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))
    X = json.loads((ROOT / "params" / "params_ext.json").read_text(encoding="ascii"))
    pr = dict(physics=P["physics"], solver=P["solver"],
              common_solver=P["common_solver"])
    g4 = X["grid4"]
    lims4 = dict(lim_omega=g4["lim_omega"], lim_lambda=g4["lim_lambda"],
                 lim_rel_motion=g4["lim_rel_motion"])
    jobs = []
    for c in MAIN:
        jobs.append(("l2x_%s_g4" % c, P["cases"][c], 4, g4["k_max"], lims4,
                     "a014_G4"))
    for c in FCASES:
        for gn in (1, 2, 3):
            g = P["grids"][gn - 1]
            lims = dict(lim_omega=g["lim_omega"], lim_lambda=g["lim_lambda"],
                        lim_rel_motion=g["lim_rel_motion"])
            jobs.append(("l2x_%s_g%d" % (c, gn), X["casesF"][c], gn, g["k_max"],
                         lims, "a014_Q4F"))
    idx = []
    for n, (run_id, case, gno, k_cell, lims, label) in enumerate(jobs, 1):
        t1 = time.time()
        s = eN.run_trajectory_c(run_id, gno, k_cell, lims, case, pr, label=label)
        dt = time.time() - t1
        ev = s["event_counts"]
        st = s["stats"]
        idx.append(dict(run_id=run_id, label=label, case_id=s["case_id"], N=s["N"],
                        grid=s["grid_index"], k_cell=s["k_cell"], status=s["status"],
                        failure_reason="" if s["failure_reason"] is None
                        else str(s["failure_reason"]),
                        t_reached=s["t_reached"], n_substeps=s["n_substeps"],
                        n_splits=s["n_splits"], n_solve_calls=st["n_solve_calls"],
                        n_newton_iters_all=st["n_newton_iters_all_calls"],
                        sum_newton_iters=s["sum_newton_iters"],
                        max_newton_iter=s["max_newton_iters_used"],
                        max_newton_scaled_resid=s["max_newton_scaled_resid"],
                        wall_time_s=s["wall_time_s"],
                        process_time_s=s["process_time_s"], harness_wall_s=dt,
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
                        cutoff_exits=ev["cutoff_exits"]))
        print("L2X_RUN %d/%d %s %s subs %d splits %d wall %.2f" % (
            n, len(jobs), run_id, s["status"], s["n_substeps"], s["n_splits"],
            s["wall_time_s"]))
        sys.stdout.flush()
    write_csv_x("data/l2x_runs_index.csv", list(idx[0].keys()), idx)
    ncomp = sum(1 for r in idx if r["status"] == "COMPLETED")
    print("L2X_DONE runs %d completed %d harness_wall %.1f" % (
        len(idx), ncomp, time.time() - t0))
    return 0 if ncomp == len(idx) else 1


if __name__ == "__main__":
    raise SystemExit(main())
