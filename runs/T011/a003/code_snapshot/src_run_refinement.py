"""T011 a003: Q2/Q5 full 5 ms scheme-C runs at G4-G7 with frozen budget gate."""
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
import engineN as eN  # noqa: E402

REPO = ROOT.parents[2]
G4_DIR = REPO / "runs" / "T010" / "a014" / "data" / "runs"

PARAMS = json.loads((ROOT / "params" / "params_grids_g4_g7.json").read_text(encoding="ascii"))
P4 = json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))
WALL_EST = {(4, "Q2"): 15.0, (4, "Q5"): 13.0, (5, "Q2"): 35.0, (5, "Q5"): 32.0,
            (6, "Q2"): 80.0, (6, "Q5"): 70.0, (7, "Q2"): 170.0, (7, "Q5"): 150.0}
BUDGET_S = 1500.0

PLAN = []
for g in PARAMS["grids"]:
    gn = int(g["grid"])
    for ck in ("Q2", "Q5"):
        PLAN.append((ck, gn, float(g["k_max"]), dict(lim_omega=float(g["lim_omega"]),
                                                    lim_lambda=float(g["lim_lambda"]),
                                                    lim_rel_motion=float(g["lim_rel_motion"])),
                     WALL_EST[(gn, ck)]))

FIELDS = ["run_id", "case", "grid", "k_cell", "status", "failure_reason", "t_reached",
          "n_substeps", "n_splits", "wall_time_s", "process_time_s", "harness_wall_s",
          "cum_harness_wall_s", "wall_est_s", "max_newton_scaled_resid", "n_newton_fail_candidates",
          "max_spin", "min_d_nodes", "z_abs_max", "ledger_identity_gap", "budget_gate_ok",
          "note"]


def write_index(rows):
    path = ROOT / "data" / "l3_runs_index.csv"
    with open(path, "w", newline="", encoding="ascii") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def prefix_check():
    # Compare fresh G4 nominal states and early w RMS vs sealed T010 a014 G4.
    out_rows = []
    for ck in ("Q2", "Q5"):
        a_id = "l3_%s_g4" % ck
        b_id = "l2x_%s_g4" % ck
        fa = ROOT / "data" / "runs" / (a_id + "_nominal_states.csv")
        fb = G4_DIR / (b_id + "_nominal_states.csv")
        ra = list(csv.DictReader(open(fa, newline="", encoding="ascii")))
        rb = list(csv.DictReader(open(fb, newline="", encoding="ascii")))
        ta = np.array([float(r["t"]) for r in ra])
        tb = np.array([float(r["t"]) for r in rb])
        # state columns are x0_0 ... w3_2 and z0..z3
        state_cols = []
        for nm in ("x", "v", "w"):
            for pi in range(4):
                for k in range(3):
                    state_cols.append("%s%d_%d" % (nm, pi, k))
        state_cols += ["z%d" % i for i in range(4)]
        A = np.array([[float(r[c]) for c in state_cols] for r in ra])
        B = np.array([[float(r[c]) for c in state_cols] for r in rb])
        n = min(len(ra), len(rb))
        max_t_diff = float(np.max(np.abs(ta[:n] - tb[:n]))) if n else -1.0
        max_diff = float(np.max(np.abs(A[:n] - B[:n]))) if n else -1.0
        out_rows.append(dict(case=ck, fresh_rows=len(ra), sealed_rows=len(rb),
                             max_time_diff=max_t_diff, max_state_diff=max_diff,
                             passed=(len(ra) == len(rb) and max_t_diff == 0.0 and max_diff == 0.0)))
    return out_rows


def main():
    pr = dict(physics=P4["physics"], solver=P4["solver"], common_solver=P4["common_solver"])
    rows = []
    w_cum = 0.0
    stopped = False
    for idx, (ck, gn, kmax, lims, west) in enumerate(PLAN, 1):
        run_id = "l3_%s_g%d" % (ck, gn)
        case = P4["cases"][ck]
        if w_cum + 2.0 * west > BUDGET_S:
            stopped = True
        if stopped:
            row = dict(run_id=run_id, case=ck, grid=gn, k_cell=kmax, status="NOT_RUN_BUDGET",
                       failure_reason="", t_reached=0.0, n_substeps=0, n_splits=0,
                       wall_time_s=0.0, process_time_s=0.0, harness_wall_s=0.0,
                       cum_harness_wall_s=w_cum, wall_est_s=west,
                       max_newton_scaled_resid="", n_newton_fail_candidates="",
                       max_spin="", min_d_nodes="", z_abs_max="", ledger_identity_gap="",
                       budget_gate_ok=False, note="skipped by pre-registered budget gate")
            rows.append(row)
            write_index(rows)
            continue
        case_run = dict(case)
        case_run["T"] = 0.005
        t0 = time.time()
        s = eN.run_trajectory_c(run_id, gn, kmax, lims, case_run, pr, label="a003_G%d" % gn)
        dt = time.time() - t0
        w_cum += dt
        stats = s["stats"]
        row = dict(run_id=run_id, case=ck, grid=gn, k_cell=s["k_cell"], status=s["status"],
                   failure_reason="" if s["failure_reason"] is None else str(s["failure_reason"]),
                   t_reached=s["t_reached"], n_substeps=s["n_substeps"], n_splits=s["n_splits"],
                   wall_time_s=s["wall_time_s"], process_time_s=s["process_time_s"],
                   harness_wall_s=dt, cum_harness_wall_s=w_cum, wall_est_s=west,
                   max_newton_scaled_resid=s["max_newton_scaled_resid"],
                   n_newton_fail_candidates=stats["n_newton_fail_candidates"],
                   max_spin=s["max_spin"], min_d_nodes=s["min_d_nodes"], z_abs_max=s["z_abs_max"],
                   ledger_identity_gap=s["ledger_identity_gap"], budget_gate_ok=True, note="")
        rows.append(row)
        write_index(rows)
        print("L3_RUN %d/%d %s %s subs %d wall %.2f cum %.2f" % (
            idx, len(PLAN), run_id, s["status"], s["n_substeps"], dt, w_cum))
        sys.stdout.flush()
    pc = prefix_check()
    write_csv_x("data/g4_prefix_check.csv",
                ["case", "fresh_rows", "sealed_rows", "max_time_diff", "max_state_diff", "passed"], pc)
    ncomp = sum(1 for r in rows if r["status"] == "COMPLETED")
    nskip = sum(1 for r in rows if r["status"] == "NOT_RUN_BUDGET")
    nfail = sum(1 for r in rows if r["status"] not in ("COMPLETED", "NOT_RUN_BUDGET"))
    print("L3_DONE planned 8 completed %d budget_skipped %d failed %d cum_harness %.1f" % (
        ncomp, nskip, nfail, w_cum))
    return 1 if nfail > 0 else 0


if __name__ == "__main__":
    raise SystemExit(main())
