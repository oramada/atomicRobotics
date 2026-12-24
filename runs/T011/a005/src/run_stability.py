"""T011 a005 perturbation stability runs (original scheme C, no artificial constraints)."""
import sys
sys.dont_write_bytecode = True

import csv
import json
import math
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import engineN as eN  # noqa: E402

TYPES = ["compression", "stretch", "vertex_offset", "asymmetric_spatial",
         "z_uniform_pos", "z_uniform_neg", "z_vertex_pos"]
CS = [1e-6, 1e-4, 1e-3]
B_DYN = 3600.0

FIELDS = ["run_id", "group", "pert_type", "amp_c", "material_set", "grid", "T",
          "control_run_id", "status", "failure_reason", "n_substeps", "n_splits",
          "wall_time_s", "harness_wall_s", "cum_harness_wall_s", "budget_reserve_s",
          "max_newton_scaled_resid", "min_d_nodes", "q_min_nodes", "q_max_nodes", "z_abs_max"]


def ctag(c):
    return "0" if c == 0.0 else ("%.0e" % c).replace("e-0", "e-")


def pert_state(pert_type, c, X0, u_rad, E_asym):
    h = 0.025
    dlt = c * h
    X = X0.copy()
    z = np.zeros(4)
    if pert_type == "off":
        pass
    elif pert_type == "compression":
        X = X0 - dlt * u_rad
    elif pert_type == "stretch":
        X = X0 + dlt * u_rad
    elif pert_type == "vertex_offset":
        X[0] = X0[0] + dlt * u_rad[0]
    elif pert_type == "asymmetric_spatial":
        X = X0 + dlt * E_asym
    elif pert_type == "z_uniform_pos":
        z = np.full(4, c)
    elif pert_type == "z_uniform_neg":
        z = np.full(4, -c)
    elif pert_type == "z_vertex_pos":
        z[0] = c
    else:
        raise ValueError("unknown pert_type " + pert_type)
    return X, z


def build_plan(SP):
    plans = []
    grids = SP["grids"]
    # Group 0
    for gname in ("G1", "G2", "G3"):
        gn = int(grids[gname]["grid"])
        west = 40.0 if gn == 3 else 20.0
        plans.append(dict(group=0, run_id="g0_off_%s" % gname.lower(), pert_type="off", amp_c=0.0,
                          material_set="4S", grid=gn, gname=gname, T=0.05,
                          control_run_id="g0_off_%s" % gname.lower(), west=west))
    # Group 1
    for t in TYPES:
        for c in CS:
            plans.append(dict(group=1, run_id="g1_%s_c%s" % (t, ctag(c)), pert_type=t, amp_c=c,
                              material_set="4S", grid=2, gname="G2", T=0.05,
                              control_run_id="g0_off_g2", west=20.0))
    # Group 2
    cross = [("off", 0.0), ("compression", 1e-3), ("stretch", 1e-3), ("asymmetric_spatial", 1e-4)]
    for t, c in cross:
        rid = "g2_cross_off_g3" if t == "off" else "g2_cross_%s_c%s" % (t, ctag(c))
        plans.append(dict(group=2, run_id=rid, pert_type=t, amp_c=c, material_set="4S",
                          grid=3, gname="G3", T=0.05,
                          control_run_id="g2_cross_off_g3", west=30.0))
    for t, c in [("stretch", 1e-4), ("z_uniform_pos", 1e-4)]:
        rid = "g2_4D_%s_c%s" % (t, ctag(c))
        plans.append(dict(group=2, run_id=rid, pert_type=t, amp_c=c, material_set="4D",
                          grid=2, gname="G2", T=0.05,
                          control_run_id="g0_off_g2", west=20.0))
    # Group 3 priority order
    g3_order = [(None, 0.0)] + [(t, 1e-4) for t in TYPES] + [(t, 1e-3) for t in TYPES] + [(t, 1e-6) for t in TYPES]
    for t, c in g3_order:
        rid = "g3_off_T03" if t is None else "g3_%s_c%s" % (t, ctag(c))
        plans.append(dict(group=3, run_id=rid, pert_type="off" if t is None else t, amp_c=c,
                          material_set="4S", grid=2, gname="G2", T=0.3,
                          control_run_id="g3_off_T03", west=100.0))
    return plans


def write_index(path, rows):
    with open(path, "w", newline="", encoding="ascii") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def main():
    P4 = json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))
    SP = json.loads((ROOT / "params" / "stab_params.json").read_text(encoding="ascii"))
    X0 = np.array(SP["X0"], float).reshape(4, 3)
    u_rad = np.array([X0[i] / np.linalg.norm(X0[i]) for i in range(4)])
    E_asym = np.array(SP["asym_unit_vectors"], float)
    MS = SP["materials"]["MAT_S"]
    MD = SP["materials"]["MAT_D"]
    pr = dict(physics=P4["physics"], solver=P4["solver"], common_solver=P4["common_solver"])

    plans = build_plan(SP)
    idx_path = ROOT / "data" / "stab_runs_index.csv"
    rows = []
    w_cum = 0.0
    budget_stopped = False
    g0_walls = []
    g1_walls = []

    for p in plans:
        g = p["group"]
        if g == 0:
            reserve = 2.0 * p["west"]
        elif g == 1:
            m0 = float(np.mean(g0_walls)) if g0_walls else 20.0
            reserve = 2.0 * m0
        elif g == 2:
            m1 = float(np.mean(g1_walls)) if g1_walls else (float(np.mean(g0_walls)) if g0_walls else 20.0)
            reserve = 2.5 * m1
        else:
            mA = float(np.mean(g1_walls)) if g1_walls else (float(np.mean(g0_walls)) if g0_walls else 20.0)
            reserve = 7.2 * mA

        allow = (not budget_stopped) and (w_cum + reserve <= B_DYN)
        if not allow:
            budget_stopped = True
            row = dict(run_id=p["run_id"], group=g, pert_type=p["pert_type"], amp_c=p["amp_c"],
                       material_set=p["material_set"], grid=p["grid"], T=p["T"],
                       control_run_id=p["control_run_id"], status="NOT_RUN_BUDGET",
                       failure_reason="", n_substeps=0, n_splits=0, wall_time_s=0.0,
                       harness_wall_s=0.0, cum_harness_wall_s=w_cum, budget_reserve_s=reserve,
                       max_newton_scaled_resid="", min_d_nodes="", q_min_nodes="", q_max_nodes="", z_abs_max="")
            rows.append(row)
            write_index(idx_path, rows)
            continue

        gr = SP["grids"][p["gname"]]
        lims = dict(lim_omega=gr["lim_omega"], lim_lambda=gr["lim_lambda"], lim_rel_motion=gr["lim_rel_motion"])
        mat_row = MS if p["material_set"] == "4S" else MD
        X, z = pert_state(p["pert_type"], p["amp_c"], X0, u_rad, E_asym)
        case_j = json.loads(json.dumps(P4["cases"]["Q1"]))
        case_j["case_id"] = "T011_stab_" + p["run_id"]
        case_j["T"] = p["T"]
        case_j["c"] = [list(mat_row) for _ in range(4)]
        case_j["gamma"] = [1.0, 1.0, 1.0, 1.0]
        case_j["u_spec"] = dict(type="const", value=0.0)
        case_j["dissipation_enabled"] = True
        case_j["initial_state"] = dict(x=X.tolist(), v=[[0.0, 0.0, 0.0] for _ in range(4)],
                                      w=[[0.0, 0.0, 0.0] for _ in range(4)], z=z.tolist())
        label = "a005_stab_g3" if p["grid"] == 3 else "a005_stab"
        t0 = time.time()
        s = eN.run_trajectory_c(p["run_id"], int(gr["grid"]), float(gr["k_max"]), lims, case_j, pr, label=label)
        dt = time.time() - t0
        w_cum += dt
        if p["group"] == 0 and s["status"] == "COMPLETED":
            g0_walls.append(dt)
        if p["group"] == 1 and s["status"] == "COMPLETED":
            g1_walls.append(dt)
        row = dict(run_id=p["run_id"], group=g, pert_type=p["pert_type"], amp_c=p["amp_c"],
                   material_set=p["material_set"], grid=p["grid"], T=p["T"],
                   control_run_id=p["control_run_id"], status=s["status"],
                   failure_reason="" if s["failure_reason"] is None else str(s["failure_reason"]),
                   n_substeps=s["n_substeps"], n_splits=s["n_splits"], wall_time_s=s["wall_time_s"],
                   harness_wall_s=dt, cum_harness_wall_s=w_cum, budget_reserve_s=reserve,
                   max_newton_scaled_resid=s["max_newton_scaled_resid"], min_d_nodes=s["min_d_nodes"],
                   q_min_nodes=s["q_min_nodes"], q_max_nodes=s["q_max_nodes"], z_abs_max=s["z_abs_max"])
        rows.append(row)
        write_index(idx_path, rows)
        print("STAB_RUN group %d %s %s subs %d wall %.2f cum %.2f" % (
            g, p["run_id"], s["status"], s["n_substeps"], dt, w_cum))
        sys.stdout.flush()

    ncomp = sum(1 for r in rows if r["status"] == "COMPLETED")
    nskip = sum(1 for r in rows if r["status"] == "NOT_RUN_BUDGET")
    nfail = sum(1 for r in rows if r["status"] not in ("COMPLETED", "NOT_RUN_BUDGET"))
    print("STAB_DONE planned %d completed %d budget_skipped %d failed %d cum_harness %.1f" % (
        len(plans), ncomp, nskip, nfail, w_cum))
    return 1 if nfail > 0 else 0


if __name__ == "__main__":
    raise SystemExit(main())
