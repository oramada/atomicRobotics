"""T011 a006 R1/R2 paired constant-drive runs from verified rest TET(0.05) z=0."""
import sys
sys.dont_write_bytecode = True

import csv
import json
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import engineN_ext as eN  # noqa: E402

FIELDS = ["stage", "run_id", "comp", "signal", "grid", "k_cell", "T", "off_run_id",
          "u_type", "status", "failure_reason", "n_substeps", "n_splits",
          "wall_time_s", "harness_wall_s", "cum_harness_wall_s", "budget_reserve_s",
          "max_newton_scaled_resid", "min_d_nodes", "q_min_nodes", "q_max_nodes",
          "z_abs_max", "ledger_gap", "W_drive_total", "D_resp_total"]


def west_prior(g, sig):
    if sig == "off":
        return 5.0 if g < 3 else 10.0
    return {1: 30.0, 2: 70.0, 3: 150.0}[g]


def write_index(path, rows):
    with open(path, "w", newline="", encoding="ascii") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def main():
    P4 = json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))
    RC = json.loads((ROOT / "params" / "r12_params.json").read_text(encoding="ascii"))
    pr = dict(physics=P4["physics"], solver=P4["solver"], common_solver=P4["common_solver"])
    X0 = np.array(RC["X0"], float).reshape(4, 3)
    z0 = np.zeros(4).tolist()
    v0 = [[0.0, 0.0, 0.0] for _ in range(4)]
    w0 = [[0.0, 0.0, 0.0] for _ in range(4)]
    grids = RC["grids"]
    b_cap = float(RC["B_cap"])

    idx_path = ROOT / "data" / "r12_runs_index.csv"
    rows = []
    w_cum = 0.0
    budget_stopped = False

    def exec_slot(stage, run_id, comp, sig, g, T, reserve):
        nonlocal w_cum, budget_stopped
        gr = grids["G%d" % g]
        off_rid = ("b0_%s_off_g%d" % (comp, g)) if stage == "A" else ("b1_%s_off_g%d" % (comp, g))
        allow = (not budget_stopped) and (w_cum + reserve <= b_cap)
        if not allow:
            budget_stopped = True
            row = dict(stage=stage, run_id=run_id, comp=comp, signal=sig, grid=g,
                       k_cell=float(gr["k_max"]), T=T, off_run_id=off_rid,
                       u_type=RC["signals"][sig]["type"], status="NOT_RUN_BUDGET",
                       failure_reason="", n_substeps=0, n_splits=0, wall_time_s=0.0,
                       harness_wall_s=0.0, cum_harness_wall_s=w_cum, budget_reserve_s=reserve,
                       max_newton_scaled_resid="", min_d_nodes="", q_min_nodes="", q_max_nodes="",
                       z_abs_max="", ledger_gap="", W_drive_total="", D_resp_total="")
            rows.append(row)
            write_index(idx_path, rows)
            return None
        lims = dict(lim_omega=gr["lim_omega"], lim_lambda=gr["lim_lambda"], lim_rel_motion=gr["lim_rel_motion"])
        case_j = json.loads(json.dumps(P4["cases"]["Q1"]))
        case_j["case_id"] = "T011_R12_" + run_id
        case_j["T"] = float(T)
        case_j["c"] = [list(crow) for crow in RC["comps"][comp]]
        case_j["gamma"] = [1.0, 1.0, 1.0, 1.0]
        case_j["u_spec"] = json.loads(json.dumps(RC["signals"][sig]))
        case_j["u_kinks"] = list(RC["u_kinks_pwl"]) if RC["signals"][sig]["type"] == "pwl" else []
        case_j["dissipation_enabled"] = True
        case_j["pair_order"] = "fwd"
        case_j["initial_state"] = dict(x=X0.tolist(), v=v0, w=w0, z=z0)
        t0 = time.time()
        s = eN.run_trajectory_c(run_id, int(gr["grid"]), float(gr["k_max"]), lims, case_j, pr, label="a006_r12")
        dt = time.time() - t0
        w_cum += dt
        lt = s["ledger_totals"]
        row = dict(stage=stage, run_id=run_id, comp=comp, signal=sig, grid=g,
                   k_cell=float(gr["k_max"]), T=float(T), off_run_id=off_rid,
                   u_type=case_j["u_spec"]["type"], status=s["status"],
                   failure_reason="" if s["failure_reason"] is None else str(s["failure_reason"]),
                   n_substeps=s["n_substeps"], n_splits=s["n_splits"], wall_time_s=s["wall_time_s"],
                   harness_wall_s=dt, cum_harness_wall_s=w_cum, budget_reserve_s=reserve,
                   max_newton_scaled_resid=s["max_newton_scaled_resid"], min_d_nodes=s["min_d_nodes"],
                   q_min_nodes=s["q_min_nodes"], q_max_nodes=s["q_max_nodes"], z_abs_max=s["z_abs_max"],
                   ledger_gap=s["ledger_identity_gap"], W_drive_total=lt["W_drive"],
                   D_resp_total=lt["D_resp"])
        rows.append(row)
        write_index(idx_path, rows)
        print("R12_RUN stage %s %s %s subs %d wall %.2f cum %.2f" % (
            stage, run_id, s["status"], s["n_substeps"], dt, w_cum))
        sys.stdout.flush()
        return row

    # Stage A: full 0.05 s paired 3-grid matrix (also serves as frozen cost benchmark)
    T_base = float(RC["T_base"])
    for comp in ("4S", "2S2D"):
        for sig in ("off", "pos_const", "neg_const"):
            for g in (1, 2, 3):
                rid = "b0_%s_%s_g%d" % (comp, sig, g)
                reserve = 1.5 * west_prior(g, sig)
                exec_slot("A", rid, comp, sig, g, T_base, reserve)

    # Measured walls per (comp, grid, signal) from completed Stage A
    w_meas = {}
    for r in rows:
        if r["stage"] == "A" and r["status"] == "COMPLETED":
            w_meas[(r["comp"], int(r["grid"]), r["signal"])] = float(r["harness_wall_s"])

    def w_unit(comp, g, sig, T):
        base = w_meas.get((comp, g, sig), west_prior(g, sig))
        return base * (T / T_base) * 1.4

    # Stage B package selection (frozen rule)
    rem = b_cap - w_cum - 60.0
    pkg_est = []
    chosen_idx = None
    for idx, pkg in enumerate(RC["packages"]):
        T = float(pkg["T"])
        is_dup = abs(T - T_base) < 1e-12
        tot = 0.0
        if not is_dup:
            for comp in pkg["comps"]:
                for sig in ("off", "pos_const", "neg_const"):
                    if sig not in pkg["signals"]:
                        continue
                    for g in (1, 2, 3):
                        tot += w_unit(comp, g, sig, T)
        pkg_est.append(dict(index=idx, T=T, signals=pkg["signals"], comps=pkg["comps"],
                            est_new_wall_s=tot, budget_remaining_minus_60_s=rem))
        if chosen_idx is None and tot <= rem:
            chosen_idx = idx
    if chosen_idx is None:
        chosen_idx = len(RC["packages"]) - 1

    sel = dict(selected_package_index=chosen_idx, packages=pkg_est, w_cum_after_stage_A=w_cum,
               b_cap=b_cap)
    (ROOT / "data" / "stage_b_selection.json").write_text(
        json.dumps(sel, indent=2) + "\n", encoding="ascii", newline="\n")

    pkg = RC["packages"][chosen_idx]
    Tm = float(pkg["T"])
    if abs(Tm - T_base) >= 1e-12:
        for comp in pkg["comps"]:
            for sig in ("off", "pos_const", "neg_const"):
                if sig not in pkg["signals"]:
                    continue
                for g in (1, 2, 3):
                    est = w_unit(comp, g, sig, Tm)
                    rid = "b1_%s_%s_g%d" % (comp, sig, g)
                    exec_slot("B", rid, comp, sig, g, Tm, 1.5 * est)

    ncomp = sum(1 for r in rows if r["status"] == "COMPLETED")
    nskip = sum(1 for r in rows if r["status"] == "NOT_RUN_BUDGET")
    nfail = sum(1 for r in rows if r["status"] not in ("COMPLETED", "NOT_RUN_BUDGET"))
    print("R12_DONE rows %d completed %d budget_skipped %d failed %d cum_harness %.1f stageB_pkg %d Tm %g" % (
        len(rows), ncomp, nskip, nfail, w_cum, chosen_idx, Tm))
    # Exit 0 if harness loop completed cleanly (individual solver FAILED runs preserved and reported)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
