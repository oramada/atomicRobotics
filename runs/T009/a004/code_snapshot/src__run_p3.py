"""T009 a004 Part 3 runner: diagnostic control cases on grids 3-7 with frozen scheme C.

Uses byte-identical T008 engine3_c.py / physics3.py / common_t008.py. Each control
overrides only its declared factor; grids and all local limits halve together.
"""
import sys
sys.dont_write_bytecode = True

import hashlib
import json
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from common_t008 import write_csv_x, write_json_x  # noqa: E402
import engine3_c as eng  # noqa: E402


def sha256_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def verify_frozen():
    ch = json.loads((ROOT / "data" / "code_hashes.json").read_text(encoding="ascii"))
    files = ch["files_sha256"]
    bad = []
    for rel, want in files.items():
        p = ROOT / rel
        if not p.is_file():
            bad.append((rel, "missing"))
            continue
        got = sha256_file(p)
        if got != want:
            bad.append((rel, got))
    if bad:
        raise RuntimeError("frozen hash mismatch: " + repr(bad))
    return len(files)


def main():
    n_ok = verify_frozen()
    print("FROZEN_HASHES_OK", n_ok, flush=True)
    params = json.loads((ROOT / "params" / "p3_params.json").read_text(encoding="ascii"))
    grids = params["grids"]
    controls = params["controls"]
    order = [n for n in params["control_order"] if controls[n]["diagnostic_control"]]
    rows = []
    t_all0 = time.perf_counter()
    failed_groups = []

    def one_run(name, grid):
        g = int(grid["grid"])
        k = float(grid["k_max"])
        lims = dict(lim_omega=float(grid["lim_omega"]),
                    lim_lambda=float(grid["lim_lambda"]),
                    lim_rel_motion=float(grid["lim_rel_motion"]))
        ctrl = controls[name]
        pr = dict(physics=ctrl["physics"], solver=params["solver"],
                  common_solver=params["common_solver"])
        run_id = "p3_%s_g%d" % (name, g)
        print("START", run_id, "k", k, flush=True)
        s = eng.run_trajectory_c(
            run_id, g, k, lims, ctrl["case"], pr,
            label="T009 Part3 control %s grid %d (scheme C unchanged)" % (name, g))
        st = s["stats"]
        ev = s["event_counts"]
        row = dict(
            control=name, run_id=run_id, grid=g, k_cell=k,
            lim_omega=lims["lim_omega"], lim_lambda=lims["lim_lambda"],
            lim_rel_motion=lims["lim_rel_motion"],
            status=s["status"], failure_reason=s["failure_reason"],
            n_cells_planned=s["n_cells_planned"], n_cells_completed=s["n_cells_completed"],
            n_substeps=s["n_substeps"], n_splits=s["n_splits"],
            n_solve_calls=st["n_solve_calls"],
            n_newton_fail_candidates=st["n_newton_fail_candidates"],
            n_pre_screen_rejects=st["n_pre_screen_rejects"],
            n_post_screen_rejects=st["n_post_screen_rejects"],
            n_screen_splits=st["n_screen_splits"],
            max_nf_depth_attempted=st["max_nf_depth_attempted"],
            max_nf_depth_accepted=st["max_nf_depth_accepted"],
            min_accepted_k=st["min_accepted_k"],
            max_newton_scaled_resid=s["max_newton_scaled_resid"],
            max_k_omega=s["max_k_omega"], max_k_lambda=s["max_k_lambda"],
            max_k_omega_post=s["max_k_omega_post"], max_k_lambda_post=s["max_k_lambda_post"],
            ledger_identity_gap=s["ledger_identity_gap"],
            total_abs_work=s["total_abs_work"],
            D_contact_n=sum(float(v.get("D_cn", 0.0))
                            for v in s["pair_totals"].values()),
            D_contact_t_sum=sum(float(v.get("D_ct", 0.0))
                                for v in s["pair_totals"].values()),
            min_d_nodes=s["min_d_nodes"], z_abs_max=s["z_abs_max"],
            contact_entries=ev["contact_entries"], contact_exits=ev["contact_exits"],
            cutoff_entries=ev["cutoff_entries"], cutoff_exits=ev["cutoff_exits"],
            wall_time_s=s["wall_time_s"], process_time_s=s["process_time_s"])
        rows.append(row)
        print("DONE", run_id, s["status"], "cells", s["n_cells_completed"],
              "substeps", s["n_substeps"], "splits", s["n_splits"],
              "wall", round(s["wall_time_s"], 3), flush=True)
        return row

    for name in order:
        for grid in grids:
            try:
                row = one_run(name, grid)
            except Exception as exc:  # recorded as failure, stop this group's finer grids
                print("EXC", name, grid["grid"], repr(exc), flush=True)
                rows.append(dict(control=name, run_id="p3_%s_g%d" % (name, grid["grid"]),
                                 grid=grid["grid"], status="EXCEPTION",
                                 failure_reason=repr(exc)))
                failed_groups.append(name)
                break
            if row["status"] != "COMPLETED":
                failed_groups.append(name)
                break

    fields = ["control", "run_id", "grid", "k_cell", "lim_omega", "lim_lambda",
              "lim_rel_motion", "status", "failure_reason", "n_cells_planned",
              "n_cells_completed", "n_substeps", "n_splits", "n_solve_calls",
              "n_newton_fail_candidates", "n_pre_screen_rejects", "n_post_screen_rejects",
              "n_screen_splits", "max_nf_depth_attempted", "max_nf_depth_accepted",
              "min_accepted_k", "max_newton_scaled_resid", "max_k_omega", "max_k_lambda",
              "max_k_omega_post", "max_k_lambda_post", "ledger_identity_gap",
              "total_abs_work", "D_contact_n", "D_contact_t_sum", "min_d_nodes",
              "z_abs_max", "contact_entries", "contact_exits", "cutoff_entries",
              "cutoff_exits", "wall_time_s", "process_time_s"]
    write_csv_x("data/run_index_p3.csv", fields, rows)
    comp = sum(1 for r in rows if r.get("status") == "COMPLETED")
    write_json_x("data/p3_harness_summary.json", dict(
        task="T009", attempt="a004", part="Part3", total_wall_s=time.perf_counter() - t_all0,
        n_runs=len(rows), n_completed=comp, n_failed=len(rows) - comp,
        failed_groups=failed_groups, planned_runs=len(order) * len(grids),
        controls=order))
    print("P3_HARNESS_DONE runs=%d completed=%d failed_groups=%s" % (
        len(rows), comp, failed_groups), flush=True)
    return 0 if comp == len(order) * len(grids) else 1


if __name__ == "__main__":
    raise SystemExit(main())
