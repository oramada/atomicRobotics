"""Run all 38 pre-registered T008 Layer 2 three-particle trajectories sequentially."""
import sys
sys.dont_write_bytecode = True

import hashlib
import json
from pathlib import Path

from common_t008 import attempt_root, load_json, write_csv_x, write_json_x, sha256_file
import engine3_c as eng


def verify_frozen_integrity(root):
    ch = json.loads((root / "data" / "code_hashes.json").read_text(encoding="ascii"))
    for rel, exp in ch["files_sha256"].items():
        got = sha256_file(root / rel)
        if got != exp:
            raise RuntimeError("frozen hash mismatch %s: %s != %s" % (rel, got, exp))
    for p in sorted((root / "src").glob("*.py")):
        if p.name == "run_layer2.py" or p.name == "analyze_layer2.py":
            continue
        snap = root / "code_snapshot" / p.name
        if not snap.is_file() or snap.read_bytes() != p.read_bytes():
            raise RuntimeError("code_snapshot mismatch " + p.name)
    return ch


def main():
    root = attempt_root()
    verify_frozen_integrity(root)
    params = load_json("params/experiment_params.json")
    pr = dict(physics=params["physics"], solver=params["solver"],
              common_solver=params["common_solver"])
    grids = {g["grid"]: g for g in params["grids"]}
    cases = params["cases"]
    index_rows = []
    failures = []
    for order, rp in enumerate(params["run_plan"], start=1):
        run_id = rp["run_id"]
        cid = rp["case_id"]
        g = int(rp["grid"])
        grid = grids[g]
        lims = dict(lim_omega=float(grid["lim_omega"]), lim_lambda=float(grid["lim_lambda"]),
                    lim_rel_motion=float(grid["lim_rel_motion"]))
        print("START %02d/%02d %s case=%s grid=%d k=%g" % (
            order, len(params["run_plan"]), run_id, cid, g, grid["k_max"]), flush=True)
        s = eng.run_trajectory_c(run_id, g, grid["k_max"], lims, cases[cid], pr,
                                 label=params["label"])
        print("DONE  %02d %s status=%s cells=%d/%d sub=%d splits=%d wall=%.3fs" % (
            order, run_id, s["status"], s["n_cells_completed"], s["n_cells_planned"],
            s["n_substeps"], s["n_splits"], s["wall_time_s"]), flush=True)
        st = s["stats"]
        index_rows.append(dict(
            run_order=order, run_id=run_id, case_id=cid, grid=g, group=rp["group"],
            k_cell=float(grid["k_max"]), status=s["status"],
            failure_reason=s["failure_reason"] or "",
            n_cells_completed=s["n_cells_completed"], n_cells_planned=s["n_cells_planned"],
            t_reached=s["t_reached"], n_substeps=s["n_substeps"], n_splits=s["n_splits"],
            n_solve_calls=st["n_solve_calls"],
            n_newton_fail_candidates=st["n_newton_fail_candidates"],
            n_newton_bisect_splits=st["n_newton_bisect_splits"],
            max_nf_depth_attempted=st["max_nf_depth_attempted"],
            max_nf_depth_accepted=st["max_nf_depth_accepted"],
            max_ev_depth_used=st["max_ev_depth_used"],
            max_scr_depth_attempted=st["max_scr_depth_attempted"],
            wall_time_s=s["wall_time_s"], process_time_s=s["process_time_s"]))
        if s["status"] != "COMPLETED":
            failures.append(dict(run_id=run_id, failure_reason=s["failure_reason"],
                                 failure_detail=s["failure_detail"]))
    write_csv_x("data/run_index.csv", list(index_rows[0].keys()), index_rows)
    write_json_x("data/run_harness_summary.json", dict(
        label=params["label"], n_runs=len(index_rows), failures=failures,
        n_completed=sum(1 for r in index_rows if r["status"] == "COMPLETED")))
    print("ALL RUNS EXECUTED: %d completed, %d failed" % (
        sum(1 for r in index_rows if r["status"] == "COMPLETED"), len(failures)), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
