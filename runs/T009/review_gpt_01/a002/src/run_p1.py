"""T009 Part 1 runner: reproduce exp5 g3/g4 and run g5-g7 with frozen scheme C.

Uses unchanged T008 engine3_c.py / physics3.py / common_t008.py. Grids and all local
limits halve together exactly as preregistered in params/p1_params.json.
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
    params = json.loads((ROOT / "params" / "p1_params.json").read_text(encoding="ascii"))
    pr = dict(physics=params["physics"], solver=params["solver"],
              common_solver=params["common_solver"])
    case = params["case"]
    rows = []
    t_all0 = time.perf_counter()
    stop_reason = None
    for grid in params["grids"]:
        g = int(grid["grid"])
        k = float(grid["k_max"])
        lims = dict(lim_omega=float(grid["lim_omega"]),
                    lim_lambda=float(grid["lim_lambda"]),
                    lim_rel_motion=float(grid["lim_rel_motion"]))
        run_id = "p1_exp5_g%d" % g
        print("START", run_id, "k", k, flush=True)
        s = eng.run_trajectory_c(
            run_id, g, k, lims, case, pr,
            label="T009 Part1 high-precision exp5 grid %d (scheme C unchanged)" % g)
        st = s["stats"]
        ev = s["event_counts"]
        row = dict(
            run_id=run_id, grid=g, k_cell=k, lim_omega=lims["lim_omega"],
            lim_lambda=lims["lim_lambda"], lim_rel_motion=lims["lim_rel_motion"],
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
            min_d_nodes=s["min_d_nodes"], z_abs_max=s["z_abs_max"],
            contact_entries=ev["contact_entries"], contact_exits=ev["contact_exits"],
            cutoff_entries=ev["cutoff_entries"], cutoff_exits=ev["cutoff_exits"],
            wall_time_s=s["wall_time_s"], process_time_s=s["process_time_s"])
        rows.append(row)
        print("DONE", run_id, s["status"], "cells", s["n_cells_completed"],
              "substeps", s["n_substeps"], "splits", s["n_splits"],
              "wall", round(s["wall_time_s"], 3), flush=True)
        if s["status"] != "COMPLETED":
            stop_reason = "run_failed:%s:%s" % (run_id, s["failure_reason"])
            break
    fields = ["run_id", "grid", "k_cell", "lim_omega", "lim_lambda", "lim_rel_motion",
              "status", "failure_reason", "n_cells_planned", "n_cells_completed",
              "n_substeps", "n_splits", "n_solve_calls", "n_newton_fail_candidates",
              "n_pre_screen_rejects", "n_post_screen_rejects", "n_screen_splits",
              "max_nf_depth_attempted", "max_nf_depth_accepted", "min_accepted_k",
              "max_newton_scaled_resid", "max_k_omega", "max_k_lambda",
              "max_k_omega_post", "max_k_lambda_post", "ledger_identity_gap",
              "total_abs_work", "min_d_nodes", "z_abs_max", "contact_entries",
              "contact_exits", "cutoff_entries", "cutoff_exits", "wall_time_s",
              "process_time_s"]
    write_csv_x("data/run_index_p1.csv", fields, rows)
    comp = sum(1 for r in rows if r["status"] == "COMPLETED")
    write_json_x("data/p1_harness_summary.json", dict(
        task="T009", attempt="a002", part="Part1", total_wall_s=time.perf_counter() - t_all0,
        n_runs=len(rows), n_completed=comp, n_failed=len(rows) - comp,
        stop_reason=stop_reason, pre_registered_grids=5,
        completed_grids=[r["grid"] for r in rows if r["status"] == "COMPLETED"]))
    print("P1_HARNESS_DONE runs=%d completed=%d stop=%s" % (len(rows), comp, stop_reason),
          flush=True)
    return 0 if comp == 5 else 1


if __name__ == "__main__":
    raise SystemExit(main())
