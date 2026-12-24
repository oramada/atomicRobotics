"""Run all 36 pre-registered Scheme A/B/C trajectories sequentially in ONE process.

Specialized two-particle verification; NOT production solver acceptance.
Exit 0 means harness executed all 36 runs and wrote their summaries. Individual
physical pass/fail is stored in each run summary and never hidden.
"""
import sys
sys.dont_write_bytecode = True

import json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common_a003 import (attempt_root, load_a003_params, load_t006_cases_and_pr,
                         load_t006_dg, sha256_file, write_csv_x, write_json_x)
from engine_abc import run_trajectory_scheme


def verify_frozen_integrity(root, a003p):
    pf_path = root / "data" / "preflight_bounds.json"
    if not pf_path.is_file():
        raise RuntimeError("preflight_bounds.json missing: preflight must run and pass first")
    with open(pf_path, "r", encoding="ascii") as fh:
        pf = json.load(fh)
    if not pf.get("all_preflight_pass", False):
        raise RuntimeError("preflight did not pass; refuse to launch trajectories")

    ch_path = root / "data" / "code_hashes.json"
    with open(ch_path, "r", encoding="ascii") as fh:
        ch = json.load(fh)
    for rel, exp in ch["files_sha256"].items():
        got = sha256_file(root / rel)
        if got != exp:
            raise RuntimeError(f"frozen file hash mismatch {rel}: {got} != {exp}")
    for p in sorted((root / "src").glob("*.py")):
        snap = root / "code_snapshot" / p.name
        if not snap.is_file() or snap.read_bytes() != p.read_bytes():
            raise RuntimeError(f"code_snapshot mismatch for {p.name}")
    # Cross-check preflight was produced before trajectory runs and code unchanged
    return True


def main():
    root = attempt_root()
    a003p = load_a003_params()
    verify_frozen_integrity(root, a003p)
    dg = load_t006_dg(a003p)
    cases_j, pr = load_t006_cases_and_pr()
    case_ids = list(a003p["case_ids"])
    run_order = []
    all_core = {}
    index_rows = []
    for scheme in ("A", "B", "C"):
        for cid in case_ids:
            for g in (1, 2, 3):
                run_id = f"{scheme}_{cid}_g{g}"
                run_order.append(run_id)
    pos = 0
    for scheme in ("A", "B", "C"):
        for cid in case_ids:
            case_j = cases_j[cid]
            for g in (1, 2, 3):
                run_id = f"{scheme}_{cid}_g{g}"
                assert run_order[pos] == run_id
                pos += 1
                if scheme in ("A", "B"):
                    k_cell = float(a003p["ab_grids"][cid][g - 1])
                    if abs(k_cell - float(case_j["dt_nom_list"][g - 1])) > 1e-20:
                        raise RuntimeError(f"AB grid differs from T006 dt_nom_list for {cid}")
                    lims = None
                else:
                    cg = a003p["c_grids"][g - 1]
                    k_cell = float(cg["k_max"])
                    lims = dict(lim_omega=float(cg["lim_omega"]), lim_lambda=float(cg["lim_lambda"]),
                                lim_rel_motion=float(cg["lim_rel_motion"]))
                print(f"START {run_id} scheme={scheme} case={cid} g={g} k_cell={k_cell!r}", flush=True)
                core = run_trajectory_scheme(scheme, cid, g, k_cell, lims, case_j, pr, a003p, dg)
                all_core[run_id] = core
                st = core["stats"]
                print(f"DONE {run_id} status={core['status']} sub={core['n_substeps']} "
                      f"cells={core['n_cells_completed']}/{core['n_cells_planned']} "
                      f"nf_fail={st['n_newton_fail_candidates']} nf_rec={st['n_cells_recovered_from_newton_failure']} "
                      f"wall={core['wall_time_s']:.3f}s", flush=True)
                index_rows.append(dict(
                    run_order=pos, run_id=run_id, scheme=scheme, case_id=cid, grid_index=g,
                    k_cell=repr(k_cell), status=core["status"], failure_reason=core["failure_reason"] or "",
                    n_cells_completed=core["n_cells_completed"], n_cells_planned=core["n_cells_planned"],
                    t_reached=repr(core["t_reached"]), n_substeps=core["n_substeps"],
                    n_solve_calls=st["n_solve_calls"], n_newton_fail_candidates=st["n_newton_fail_candidates"],
                    n_newton_bisect_splits=st["n_newton_bisect_splits"],
                    n_cells_recovered_from_newton_failure=st["n_cells_recovered_from_newton_failure"],
                    wall_time_s=repr(core["wall_time_s"]), process_time_s=repr(core["process_time_s"]),
                ))

    write_csv_x("data/run_index_36.csv", list(index_rows[0].keys()), index_rows)
    write_json_x("data/summary_core.json", dict(
        program_label=a003p["label"],
        n_runs=len(run_order), run_order=run_order,
        runs=all_core,
    ))
    print(f"ALL 36 RUNS EXECUTED by harness: {len(all_core)} summaries written.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
