"""T009 a009 Part 5 runner: T009-B (early-window local refinement) and T009-C
(friction/rotation-aware adaptive control) on exp5, plus T009-A baseline from a002.

T009-B is composed of two ordinary scheme-C runs:
  segment 1: [0, t_win] with grid-7 step and limits (same controller as T009-A g7),
  segment 2: [t_win, T] with base grid step and limits, starting from exact final state.
No solver equations are modified for B.
T009-C uses engine3_fric.py: byte-identical scheme C plus the pre-registered additional
local screen k*Lambda_f <= 1.0 evaluated at pre-screen and post-screen. Rejected
candidates never update state or energy.
"""
import sys
sys.dont_write_bytecode = True

import csv
import hashlib
import json
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[4]
A002 = REPO / "runs" / "T009" / "a002"
sys.path.insert(0, str(ROOT / "src"))

from common_t008 import write_csv_x, write_json_x  # noqa: E402
import engine3_c as eng  # noqa: E402
import engine3_fric as engf  # noqa: E402


def sha256_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def verify_frozen():
    ch = json.loads((ROOT / "data" / "code_hashes.json").read_text(encoding="ascii"))
    bad = []
    for rel, want in ch["files_sha256"].items():
        p = ROOT / rel
        if not p.is_file():
            bad.append((rel, "missing"))
        elif sha256_file(p) != want:
            bad.append((rel, sha256_file(p)))
    if bad:
        raise RuntimeError("frozen hash mismatch: %r" % (bad,))
    return len(ch["files_sha256"])


def merge_csvs(part_files, out_path, skip_duplicate_first_row_times):
    """Concatenate CSV files with identical headers, dropping duplicate boundary rows."""
    header = None
    rows = []
    for p, skip_t in zip(part_files, skip_duplicate_first_row_times):
        with open(p, "r", encoding="ascii", newline="") as fh:
            rd = list(csv.reader(fh))
        if header is None:
            header = rd[0]
        elif rd[0] != header:
            raise RuntimeError("header mismatch in merge: " + str(p))
        body = rd[1:]
        if skip_t is not None:
            body = [r for r in body if abs(float(r[header.index("t")]) - skip_t) > 1e-12]
        # drop trajectory duplicate substep boundary rows by time when requested
        rows.extend(body)
    with open(out_path, "x", encoding="ascii", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)
    return len(rows)


def main():
    n_ok = verify_frozen()
    print("FROZEN_HASHES_OK", n_ok, flush=True)
    params5 = json.loads((ROOT / "params" / "part5_params.json").read_text(encoding="ascii"))
    pj = json.loads((A002 / "params" / "p1_params.json").read_text(encoding="ascii"))
    case = pj["case"]
    pr = dict(physics=pj["physics"], solver=pj["solver"],
              common_solver=pj["common_solver"])
    grids = {int(g["grid"]): g for g in pj["grids"]}
    t_win = float(params5["B"]["t_win_s"])
    rows = []

    def meta_row(strategy, run_id, grid, role, lims, s, extra=None):
        st = s["stats"]
        ev = s["event_counts"]
        row = dict(strategy=strategy, run_id=run_id, grid=grid, role=role,
                   k_cell=float(s["k_cell"]), lim_omega=lims["lim_omega"],
                   lim_lambda=lims["lim_lambda"], lim_rel_motion=lims["lim_rel_motion"],
                   lim_friction=lims.get("lim_friction", 0.0),
                   status=s["status"], failure_reason=s["failure_reason"],
                   n_substeps=s["n_substeps"], n_splits=s["n_splits"],
                   n_solve_calls=st["n_solve_calls"],
                   n_newton_iters_all=st["n_newton_iters_all_calls"],
                   n_newton_iters_acc=st["n_newton_iters_accepted"],
                   n_newton_fail=st["n_newton_fail_candidates"],
                   n_pre_rejects=st["n_pre_screen_rejects"],
                   n_post_rejects=st["n_post_screen_rejects"],
                   n_friction_pre=st.get("n_friction_pre_rejects", 0),
                   n_friction_post=st.get("n_friction_post_rejects", 0),
                   n_friction_splits=st.get("n_friction_splits", 0),
                   n_screen_splits=st["n_screen_splits"],
                   max_nf_depth=st["max_nf_depth_attempted"],
                   max_ev_depth=st["max_ev_depth_attempted"],
                   max_scr_depth=st["max_scr_depth_attempted"],
                   min_accepted_k=st["min_accepted_k"],
                   max_newton_scaled_resid=s["max_newton_scaled_resid"],
                   max_k_omega=max(s["max_k_omega"], s["max_k_omega_post"]),
                   max_k_lambda=max(s["max_k_lambda"], s["max_k_lambda_post"]),
                   max_k_friction=s.get("max_k_friction", 0.0),
                   max_fr_rate_stage=s.get("max_fr_rate_stage", 0.0),
                   ledger_identity_gap=s["ledger_identity_gap"],
                   min_d_nodes=s["min_d_nodes"], z_abs_max=s["z_abs_max"],
                   contact_exits=ev["contact_exits"], cutoff_exits=ev["cutoff_exits"],
                   wall_time_s=s["wall_time_s"], process_time_s=s["process_time_s"])
        if extra:
            row.update(extra)
        rows.append(row)
        print("ROW", strategy, run_id, s["status"], "sub", s["n_substeps"],
              "solve", st["n_solve_calls"], "wall", round(s["wall_time_s"], 2), flush=True)
        return row

    # ---------------- T009-B ----------------
    seg1_id = "b_win_g7"
    case1 = json.loads(json.dumps(case))
    case1["case_id"] = "exp5_b_window"
    case1["T"] = t_win
    lims7 = dict(lim_omega=float(grids[7]["lim_omega"]),
                 lim_lambda=float(grids[7]["lim_lambda"]),
                 lim_rel_motion=float(grids[7]["lim_rel_motion"]))
    k7 = float(grids[7]["k_max"])
    t0 = time.perf_counter()
    s1 = eng.run_trajectory_c(seg1_id, 7, k7, lims7, case1, pr,
                              label="T009-B window segment grid7 step (scheme C)")
    meta_row("T009-B", seg1_id, 7, "shared_window_segment", lims7, s1)
    if s1["status"] != "COMPLETED":
        raise RuntimeError("B window segment failed: " + str(s1["failure_reason"]))
    twin = float(params5["B"]["t_win_s"])
    for base in (3, 4):
        g = grids[base]
        k = float(g["k_max"])
        lims = dict(lim_omega=float(g["lim_omega"]), lim_lambda=float(g["lim_lambda"]),
                    lim_rel_motion=float(g["lim_rel_motion"]))
        case2 = json.loads(json.dumps(case))
        case2["case_id"] = "exp5_b_base_g%d" % base
        case2["T"] = float(case["T"])
        case2["t0"] = twin
        case2["initial_state"] = s1["final_state"]
        rid = "b_g%d_rest" % base
        s2 = eng.run_trajectory_c(rid, base, k, lims, case2, pr,
                                  label="T009-B remainder base grid %d (scheme C)" % base)
        meta_row("T009-B", rid, base, "base_remainder_g%d" % base, lims, s2)
        if s2["status"] != "COMPLETED":
            raise RuntimeError("B base %d remainder failed: %s" % (base, s2["failure_reason"]))
        # combined outputs
        runs = ROOT / "data" / "runs"
        n_nom = merge_csvs(
            [str(runs / (seg1_id + "_nominal_states.csv")),
             str(runs / (rid + "_nominal_states.csv"))],
            str(runs / ("b_g%d_combined_nominal_states.csv" % base)), [None, twin])
        n_tr = merge_csvs(
            [str(runs / (seg1_id + "_trajectory.csv")),
             str(runs / (rid + "_trajectory.csv"))],
            str(runs / ("b_g%d_combined_trajectory.csv" % base)), [None, None])
        # duplicate boundary state rows in trajectory (t_end of last seg1 == t_end? no t only per step)
        meta_row("T009-B", "b_g%d_combined" % base, base, "combined",
                 lims, s2, extra=dict(n_substeps=int(s1["n_substeps"] + s2["n_substeps"]),
                                      wall_time_s=float(s1["wall_time_s"] + s2["wall_time_s"]),
                                      process_time_s=float(s1["process_time_s"] + s2["process_time_s"]),
                                      combined_nominal_rows=n_nom,
                                      combined_trajectory_rows=n_tr,
                                      energy_boundary_jump=float(
                                          s2["initial_E"] - s1["final_E"])))
        # remove the extra synthetic combined row's stats? keep; analysis uses combined files
    # ---------------- T009-C ----------------
    cf = float(params5["C"]["lim_friction"])
    for base in (3, 4):
        g = grids[base]
        k = float(g["k_max"])
        lims = dict(lim_omega=float(g["lim_omega"]), lim_lambda=float(g["lim_lambda"]),
                    lim_rel_motion=float(g["lim_rel_motion"]), lim_friction=cf)
        rid = "c_g%d" % base
        try:
            sc = engf.run_trajectory_c(rid, base, k, lims, case, pr,
                                       label="T009-C friction/spin adaptive base g%d lim %.2f" % (base, cf))
        except Exception as exc:  # recorded as failure evidence, never hides a completed run
            print("C_EXCEPTION", rid, repr(exc), flush=True)
            sc = None
        if sc is None:
            rows.append(dict(strategy="T009-C", run_id=rid, grid=base, role="adaptive",
                             k_cell=k, lim_omega=lims["lim_omega"],
                             lim_lambda=lims["lim_lambda"],
                             lim_rel_motion=lims["lim_rel_motion"],
                             lim_friction=cf, status="EXCEPTION",
                             failure_reason="python_exception", n_substeps=0, n_splits=0))
        else:
            meta_row("T009-C", rid, base, "adaptive", lims, sc)
            if sc["status"] != "COMPLETED":
                print("C_FAIL", rid, sc["failure_reason"], flush=True)

    fields = ["strategy", "run_id", "grid", "role", "k_cell", "lim_omega", "lim_lambda",
              "lim_rel_motion", "lim_friction", "status", "failure_reason", "n_substeps",
              "n_splits", "n_solve_calls", "n_newton_iters_all", "n_newton_iters_acc",
              "n_newton_fail", "n_pre_rejects", "n_post_rejects", "n_friction_pre",
              "n_friction_post", "n_friction_splits", "n_screen_splits", "max_nf_depth",
              "max_ev_depth", "max_scr_depth", "min_accepted_k", "max_newton_scaled_resid",
              "max_k_omega", "max_k_lambda", "max_k_friction", "max_fr_rate_stage",
              "ledger_identity_gap", "min_d_nodes", "z_abs_max", "contact_exits",
              "cutoff_exits", "wall_time_s", "process_time_s", "combined_nominal_rows",
              "combined_trajectory_rows", "energy_boundary_jump"]
    write_csv_x("data/part5_run_index.csv", fields, rows)
    print("PART5_HARNESS_DONE rows", len(rows), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
