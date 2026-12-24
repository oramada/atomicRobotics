"""T009 a012 Part 10 regression runner: candidate T009-C (engine3_fric.py with
lim_friction = 1.0) on pre-registered non-tuning scenarios, plus baseline
scheme-C runs for the new R1 case. Original scheme-C baselines for exp1_enter,
exp2, exp4, exp6 at the same grids are read-only T008 a005 outputs.

Each run is wrapped in try/except; a failed run is recorded with status
EXCEPTION and the harness continues. Nothing is modified after completion.
"""
import sys
sys.dont_write_bytecode = True

import json
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from common_t008 import write_csv_x  # noqa: E402
import engine3_c as eng  # noqa: E402
import engine3_fric as engf  # noqa: E402


FIELDS = ["run_id", "engine", "case_id", "grid", "lim_friction", "k_cell", "status",
          "failure_reason", "n_substeps", "n_splits", "n_solve_calls",
          "n_newton_iters_all", "sum_newton_iters", "n_newton_fail",
          "n_pre_rejects", "n_post_rejects", "n_friction_pre", "n_friction_post",
          "n_friction_splits", "n_screen_splits", "max_nf_depth", "max_ev_depth",
          "max_scr_depth", "min_accepted_k", "max_newton_scaled_resid",
          "max_k_omega", "max_k_lambda", "max_k_friction", "max_fr_rate_stage",
          "wall_time_s", "process_time_s", "contact_exits", "cutoff_exits",
          "initial_E", "final_E", "delta_E", "ledger_identity_gap",
          "max_abs_R_disc_sub", "max_norm_P_drift", "max_norm_L_drift",
          "min_d_nodes", "z_abs_max", "max_speed", "max_spin",
          "n_steps_ge2_contact", "n_steps_all3_contact", "n_steps_any_friction"]


def main():
    params = json.loads((ROOT / "params" / "regress_params.json").read_text(encoding="ascii"))
    pr = dict(physics=params["physics"], solver=params["solver"],
              common_solver=params["common_solver"])
    grids = {int(g["grid"]): g for g in params["grids"]}
    rows = []
    for spec in params["runs"]:
        g = grids[int(spec["grid"])]
        lims = dict(lim_omega=float(g["lim_omega"]), lim_lambda=float(g["lim_lambda"]),
                    lim_rel_motion=float(g["lim_rel_motion"]))
        lf = float(spec.get("lim_friction", 0.0))
        if lf > 0.0:
            lims["lim_friction"] = lf
        case = params["cases"][spec["case_id"]]
        try:
            if spec["engine"] == "fric":
                s = engf.run_trajectory_c(spec["run_id"], int(spec["grid"]), float(g["k_max"]),
                                          lims, case, pr,
                                          label="T009-C regression lim %.2f" % lf)
            else:
                s = eng.run_trajectory_c(spec["run_id"], int(spec["grid"]), float(g["k_max"]),
                                         lims, case, pr, label="T009 baseline regression")
            st = s["stats"]
            row = dict(run_id=spec["run_id"], engine=spec["engine"], case_id=spec["case_id"],
                       grid=int(spec["grid"]), lim_friction=lf, k_cell=float(s["k_cell"]),
                       status=s["status"], failure_reason=s["failure_reason"],
                       n_substeps=int(s["n_substeps"]), n_splits=int(s["n_splits"]),
                       n_solve_calls=int(st["n_solve_calls"]),
                       n_newton_iters_all=int(st["n_newton_iters_all_calls"]),
                       sum_newton_iters=int(s["sum_newton_iters"]),
                       n_newton_fail=int(st["n_newton_fail_candidates"]),
                       n_pre_rejects=int(st["n_pre_screen_rejects"]),
                       n_post_rejects=int(st["n_post_screen_rejects"]),
                       n_friction_pre=int(st.get("n_friction_pre_rejects", 0)),
                       n_friction_post=int(st.get("n_friction_post_rejects", 0)),
                       n_friction_splits=int(st.get("n_friction_splits", 0)),
                       n_screen_splits=int(st["n_screen_splits"]),
                       max_nf_depth=int(st["max_nf_depth_attempted"]),
                       max_ev_depth=int(st["max_ev_depth_attempted"]),
                       max_scr_depth=int(st["max_scr_depth_attempted"]),
                       min_accepted_k=float(st["min_accepted_k"]),
                       max_newton_scaled_resid=float(s["max_newton_scaled_resid"]),
                       max_k_omega=max(float(s["max_k_omega"]), float(s["max_k_omega_post"])),
                       max_k_lambda=max(float(s["max_k_lambda"]), float(s["max_k_lambda_post"])),
                       max_k_friction=float(s.get("max_k_friction", 0.0)),
                       max_fr_rate_stage=float(s.get("max_fr_rate_stage", 0.0)),
                       wall_time_s=float(s["wall_time_s"]),
                       process_time_s=float(s["process_time_s"]),
                       contact_exits=int(s["event_counts"]["contact_exits"]),
                       cutoff_exits=int(s["event_counts"]["cutoff_exits"]),
                       initial_E=float(s["initial_E"]), final_E=float(s["final_E"]),
                       delta_E=float(s["delta_E_endpoints"]),
                       ledger_identity_gap=float(s["ledger_identity_gap"]),
                       max_abs_R_disc_sub=float(s["max_abs_R_disc_sub"]),
                       max_norm_P_drift=float(s["max_norm_P_drift_from_init"]),
                       max_norm_L_drift=float(s["max_norm_L_drift_from_init"]),
                       min_d_nodes=float(s["min_d_nodes"]), z_abs_max=float(s["z_abs_max"]),
                       max_speed=float(s["max_speed"]), max_spin=float(s["max_spin"]),
                       n_steps_ge2_contact=int(s["n_steps_ge2_contact"]),
                       n_steps_all3_contact=int(s["n_steps_all3_contact"]),
                       n_steps_any_friction=int(s["n_steps_any_friction"]))
            print("ROW %-18s %-4s %s sub %6d solve %6d wall %7.2f maxkfr %.4f newt %.2e" % (
                spec["run_id"], spec["engine"], s["status"], row["n_substeps"],
                row["n_solve_calls"], row["wall_time_s"], row["max_k_friction"],
                row["max_newton_scaled_resid"]), flush=True)
        except Exception as exc:
            row = dict(run_id=spec["run_id"], engine=spec["engine"], case_id=spec["case_id"],
                       grid=int(spec["grid"]), lim_friction=lf, k_cell=float(g["k_max"]),
                       status="EXCEPTION", failure_reason=repr(exc)[:300])
            print("EXC", spec["run_id"], repr(exc), flush=True)
        rows.append(row)
    write_csv_x("data/regress_run_index.csv", FIELDS, rows)
    print("REGRESS_HARNESS_DONE rows", len(rows), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
