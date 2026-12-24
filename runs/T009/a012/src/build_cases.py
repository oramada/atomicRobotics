"""Build pre-registered regression cases for T009 a012 (Part 10).

Copies unchanged case definitions exp1_enter, exp2_symmetric_squeeze,
exp4_triangle_contraction, exp6_broadcast_drive from read-only T008 a005
experiment_params.json and adds one new pre-frozen asymmetric friction-spin
initial state R1_asym_friction_spin. Adds grid 4 as the exact halving of grid 3
(matching the T009 refinement rule used in Part 1). Writes
params/regress_params.json in the attempt directory.
"""
import sys
sys.dont_write_bytecode = True

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[4]
T008 = REPO / "runs" / "T008" / "a005"


def main():
    src = json.loads((T008 / "params" / "experiment_params.json").read_text(encoding="ascii"))
    physics = src["physics"]
    solver = src["solver"]
    common = src["common_solver"]
    grids = [dict(g) for g in src["grids"]]
    g3 = [g for g in grids if int(g["grid"]) == 3][0]
    grids.append(dict(grid=4, k_max=float(g3["k_max"]) * 0.5,
                      lim_lambda=float(g3["lim_lambda"]) * 0.5,
                      lim_omega=float(g3["lim_omega"]) * 0.5,
                      lim_rel_motion=float(g3["lim_rel_motion"]) * 0.5))
    cases = {
        "exp2_symmetric_squeeze": src["cases"]["exp2_symmetric_squeeze"],
        "exp4_triangle_contraction": src["cases"]["exp4_triangle_contraction"],
        "exp6_broadcast_drive": src["cases"]["exp6_broadcast_drive"],
        "exp1_enter": src["cases"]["exp1_enter"],
    }
    r1 = dict(
        case_id="R1_asym_friction_spin", t0=0.0, T=0.005,
        initial_state=dict(
            x=[[-0.024, 0.002, 0.001], [0.023, -0.004, 0.002], [0.001, 0.040, 0.008]],
            v=[[0.12, -0.04, 0.05], [-0.09, 0.11, -0.02], [0.03, -0.07, 0.13]],
            w=[[1.5, -0.8, 0.4], [-1.1, 1.9, 0.7], [0.6, 0.9, -1.7]],
            z=[0.015, -0.02, 0.03]),
        c=[[0.5, 0.7, 1.1, 0.9], [0.45, 0.6, 0.9, 1.4], [0.55, 0.65, 1.8, 1.0]],
        gamma=[1.0, 0.75, 0.6],
        u_spec={"type": "const", "value": 0.11}, u_kinks=[],
        dissipation_enabled=True, pair_order="fwd")
    cases["R1_asym_friction_spin"] = r1
    runs = [
        dict(run_id="reg_exp2_fric_g3", engine="fric", case_id="exp2_symmetric_squeeze", grid=3, lim_friction=1.0),
        dict(run_id="reg_exp4_fric_g3", engine="fric", case_id="exp4_triangle_contraction", grid=3, lim_friction=1.0),
        dict(run_id="reg_exp6_fric_g2", engine="fric", case_id="exp6_broadcast_drive", grid=2, lim_friction=1.0),
        dict(run_id="reg_exp6_fric_g3", engine="fric", case_id="exp6_broadcast_drive", grid=3, lim_friction=1.0),
        dict(run_id="reg_exp1_fric_g2", engine="fric", case_id="exp1_enter", grid=2, lim_friction=1.0),
        dict(run_id="reg_exp1_fric_g3", engine="fric", case_id="exp1_enter", grid=3, lim_friction=1.0),
        dict(run_id="reg_r1_base_g3", engine="c", case_id="R1_asym_friction_spin", grid=3, lim_friction=0.0),
        dict(run_id="reg_r1_base_g4", engine="c", case_id="R1_asym_friction_spin", grid=4, lim_friction=0.0),
        dict(run_id="reg_r1_fric_g3", engine="fric", case_id="R1_asym_friction_spin", grid=3, lim_friction=1.0),
        dict(run_id="reg_r1_fric_g4", engine="fric", case_id="R1_asym_friction_spin", grid=4, lim_friction=1.0),
    ]
    out = dict(task="T009", attempt="a012", part="Part 10 regression",
               physics=physics, solver=solver, common_solver=common, grids=grids,
               cases=cases, runs=runs,
               source_inputs=dict(
                   t008_experiment_params_sha256=hashlib.sha256(
                       (T008 / "params" / "experiment_params.json").read_bytes()).hexdigest()))
    txt = json.dumps(out, indent=2, ensure_ascii=True, sort_keys=True) + "\n"
    assert txt.isascii()
    path = ROOT / "params" / "regress_params.json"
    with open(path, "x", encoding="ascii", newline="\n") as fh:
        fh.write(txt)
    print("WROTE", path, "sha", hashlib.sha256(txt.encode("ascii")).hexdigest())
    print("RUNS", len(runs))


if __name__ == "__main__":
    raise SystemExit(main())
