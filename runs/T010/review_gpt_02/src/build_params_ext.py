"""T010 a014 deterministic generator of params/params_ext.json.

Adds (1) grid G4 = 0.01/256 with the same 640/8 limit scaling family as G1-G3
(equals T009 g4 limits), and (2) four non-contacting control cases on TET(0.062)
(q=1.24 > 1.2 cohesion cutoff): Q4_S0F, Q4_S1F, Q4_D0F, Q4_D1F.
Does not modify params4p.json.
"""
import sys
sys.dont_write_bytecode = True

import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MAT_S = [0.5, 0.8, 1.2, 1.0]
MAT_D = [0.5, 0.5, 0.6, 2.0]


def tet(edge):
    s = edge / (2.0 * math.sqrt(2.0))
    return (s * np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]],
                         float)).tolist()


def u_const(v):
    return dict(type="const", value=v)


def case(cid, c, u_spec, x, T=0.005):
    return dict(case_id=cid, T=T, t0=0.0, c=c, gamma=[1.0, 1.0, 1.0, 1.0],
                initial_state=dict(x=x, v=[[0.0, 0.0, 0.0]] * 4,
                                   w=[[0.0, 0.0, 0.0]] * 4, z=[0.0, 0.0, 0.0, 0.0]),
                u_spec=u_spec, u_kinks=[], dissipation_enabled=True,
                pair_order="fwd")


def main():
    base = json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))
    k4 = 0.01 / 256.0
    grid4 = dict(grid=4, k_max=k4, n_nominal_cells=128,
                 lim_omega=640.0 * k4, lim_lambda=640.0 * k4,
                 lim_rel_motion=8.0 * k4)
    xF = tet(0.062)
    cases = dict(
        Q4_S0F=case("Q4_S0F_noncontact_static", [MAT_S] * 4, u_const(0.0), xF),
        Q4_S1F=case("Q4_S1F_noncontact_drive", [MAT_S] * 4, u_const(0.15), xF),
        Q4_D0F=case("Q4_D0F_noncontact_hetero_static", [MAT_S, MAT_S, MAT_D, MAT_D],
                    u_const(0.0), xF),
        Q4_D1F=case("Q4_D1F_noncontact_hetero_drive", [MAT_S, MAT_S, MAT_D, MAT_D],
                    u_const(0.15), xF))
    out = dict(task="T010", attempt="a014", part="Stage 2 extension: G4 + Q4F controls",
               physics=base["physics"], solver=base["solver"],
               common_solver=base["common_solver"], materials=base["materials"],
               grid4=grid4, casesF=cases,
               note="TET(0.062): q=0.062/0.05=1.24 > 1.2 cohesion cutoff at z=0; "
                    "no pair enters the interaction range over 5 ms under u=0/0.15.")
    p = ROOT / "params" / "params_ext.json"
    p.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="ascii")
    print("PARAMS_EXT_WRITTEN", p, "cases", len(cases), "k4", k4)


if __name__ == "__main__":
    main()
