"""Deterministic generator of params/params4p.json for T010 a009 (Stage 2)."""
import sys
sys.dont_write_bytecode = True

import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]

MAT_S = [0.5, 0.8, 1.2, 1.0]
MAT_D = [0.5, 0.5, 0.6, 2.0]
PHYS = dict(h=0.025, **{"lambda": 0.12}, rho=8.0, K=20000.0, Gamma=0.25, delta=0.2,
            mu=0.65, epsilon=0.005)
SOLVER = dict(dg_denom_min=1e-28, event_max_depth=10, newton_fd_floor=0.001,
              newton_fd_rel=1e-7, newton_max_iter=25, newton_max_linesearch=12,
              newton_tol=1e-12, newton_v_floor=0.05, newton_w_floor=1.0)
COMMON = dict(newton_extra_bisect_max=16, screen_min_step_denom_power=20)
GRIDS = [
    dict(grid=1, k_max=0.01 / 32.0, n_nominal_cells=16),
    dict(grid=2, k_max=0.01 / 64.0, n_nominal_cells=32),
    dict(grid=3, k_max=0.01 / 128.0, n_nominal_cells=64),
]
for g in GRIDS:
    g["lim_omega"] = 640.0 * g["k_max"]
    g["lim_lambda"] = 640.0 * g["k_max"]
    g["lim_rel_motion"] = 8.0 * g["k_max"]


def tet(edge):
    s = edge / (2.0 * math.sqrt(2.0))
    return (s * np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]],
                         float)).tolist()


def case(case_id, T, c, gamma, x, v, w, z, u_spec, pair_order="fwd"):
    return dict(case_id=case_id, T=T, t0=0.0, c=c, gamma=gamma,
                initial_state=dict(x=x, v=v, w=w, z=z), u_spec=u_spec,
                u_kinks=[], dissipation_enabled=True, pair_order=pair_order)


def u_const(val):
    return dict(type="const", value=val)


def main():
    x1 = tet(0.048)
    x1a = np.array(x1)
    v1 = (-0.12 * x1a / np.linalg.norm(x1a, axis=1)[:, None]).tolist()
    ones4 = [1.0, 1.0, 1.0, 1.0]
    zero_v = [[0.0, 0.0, 0.0]] * 4
    zero_w = [[0.0, 0.0, 0.0]] * 4
    zero_z = [0.0, 0.0, 0.0, 0.0]

    cases = {}
    cases["Q1"] = case("Q1_sym_contraction", 0.005, [MAT_S] * 4, ones4, x1, v1,
                       zero_w, zero_z, u_const(0.0))

    rb = 0.048 / math.sqrt(3.0)
    H = math.sqrt(0.047 ** 2 - rb ** 2)
    base = [[0.0, rb, 0.0],
            [-rb * math.sqrt(3.0) / 2.0, -rb / 2.0, 0.0],
            [rb * math.sqrt(3.0) / 2.0, -rb / 2.0, 0.0]]
    x2 = [[0.0, 0.0, H]] + base
    v2 = [[0.0, 0.0, -0.18]]
    for p in base:
        v2.append([0.06 * (-p[0] / rb), 0.06 * (-p[1] / rb), 0.06])
    cases["Q2"] = case("Q2_apex_squeeze", 0.005, [MAT_S] * 4, ones4, x2, v2,
                       zero_w, zero_z, u_const(0.0))

    cases["Q3"] = case("Q3_same_mat_broadcast", 0.005, [MAT_S] * 4, ones4, x1,
                       zero_v, zero_w, zero_z, u_const(0.15))

    cases["Q4_S0"] = case("Q4_same_mat_nodrive", 0.005, [MAT_S] * 4, ones4, x1,
                          zero_v, zero_w, zero_z, u_const(0.0))
    cases["Q4_S1"] = case("Q4_same_mat_drive", 0.005, [MAT_S] * 4, ones4, x1,
                          zero_v, zero_w, zero_z, u_const(0.15))
    cases["Q4_D0"] = case("Q4_diff_mat_nodrive", 0.005,
                          [MAT_S, MAT_S, MAT_D, MAT_D], ones4, x1, zero_v,
                          zero_w, zero_z, u_const(0.0))
    cases["Q4_D1"] = case("Q4_diff_mat_drive", 0.005,
                          [MAT_S, MAT_S, MAT_D, MAT_D], ones4, x1, zero_v,
                          zero_w, zero_z, u_const(0.15))

    v5 = [[0.12, 0.0, 0.04], [-0.04, 0.06, -0.02], [-0.04, -0.06, -0.01],
          [-0.04, 0.0, -0.01]]
    w5 = [[0.0, 0.0, 8.0], [0.0, 0.0, -2.0], [0.0, 0.0, -2.0], [0.0, 0.0, -2.0]]
    cases["Q5"] = case("Q5_friction_spin", 0.005, [MAT_S] * 4, ones4, x1, v5, w5,
                       zero_z, u_const(0.0))

    # invariance cases at G2 on Q1
    shift = np.array([1.3, -2.1, 0.7])
    cases["Q1_translate"] = case("Q1_translate", 0.005, [MAT_S] * 4, ones4,
                                 (x1a + shift).tolist(), v1, zero_w, zero_z,
                                 u_const(0.0))
    R = np.array([[0.0, 0.0, -1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]])
    x1r = (x1a @ R.T).tolist()
    v1r = (np.array(v1) @ R.T).tolist()
    cases["Q1_rotate"] = case("Q1_rotate", 0.005, [MAT_S] * 4, ones4, x1r, v1r,
                              zero_w, zero_z, u_const(0.0))
    Rm = np.diag([-1.0, 1.0, 1.0])
    x1m = (x1a @ Rm.T).tolist()
    v1m = (np.array(v1) @ Rm.T).tolist()
    z1m = (np.array(zero_w) @ (-Rm).T).tolist()  # det=-1 -> w' = -Rm w = 0 here
    cases["Q1_mirror"] = case("Q1_mirror", 0.005, [MAT_S] * 4, ones4, x1m, v1m,
                              z1m, zero_z, u_const(0.0))
    perm = [3, 2, 1, 0]
    cases["Q1_perm_fwd"] = case("Q1_perm_fwd", 0.005, [MAT_S] * 4, ones4,
                                [x1[p] for p in perm], [v1[p] for p in perm],
                                zero_w, zero_z, u_const(0.0), "fwd")
    cases["Q1_perm_rev"] = case("Q1_perm_rev", 0.005, [MAT_S] * 4, ones4,
                                [x1[p] for p in perm], [v1[p] for p in perm],
                                zero_w, zero_z, u_const(0.0), "rev")

    # cost baseline at G2: first N particles of Q1
    for N in (2, 3):
        cases["COST_N%d" % N] = case("COST_N%d" % N, 0.005, [MAT_S] * N,
                                     [1.0] * N, x1[:N], v1[:N],
                                     [[0.0, 0.0, 0.0]] * N, [0.0] * N, u_const(0.0))

    # three-particle degeneracy: exp5_friction_spin first three + far fourth
    exp5_c = [[0.5, 0.8, 1.2, 1.0], [0.4, 0.5, 0.8, 1.5], [0.6, 0.7, 2.0, 0.9]]
    exp5_x = [[-0.023, 0.0, 0.0], [0.023, 0.0, 0.0], [0.0, 0.04, 0.008]]
    exp5_v = [[0.15, -0.05, 0.1], [-0.1, 0.12, 0.03], [0.02, -0.08, -0.12]]
    exp5_w = [[2.0, -1.0, 0.5], [-1.5, 2.5, 1.0], [0.5, 0.7, -2.0]]
    exp5_z = [0.02, -0.03, 0.04]
    cases["DEG_3P4"] = case("DEG_3P4", 0.005, exp5_c + [MAT_S],
                            [1.0, 0.8, 0.5, 1.0],
                            exp5_x + [[0.0, 0.0, 0.5]],
                            exp5_v + [[0.0, 0.0, 0.0]],
                            exp5_w + [[0.0, 0.0, 0.0]],
                            exp5_z + [0.0], u_const(0.15))
    cases["DEG_3P4"].update(dict(u_kinks=[]))

    sq = dict(
        x=[[0.010, 0.021, -0.012], [0.040, -0.004, 0.014],
           [-0.001, 0.043, 0.017], [0.012, -0.012, -0.039]],
        v=v5,
        w=[[1.1, -0.7, 0.4], [-0.8, 1.3, 0.6], [0.3, -0.4, 1.2], [-0.2, 0.5, -0.9]],
        z=[0.12, -0.08, 0.05, 0.01],
        c=[MAT_S, MAT_S, MAT_S, MAT_D], gamma=ones4, u=0.15)
    sq2 = dict(
        x=[[0.012, 0.018, -0.010], [0.036, -0.006, 0.012],
           [0.002, 0.042, 0.014], [0.000, -0.008, -0.043]],
        v=[[0.10, -0.04, 0.02], [-0.03, 0.07, -0.05], [-0.04, -0.03, 0.06],
           [-0.03, 0.00, -0.03]],
        w=[[0.8, -0.5, 0.3], [-0.4, 0.9, 0.2], [0.2, -0.3, 1.0], [-0.5, 0.2, -0.7]],
        z=[0.10, -0.15, 0.05, 0.20],
        c=[MAT_S, MAT_D, MAT_S, MAT_D], gamma=ones4, u=0.12)

    params = dict(
        task="T010", attempt="a009", part="Stage 2 four-particle pre-registration",
        physics=PHYS, solver=SOLVER, common_solver=COMMON, grids=GRIDS,
        materials=dict(MAT_S=MAT_S, MAT_D=MAT_D),
        cases=cases, static_states=dict(SQ=sq, SQ2=sq2),
        tolerances=dict(x=1e-5, v=1e-3, w=1e-2, z=1e-5),
        seeds=dict(random_states=20261224),
        legacy_param_note="physics/solver copied from T009 a002 p1_params.json; "
                          "grid limits scaled as 640*k_max (omega,lambda) and 8*k_max (rel) "
                          "with G1 k_max=0.01/32 per T010 stage-2 task; G3 equals T009 g3.",
        figure_scale_note="all geometry figures true scale unless labeled")
    out = ROOT / "params" / "params4p.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(params, indent=2, sort_keys=True) + "\n", encoding="ascii")
    print("PARAMS_WRITTEN", out, "cases", len(cases))


if __name__ == "__main__":
    main()
