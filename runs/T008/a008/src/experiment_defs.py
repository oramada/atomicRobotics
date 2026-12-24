"""Deterministic definition of T008 Layer 2 three-particle experiments (parameters only).

Reads read-only T006 cases.json and T008 a003 layer1_params.json and writes
params/experiment_params.json with all explicit initial states, material arrays,
u_spec and grids. No numerical integration happens here.
"""
import sys
sys.dont_write_bytecode = True

import hashlib
import json
import math
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[4]
T006_CASES = REPO / "runs" / "T006" / "a005" / "params" / "cases.json"
A003_PARAMS = REPO / "runs" / "T008" / "a003" / "params" / "layer1_params.json"

PHYSICS = {"h": 0.025, "lambda": 0.12, "rho": 8.0, "K": 20000.0, "Gamma": 0.25,
           "delta": 0.2, "mu": 0.65, "epsilon": 0.005}
SOLVER = {"dg_denom_min": 1e-28, "newton_tol": 1e-12, "newton_max_iter": 25,
          "newton_fd_rel": 1e-7, "newton_fd_floor": 0.001, "newton_max_linesearch": 12,
          "newton_v_floor": 0.05, "newton_w_floor": 1.0, "event_max_depth": 10}
COMMON_SOLVER = {"newton_extra_bisect_max": 16, "screen_min_step_denom_power": 20}
GRIDS = [
    {"grid": 1, "k_max": 0.0003125, "lim_omega": 0.2, "lim_lambda": 0.2,
     "lim_rel_motion": 0.0025},
    {"grid": 2, "k_max": 0.00015625, "lim_omega": 0.1, "lim_lambda": 0.1,
     "lim_rel_motion": 0.00125},
    {"grid": 3, "k_max": 0.000078125, "lim_omega": 0.05, "lim_lambda": 0.05,
     "lim_rel_motion": 0.000625},
]

C_UNIFORM = [0.5, 0.8, 1.5, 2.0]


def make_case(case_id, T, x, v, w, z, c, gamma, u_spec, u_kinks=None,
              dissipation_enabled=True, pair_order="fwd", t0=0.0):
    return dict(case_id=case_id, t0=float(t0), T=float(T),
                initial_state=dict(x=[[float(a) for a in row] for row in x],
                                   v=[[float(a) for a in row] for row in v],
                                   w=[[float(a) for a in row] for row in w],
                                   z=[float(a) for a in z]),
                c=[[float(a) for a in row] for row in c],
                gamma=[float(a) for a in gamma],
                u_spec=u_spec, u_kinks=list(u_kinks or []),
                dissipation_enabled=bool(dissipation_enabled), pair_order=pair_order)


def build():
    cases = {}
    t6 = json.loads(T006_CASES.read_text(encoding="ascii"))["cases"]
    t6_by_id = {c["id"]: c for c in t6}

    # EXP1: two-particle degeneration with distant third particle
    for cid in ("enter", "drive_near"):
        c0 = t6_by_id[cid]
        st = c0["initial_state"]
        x = [list(map(float, st["x"][0])), list(map(float, st["x"][1])),
             [st["x"][1][0] + 0.35, st["x"][1][1] + 0.22, st["x"][1][2] - 0.18]]
        v = [list(map(float, st["v"][0])), list(map(float, st["v"][1])), [0.0, 0.0, 0.0]]
        w = [list(map(float, st["w"][0])), list(map(float, st["w"][1])), [0.0, 0.0, 0.0]]
        z = [float(st["z"][0]), float(st["z"][1]), 0.0]
        c = [list(map(float, row)) for row in c0["c"]] + [list(map(float, c0["c"][0]))]
        gamma = [float(c0["gamma"][0]), float(c0["gamma"][1]), float(c0["gamma"][0])]
        cases["exp1_" + cid] = make_case(
            "exp1_" + cid, float(c0["T"]), x, v, w, z, c, gamma,
            dict(c0["u_spec"]), c0["u_kinks"], bool(c0["dissipation_enabled"]), "fwd", 0.0)

    # EXP2: symmetric collinear squeezing A -> B <- C
    cases["exp2_symmetric_squeeze"] = make_case(
        "exp2_symmetric_squeeze", 0.08,
        [[-0.053, 0.0, 0.0], [0.0, 0.0, 0.0], [0.053, 0.0, 0.0]],
        [[0.15, 0.0, 0.0], [0.0, 0.0, 0.0], [-0.15, 0.0, 0.0]],
        [[0.0, 0.0, 0.0]] * 3, [0.0, 0.0, 0.0],
        [C_UNIFORM] * 3, [1.0, 1.0, 1.0], {"type": "const", "value": 0.0})

    # EXP3: asymmetric sequential collision A -> B then B -> C
    cases["exp3_sequential_collision"] = make_case(
        "exp3_sequential_collision", 0.08,
        [[-0.064, 0.0, 0.0], [0.0, 0.0, 0.0], [0.064, 0.0, 0.0]],
        [[0.4, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
        [[0.0, 0.0, 0.0]] * 3, [0.0, 0.0, 0.0],
        [C_UNIFORM] * 3, [1.0, 1.0, 1.0], {"type": "const", "value": 0.0})

    # EXP4: equilateral triangle synchronous contraction
    L0 = 0.062
    R = L0 / math.sqrt(3.0)
    s3 = math.sqrt(3.0)
    x4 = [[0.0, R, 0.0], [-0.5 * R * s3, -0.5 * R, 0.0], [0.5 * R * s3, -0.5 * R, 0.0]]
    v4 = [[-0.15 * p[0] / R, -0.15 * p[1] / R, 0.0] for p in x4]
    cases["exp4_triangle_contraction"] = make_case(
        "exp4_triangle_contraction", 0.08, x4, v4,
        [[0.0, 0.0, 0.0]] * 3, [0.0, 0.0, 0.0],
        [C_UNIFORM] * 3, [1.0, 1.0, 1.0], {"type": "const", "value": 0.0})

    # EXP5: multi-contact friction and spin (a003 registered multi-contact state)
    l1 = json.loads(A003_PARAMS.read_text(encoding="ascii"))
    st5 = l1["states"]["multi_contact_3d"]
    cases["exp5_friction_spin"] = make_case(
        "exp5_friction_spin", 0.005, st5["x"], st5["v"], st5["w"], st5["z"],
        st5["c"], st5["gamma"], {"type": "const", "value": float(st5["u"])}, [], True)

    # EXP6: heterogeneous common broadcast drive
    cases["exp6_broadcast_drive"] = make_case(
        "exp6_broadcast_drive", 0.2,
        [[-0.05025, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0504, 0.003, 0.0]],
        [[0.0, 0.0, 0.0]] * 3, [[0.0, 0.0, 0.0]] * 3, [0.0, 0.0, 0.0],
        [[0.5, 1.0, 0.5, 1.0], [0.5, 0.5, 2.0, 2.0], [0.5, 0.5, 1.0, 1.0]],
        [1.0, 0.5, 1.0],
        {"type": "ramp_hold", "u_max": 0.6, "slew": 6.0, "t_kink": 0.1}, [0.1], True)

    # EXP7: near-simultaneous contact sensitivity around EXP2 (eps = 1e-8 m)
    eps = 1e-8
    x7 = [[-0.053, 0.0, 0.0], [0.0, 0.0, 0.0], [0.053, 0.0, 0.0]]
    v7 = [[0.15, 0.0, 0.0], [0.0, 0.0, 0.0], [-0.15, 0.0, 0.0]]
    for name, dx0, dx2 in (("exp7_a_in", eps, 0.0),
                           ("exp7_c_in_mirror", 0.0, -eps),
                           ("exp7_a_out", -eps, 0.0)):
        xx = [list(row) for row in x7]
        xx[0][0] += dx0
        xx[2][0] += dx2
        cases[name] = make_case(
            name, 0.04, xx, v7, [[0.0, 0.0, 0.0]] * 3, [0.0, 0.0, 0.0],
            [C_UNIFORM] * 3, [1.0, 1.0, 1.0], {"type": "const", "value": 0.0})

    # EXP8 invariance runs based on EXP5 state, short horizon T_inv=0.0025, grid 1
    base5 = cases["exp5_friction_spin"]
    stb = base5["initial_state"]
    c5 = [list(row) for row in base5["c"]]
    g5 = list(base5["gamma"])
    T_inv = 0.0025
    perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    inv_meta = {"permutations": {}, "T_inv": T_inv}
    for perm in perms:
        tag = "".join(str(v) for v in perm)
        xp = [list(stb["x"][old]) for old in perm]
        vp = [list(stb["v"][old]) for old in perm]
        wp = [list(stb["w"][old]) for old in perm]
        zp = [stb["z"][old] for old in perm]
        cp = [list(c5[old]) for old in perm]
        gp = [g5[old] for old in perm]
        cid = "inv_perm_" + tag
        cases[cid] = make_case(cid, T_inv, xp, vp, wp, zp, cp, gp,
                               {"type": "const", "value": 0.15}, [], True, "fwd")
        inv_meta["permutations"][cid] = list(perm)

    # pair accumulation order reverse (same initial labelling as exp5)
    cases["inv_pair_rev"] = make_case("inv_pair_rev", T_inv, stb["x"], stb["v"], stb["w"],
                                      stb["z"], c5, g5, {"type": "const", "value": 0.15},
                                      [], True, "rev")

    # rigid translation + rotation
    axis = np.array([1.0, 2.0, 3.0])
    axis = axis / np.linalg.norm(axis)
    angle = 0.7
    K = np.array([[0.0, -axis[2], axis[1]], [axis[2], 0.0, -axis[0]], [-axis[1], axis[0], 0.0]])
    Rm = np.eye(3) + math.sin(angle) * K + (1.0 - math.cos(angle)) * (K @ K)
    assert float(np.max(np.abs(Rm.T @ Rm - np.eye(3)))) < 1e-14
    trans = np.array([0.3, -0.7, 1.2])
    x0 = np.array(stb["x"], float)
    v0 = np.array(stb["v"], float)
    w0 = np.array(stb["w"], float)
    xr = (x0 @ Rm.T) + trans
    vr = v0 @ Rm.T
    wr = w0 @ Rm.T
    cases["inv_rigid"] = make_case("inv_rigid", T_inv, xr.tolist(), vr.tolist(), wr.tolist(),
                                   stb["z"], c5, g5, {"type": "const", "value": 0.15}, [], True, "fwd")
    inv_meta["rigid"] = {"rotation_matrix": Rm.tolist(), "translation": trans.tolist()}

    run_plan = []
    formal_cases = ["exp1_enter", "exp1_drive_near", "exp2_symmetric_squeeze",
                    "exp3_sequential_collision", "exp4_triangle_contraction",
                    "exp5_friction_spin", "exp6_broadcast_drive", "exp7_a_in",
                    "exp7_c_in_mirror", "exp7_a_out"]
    for cid in formal_cases:
        for g in (1, 2, 3):
            run_plan.append(dict(run_id="%s_g%d" % (cid, g), case_id=cid, grid=g,
                                 group=("formal_%s" % cid.split("_")[0])))
    inv_cases = ["inv_perm_" + "".join(str(v) for v in perm) for perm in perms] + \
                ["inv_pair_rev", "inv_rigid"]
    for cid in inv_cases:
        run_plan.append(dict(run_id="%s_g1" % cid, case_id=cid, grid=1, group="invariance"))

    params = dict(
        task="T008", attempt="a004",
        label="Layer 2 three-particle scheme-C experiments: 7 experiment classes plus invariance checks",
        physics=PHYSICS, solver=SOLVER, common_solver=COMMON_SOLVER,
        grids=GRIDS, sensitivity_eps=eps, invariance=inv_meta,
        cases=cases, run_plan=run_plan,
        source_inputs=dict(
            t006_cases_sha256=hashlib.sha256(T006_CASES.read_bytes()).hexdigest(),
            a003_layer1_params_sha256=hashlib.sha256(A003_PARAMS.read_bytes()).hexdigest(),
        ),
        n_formal_runs=sum(1 for r in run_plan if r["group"].startswith("formal")),
        n_invariance_runs=sum(1 for r in run_plan if r["group"] == "invariance"),
    )
    return params


def main():
    params = build()
    root = Path(__file__).resolve().parents[1]
    out = root / "params" / "experiment_params.json"
    txt = json.dumps(params, indent=2, ensure_ascii=True, sort_keys=True) + "\n"
    assert txt.isascii()
    with open(out, "x", encoding="ascii", newline="\n") as fh:
        fh.write(txt)
    print("wrote", out)
    print("cases", len(params["cases"]), "formal_runs", params["n_formal_runs"],
          "inv_runs", params["n_invariance_runs"])
    for cid, c in params["cases"].items():
        xs = c["initial_state"]["x"]
        ds = [math.dist(xs[i], xs[j]) for i in range(3) for j in range(i + 1, 3)]
        print(cid, "T", c["T"], "min_pair_d", round(min(ds), 6), "max_pair_d", round(max(ds), 6))


if __name__ == "__main__":
    main()
