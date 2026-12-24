"""T009 a004 Part 3: build frozen diagnostic control cases from exp5.

Pure deterministic builder. Reads the frozen a002 params (read-only), constructs
the F1/F2/S1/S2/C1/P1/F1S1 cases, validates geometry and writes params/p3_params.json.
"""
import sys
sys.dont_write_bytecode = True

import copy
import hashlib
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[4]
A002_PARAMS = REPO / "runs" / "T009" / "a002" / "params" / "p1_params.json"
sys.path.insert(0, str(ROOT / "src"))
import physics3 as ph  # noqa: E402


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pair_qs(x, z, p):
    return {pid: ph.stage_q_pair(x[i], x[j], z[i], z[j], p)
            for (i, j), pid in zip(ph.PAIRS_FWD, ph.PAIR_IDS)}


def kabsch_align(P, Q):
    """Proper rotation R (row-vector convention p @ R) mapping P onto Q."""
    cP = P.mean(axis=0)
    cQ = Q.mean(axis=0)
    H = (P - cP).T @ (Q - cQ)
    U, S, Vt = np.linalg.svd(H)
    R = U @ Vt
    if np.linalg.det(R) < 0.0:
        U2 = U.copy()
        U2[:, -1] *= -1.0
        R = U2 @ Vt
    return R, cP, cQ


def main():
    pj = json.loads(A002_PARAMS.read_text(encoding="ascii"))
    base = pj["case"]
    physics = copy.deepcopy(pj["physics"])
    solver = copy.deepcopy(pj["solver"])
    common = copy.deepcopy(pj["common_solver"])
    p = physics
    x0 = np.asarray(base["initial_state"]["x"], float)
    v0 = np.asarray(base["initial_state"]["v"], float)
    w0 = np.asarray(base["initial_state"]["w"], float)
    z0 = np.asarray(base["initial_state"]["z"], float)
    q_orig = pair_qs(x0, z0, p)

    cases = {}

    def add_case(name, case, description, diagnostic=True, construction=None):
        case = copy.deepcopy(case)
        case["case_id"] = "p3_" + name
        cases[name] = dict(case=case, physics=copy.deepcopy(physics),
                           description=description, diagnostic_control=diagnostic,
                           construction=construction)

    # F0: unchanged exp5, read-only reference from a002 (not rerun here)
    add_case("F0", base, "original exp5_friction_spin (read-only a002 g3-g7)", diagnostic=False)

    # F1: friction coefficient zero
    c1 = copy.deepcopy(cases["F0"]["case"])
    physics_F1 = copy.deepcopy(physics)
    physics_F1["mu"] = 0.0
    cases["F1"] = dict(case=copy.deepcopy(c1), physics=physics_F1,
                       description="F1 diagnostic control: mu=0, all other parameters unchanged",
                       diagnostic_control=True, construction=None)

    # F2: mu at 50 percent
    physics_F2 = copy.deepcopy(physics)
    physics_F2["mu"] = 0.5 * float(physics["mu"])
    cases["F2"] = dict(case=copy.deepcopy(cases["F0"]["case"]), physics=physics_F2,
                       description="F2 diagnostic control: mu=0.5*mu0=0.325, all other parameters unchanged",
                       diagnostic_control=True, construction=None)

    # S1: initial spin zero
    cs1 = copy.deepcopy(cases["F0"]["case"])
    cs1["initial_state"]["w"] = [[0.0, 0.0, 0.0] for _ in range(3)]
    cases["S1"] = dict(case=cs1, physics=copy.deepcopy(physics),
                       description="S1 diagnostic control: initial w=0, all other parameters unchanged",
                       diagnostic_control=True, construction=None)

    # S2: initial spin 50 percent
    cs2 = copy.deepcopy(cases["F0"]["case"])
    cs2["initial_state"]["w"] = (0.5 * w0).tolist()
    cases["S2"] = dict(case=cs2, physics=copy.deepcopy(physics),
                       description="S2 diagnostic control: initial w=0.5*w0, all other parameters unchanged",
                       diagnostic_control=True, construction=None)

    # C1: halve each initial pair compression (1-q), radii and all material params fixed.
    h = p["h"]
    lam = p["lambda"]
    comp_fraction = 0.5
    d_orig = {}
    d_target = {}
    q_target = {}
    for (i, j), pid in zip(ph.PAIRS_FWD, ph.PAIR_IDS):
        d_ij = float(np.linalg.norm(x0[j] - x0[i]))
        s_ij = h * (math.exp(lam * float(z0[i])) + math.exp(lam * float(z0[j])))
        q_ij = d_ij / s_ij
        q_t = 1.0 - comp_fraction * (1.0 - q_ij)
        d_orig[pid] = d_ij
        q_target[pid] = q_t
        d_target[pid] = s_ij * q_t
    d01, d02, d12 = d_target["01"], d_target["02"], d_target["12"]
    # triangle in a canonical frame
    P = np.zeros((3, 3))
    P[0] = [-0.5 * d01, 0.0, 0.0]
    P[1] = [0.5 * d01, 0.0, 0.0]
    u = (d02 ** 2 - d12 ** 2) / (2.0 * d01)
    vv = math.sqrt(max(0.0, d02 ** 2 - (u + 0.5 * d01) ** 2))
    P[2] = [u, vv, 0.0]
    # rigid alignment to original frame (centroid preserved, proper rotation)
    R, cP, cQ = kabsch_align(P, x0)
    x_c1 = (P - cP) @ R + cQ
    q_c1 = pair_qs(x_c1, z0, p)
    err_q = max(abs(q_c1[pid] - q_target[pid]) for pid in ph.PAIR_IDS)
    dist_err = 0.0
    for (i, j), pid in zip(ph.PAIRS_FWD, ph.PAIR_IDS):
        dist_err = max(dist_err, abs(float(np.linalg.norm(x_c1[j] - x_c1[i])) - d_target[pid]))
    if err_q > 1e-12 or dist_err > 1e-11:
        raise RuntimeError("C1 geometry construction failed: err_q=%r dist_err=%r" % (err_q, dist_err))
    cc1 = copy.deepcopy(cases["F0"]["case"])
    cc1["initial_state"]["x"] = [[float(v) for v in row] for row in x_c1]
    cases["C1"] = dict(case=cc1, physics=copy.deepcopy(physics),
                       description="C1 diagnostic control: initial pairwise compression (1-q) halved on all "
                                   "three pairs, radii (h,lambda,z) and material parameters unchanged",
                       diagnostic_control=True,
                       construction=dict(compression_fraction=comp_fraction,
                                         initial_d_original=d_orig,
                                         initial_d_target=d_target,
                                         initial_q_original=q_orig,
                                         initial_q_target=q_target,
                                         achieved_q=q_c1,
                                         max_q_error=err_q,
                                         max_distance_error=dist_err,
                                         rotation_matrix=R.tolist(),
                                         centroid=cQ.tolist(),
                                         method="solve triangle from target pair distances, then Kabsch proper "
                                                "rotation and translation to original centroid and frame"))

    # P1: keep pair 01, move particle 2 to (0,0,0.5); keep its v,w,z,c unchanged
    cp1 = copy.deepcopy(cases["F0"]["case"])
    cp1["initial_state"]["x"][2] = [0.0, 0.0, 0.5]
    cp1["initial_state"]["v"][2] = [0.0, 0.0, 0.0]
    cp1["initial_state"]["w"][2] = [0.0, 0.0, 0.0]
    cp1["initial_state"]["z"][2] = 0.0
    x_p1 = np.asarray(cp1["initial_state"]["x"], float)
    d_p1 = {pid: float(np.linalg.norm(x_p1[j] - x_p1[i]))
            for (i, j), pid in zip(ph.PAIRS_FWD, ph.PAIR_IDS)}
    if min(d_p1["02"], d_p1["12"]) < 10.0 * h:
        raise RuntimeError("P1 third particle not far enough")
    cases["P1"] = dict(case=cp1, physics=copy.deepcopy(physics),
                       description="P1 diagnostic control: pair 01 unchanged, particle 2 moved to (0,0,0.5) "
                                   "and set to inert v=w=0,z=0; pair 01 state, c, gamma unchanged",
                       diagnostic_control=True,
                       construction=dict(pair_kept="01", third_target=[0.0, 0.0, 0.5],
                                         initial_pair_distances_after_move=d_p1,
                                         third_state_note="inert spectator: v=w=0, z=0; c unchanged"))

    # F1S1 cross: mu=0 and initial w=0
    cf = copy.deepcopy(cases["F0"]["case"])
    cf["initial_state"]["w"] = [[0.0, 0.0, 0.0] for _ in range(3)]
    cases["F1S1"] = dict(case=cf, physics=copy.deepcopy(physics),
                         description="F1S1 cross diagnostic control: mu=0 and initial w=0",
                         diagnostic_control=True, construction=None)
    cases["F1S1"]["physics"]["mu"] = 0.0

    # Order and grid table (same as a002)
    order = ["F0", "F1", "F2", "S1", "S2", "C1", "P1", "F1S1"]
    out = dict(task="T009", attempt="a004",
               part="Part 3 separation-of-factors diagnostic controls",
               source=dict(a002_params="runs/T009/a002/params/p1_params.json",
                           a002_params_sha256=sha256(A002_PARAMS),
                           a005_params_sha256=pj["source"]["a005_experiment_params_sha256"]),
               physics=physics, solver=solver, common_solver=common,
               grids=pj["grids"], tolerances=pj["tolerances"], floors=pj["floors"],
               rule=pj["rule"],
               control_order=order,
               diagnostic_controls=[n for n in order if cases[n]["diagnostic_control"]],
               controls=cases,
               notes=["F0 not rerun: read-only a002 grids 3-7 used as baseline",
                      "every control runs grids 3-7 with unchanged scheme C, gates and Newton 1e-12",
                      "F1/F2/F1S1 override only physics mu; S1/S2 override only initial w; "
                      "C1 overrides only initial x geometry; P1 overrides only x of particle 2"])
    dst = ROOT / "params" / "p3_params.json"
    dst.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="ascii")
    print("WROTE", dst)
    print("P3_PARAMS_SHA256", sha256(dst))
    for pid in ph.PAIR_IDS:
        print("C1", pid, "q_orig %.12f q_target %.12f q_ach %.12f" % (
            q_orig[pid], q_target[pid], q_c1[pid]))
    print("P1 distances", d_p1)


if __name__ == "__main__":
    main()
