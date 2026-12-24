"""T011 a005 static algebraic equilibrium, one-sided switch and ray stiffness checks."""
import sys
sys.dont_write_bytecode = True

import csv
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
REPO = ROOT.parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(REPO / "Atomic_Robot_Execution_Kit" / "Atomic_Robot_Execution_Kit"))
import physicsN as pn  # noqa: E402
from atomlab.material import internal as author_internal  # noqa: E402

PAIRS = [(i, j) for i in range(4) for j in range(i + 1, 4)]


def main():
    P4 = json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))
    SP = json.loads((ROOT / "params" / "stab_params.json").read_text(encoding="ascii"))
    p = P4["physics"]
    h = float(p["h"])
    s = 0.05 / (2.0 * math.sqrt(2.0))
    X0 = np.array(SP["X0"], float).reshape(4, 3)
    Z0 = np.zeros(4)
    V0 = np.zeros((4, 3))
    W0 = np.zeros((4, 3))
    g1 = np.ones(4)
    MS = np.array(SP["materials"]["MAT_S"], float)
    MD = np.array(SP["materials"]["MAT_D"], float)
    coh = float(p["Gamma"]) * h * h * 0.25
    expected_U = -6.0 * coh

    comps = {
        "4S": [MS, MS, MS, MS],
        "4D": [MD, MD, MD, MD],
        "3S1D": [MD, MS, MS, MS],
        "1S3D": [MS, MD, MD, MD],
        "2S2D": [MS, MS, MD, MD],
    }
    static_rows = []
    n_fail = 0
    for name, clist in comps.items():
        c = np.array(clist, float)
        res = author_internal(X0, V0, W0, Z0, c, 0.0, g1, p)
        fmax = float(np.max(np.abs(res["force"])))
        tmax = float(np.max(np.abs(res["moment"])))
        rmax = float(np.max(np.abs(res["rate"])))
        gmax = float(np.max(np.abs(res["grad"])))
        loss = float(res["loss"])
        erel = abs(float(res["energy"]) - expected_U) / abs(expected_U)
        # pair_scalars cross-check per pair
        pderiv = 0.0
        for (i, j) in PAIRS:
            d = float(np.linalg.norm(X0[j] - X0[i]))
            ps = pn.pair_scalars(d, 0.0, 0.0, float(c[i][0]), float(c[j][0]), p)
            pderiv = max(pderiv, abs(float(ps["u_q"])))
        ok = (fmax <= 1e-15 and tmax <= 1e-15 and rmax <= 1e-15 and gmax <= 1e-15
              and abs(loss) == 0.0 and erel <= 1e-14)
        if not ok:
            n_fail += 1
        static_rows.append(dict(check="static_" + name, fmax=fmax, tmax=tmax, rmax=rmax,
                                gmax=gmax, loss=loss, energy=float(res["energy"]),
                                energy_expected=expected_U, energy_rel_err=erel,
                                pair_extra=pderiv, threshold=1e-15, passed=ok))

    # One-sided force vs uniform edge factor
    c_ms = np.array([MS, MS, MS, MS], float)
    eps_list = [-1e-3, -1e-4, -1e-6, -1e-8, -1e-12, 0.0, 1e-12, 1e-8, 1e-6, 1e-4, 1e-3]
    s0 = 2.0 * h
    fr_by_eps = {}
    force_rows = []
    k_ser = float(p["K"]) * h ** 3
    for eps in eps_list:
        X = X0 * (1.0 + eps)
        res = author_internal(X, V0, W0, Z0, c_ms, 0.0, g1, p)
        # single pair (0,1) analytic deriv/s and signed F_n
        d = float(np.linalg.norm(X[1] - X[0]))
        q = d / s0
        a = -(1.0 / q - 1.0) / (q * q) if q < 1.0 else 0.0
        t = min(max((q - 1.0) / p["delta"], 0.0), 1.0)
        bp = -4.0 * t * (1.0 - t * t) / p["delta"] if (1.0 < q < 1.0 + p["delta"]) else 0.0
        ps = pn.pair_scalars(d, 0.0, 0.0, 0.5, 0.5, p)
        deriv = k_ser * a - coh * bp
        fn = deriv / s0
        if abs(float(ps["u_d"]) - fn) > 1e-15:
            raise RuntimeError("pair_scalars u_d mismatch vs analytic")
        # check net force on particle 0 magnitude vs |fn|*sqrt(6) and direction
        sum_n = np.zeros(3)
        for j in (1, 2, 3):
            u = (X[j] - X[0])
            sum_n = sum_n + u / np.linalg.norm(u)
        f0 = res["force"][0]
        pred_f0 = fn * sum_n
        rel_vec = float(np.linalg.norm(f0 - pred_f0) / max(np.linalg.norm(f0), 1e-30)) if eps != 0.0 else float(np.linalg.norm(f0))
        fr_by_eps[eps] = fn
        gmax = float(np.max(np.abs(res["grad"])))
        force_rows.append(dict(eps=eps, q=q, d_center=d, r_sum=s0, fn_signed=fn,
                               net_force_i_norm=float(np.linalg.norm(f0)),
                               vec_formula_rel_diff=rel_vec, z_grad_max=gmax,
                               sign_ok=((eps < 0 and fn < 0) or (eps == 0 and abs(fn) <= 1e-15) or (eps > 0 and fn > 0))))

    kl_an = float(p["K"]) * h / 4.0
    kr_an = float(p["Gamma"]) * 0.25 / (float(p["delta"]) ** 2)
    e_fd = 1e-4
    kl_fd = (fr_by_eps[-e_fd] - fr_by_eps[0.0]) / (-s0 * e_fd)
    kr_fd = (fr_by_eps[e_fd] - fr_by_eps[0.0]) / (s0 * e_fd)
    kl_err = abs(kl_fd / kl_an - 1.0)
    kr_err = abs(kr_fd / kr_an - 1.0)
    stiff_pass = kl_err <= 0.01 and kr_err <= 0.01
    if not stiff_pass:
        n_fail += 1
    sign_ok_all = all(r["sign_ok"] for r in force_rows)
    if not sign_ok_all:
        n_fail += 1
    static_rows.append(dict(check="onesided_stiffness", fmax=kl_fd, tmax=kr_fd, rmax=kl_an,
                            gmax=kr_an, loss=kl_err, energy=kr_err, energy_expected=0.01,
                            energy_rel_err=max(kl_err, kr_err), pair_extra=0.0,
                            threshold=0.01, passed=stiff_pass))

    # Directional ray stiffness on left and right along 6 non-rigid orthonormal modes and breathing
    I12 = np.eye(12)
    cols = []
    for a in range(3):
        v = np.zeros((4, 3))
        v[:, a] = 1.0
        cols.append(v.reshape(12))
    for a in range(3):
        e = np.zeros(3)
        e[a] = 1.0
        v = np.cross(e, X0)
        cols.append(v.reshape(12))
    Rm = np.array(cols, float).T  # 12 x 6 rigid basis
    Qr, _ = np.linalg.qr(Rm)
    Pperp = I12 - Qr @ Qr.T
    U, S, _ = np.linalg.svd(Pperp)
    Qn = U[:, :6]
    # order by S descending -> SVD returns descending already, first 6 have S~1
    u_rad = np.array([X0[i] / np.linalg.norm(X0[i]) for i in range(4)]).reshape(12)
    vb = u_rad / np.linalg.norm(u_rad)
    modes = [(("nonrigid_%d" % k), Qn[:, k]) for k in range(6)] + [("breathing", vb)]
    ray_rows = []
    for mname, v in modes:
        vm = v.reshape(4, 3)
        vn = float(np.linalg.norm(v))
        vl, vr = -1e-7 * vn, 1e-7 * vn
        res_l = author_internal(X0 + vl * vm, V0, W0, Z0, c_ms, 0.0, g1, p)
        res_r = author_internal(X0 + vr * vm, V0, W0, Z0, c_ms, 0.0, g1, p)
        fl = float(np.sum(res_l["force"] * vm))
        fr = float(np.sum(res_r["force"] * vm))
        # generalized restoring stiffness along displacement parameter lambda (meters)
        kl = -(fl - 0.0) / vl
        kr = -(fr - 0.0) / vr
        ray_rows.append(dict(mode=mname, lam_abs_m=abs(vl), k_left=kl, k_right=kr,
                             force_proj_left=fl, force_proj_right=fr))
    max_rigid_leak = 0.0
    for mname, v in modes:
        for qcol in Qr.T:
            max_rigid_leak = max(max_rigid_leak, abs(float(np.dot(v, qcol))))

    summary = dict(
        expected_pair_potential=expected_U, coh_J=coh,
        k_left_analytic=kl_an, k_right_analytic=kr_an,
        k_left_fd=kl_fd, k_right_fd=kr_fd,
        k_left_rel_err=kl_err, k_right_rel_err=kr_err,
        k_ratio_analytic=kl_an / kr_an,
        max_rigid_leak=max_rigid_leak,
        static_rows=static_rows,
        n_static_checks=len(static_rows), n_failed=n_fail,
        all_passed=(n_fail == 0))

    with open(ROOT / "data" / "static_checks.csv", "w", newline="", encoding="ascii") as fh:
        cols_w = list(static_rows[0].keys())
        w = csv.DictWriter(fh, fieldnames=cols_w, lineterminator="\n")
        w.writeheader()
        for r in static_rows:
            w.writerow(r)
    with open(ROOT / "data" / "onesided_force.csv", "w", newline="", encoding="ascii") as fh:
        cols_w = list(force_rows[0].keys())
        w = csv.DictWriter(fh, fieldnames=cols_w, lineterminator="\n")
        w.writeheader()
        for r in force_rows:
            w.writerow(r)
    with open(ROOT / "data" / "ray_stiffness.csv", "w", newline="", encoding="ascii") as fh:
        cols_w = list(ray_rows[0].keys())
        w = csv.DictWriter(fh, fieldnames=cols_w, lineterminator="\n")
        w.writeheader()
        for r in ray_rows:
            w.writerow(r)
    with open(ROOT / "data" / "static_summary.json", "w", encoding="ascii") as fh:
        json.dump(summary, fh, indent=2)

    print("STATIC_DONE checks %d failed %d kl %.6f kr %.6f ratio %.4f" % (
        len(static_rows), n_fail, kl_fd, kr_fd, kl_an / kr_an))
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
