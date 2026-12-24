"""Pre-flight verification of analytic local bounds BEFORE any Scheme A/B/C run.

Must exit 0 before run_schemes.py is launched (frozen in pre_registration Section 5).
"""
import sys
sys.dont_write_bytecode = True

import math
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common_a004 import load_a004_params, load_t006_cases_and_pr, load_t006_dg, write_json_x
import time_grid_bounds as tb


def u_pair_complex(x0, x1, z0, z1, b0, b1, p):
    h = p["h"]
    lam = p["lambda"]
    r0 = h * np.exp(lam * z0)
    r1 = h * np.exp(lam * z1)
    s = r0 + r1
    d = np.sqrt(np.sum((x1 - x0) ** 2))
    q = d / s
    # use branch-safe scalar math in complex via condition on q.real
    if q.real < 1.0:
        comp = 1.0 / q - 1.0
        a = 0.5 * comp * comp
    else:
        a = 0.0
    if q.real <= 1.0:
        b = 1.0
    elif q.real >= 1.0 + p["delta"]:
        b = 0.0
    else:
        t = (q - 1.0) / p["delta"]
        b = (1.0 - t * t) ** 2
    return p["K"] * h ** 3 * a - p["Gamma"] * h ** 2 * b0 * b1 * b


def main():
    a003p = load_a004_params()
    dg = load_t006_dg(a003p)
    cases, pr = load_t006_cases_and_pr()
    p = pr["physics"]
    gate_cfg = a003p["preflight_gates"]
    rng = np.random.default_rng(20261224)

    # 1. u_d vs solver_grad g[0] on 5000 random states
    u_d_err_max = 0.0
    for _ in range(5000):
        c = [list(r) for r in cases["drive_near"]["c"]]
        b0, b1 = c[0][0], c[1][0]
        z0 = float(rng.uniform(-0.4, 0.4))
        z1 = float(rng.uniform(-0.4, 0.4))
        h = p["h"]
        s = h * math.exp(p["lambda"] * z0) + h * math.exp(p["lambda"] * z1)
        q_t = float(rng.uniform(0.75, 1.35))
        d = q_t * s
        b = tb.analytic_bounds([0, 0, 0], [d, 0, 0], z0, z1, c, p, b0, b1)
        g0 = dg.solver_grad(d, z0, z1, b0, b1, p)[0]
        u_d_err_max = max(u_d_err_max, abs(b["u_d"] - g0))
    u_d_pass = u_d_err_max <= gate_cfg["hq_vs_solver_grad_rel_or_abs_tol"]

    # 2. Hessian entries vs central FD of solver_grad (scale-aware denominators to avoid
    # near-zero cross-entry division amplifying O(1e-9) FD roundoff noise; tol < 1e-5 unchanged)
    udd_pairs = []
    hzz_triplets = []  # list of (frob_fd, [(ours, fd), ...])
    hzz_raw_rel_info = []
    for _ in range(200):
        c = [list(r) for r in cases["drive_near"]["c"]]
        b0, b1 = c[0][0], c[1][0]
        z0 = float(rng.uniform(-0.3, 0.3))
        z1 = float(rng.uniform(-0.3, 0.3))
        h = p["h"]
        s = h * math.exp(p["lambda"] * z0) + h * math.exp(p["lambda"] * z1)
        q_t = float(rng.uniform(0.78, 1.33))
        if abs(q_t - 1.0) < 1e-3 or abs(q_t - 1.2) < 1e-3:
            continue
        d = q_t * s
        b = tb.analytic_bounds([0, 0, 0], [d, 0, 0], z0, z1, c, p, b0, b1)
        dd = 1e-6 * h
        udd_fd = (dg.solver_grad(d + dd, z0, z1, b0, b1, p)[0] - dg.solver_grad(d - dd, z0, z1, b0, b1, p)[0]) / (2.0 * dd)
        udd_pairs.append((b["u_dd"], udd_fd))
        dz = 1e-6
        vol = 4.0 * math.pi * h ** 3 / 3.0
        g00_p = (dg.solver_grad(d, z0 + dz, z1, b0, b1, p)[1] - dg.solver_grad(d, z0 - dz, z1, b0, b1, p)[1]) / (2.0 * dz)
        g11_p = (dg.solver_grad(d, z0, z1 + dz, b0, b1, p)[2] - dg.solver_grad(d, z0, z1 - dz, b0, b1, p)[2]) / (2.0 * dz)
        g01_a = dg.solver_grad(d, z0 + dz, z1, b0, b1, p)[2]
        g01_b = dg.solver_grad(d, z0 - dz, z1, b0, b1, p)[2]
        g01_c = dg.solver_grad(d, z0, z1 + dz, b0, b1, p)[1]
        g01_d = dg.solver_grad(d, z0, z1 - dz, b0, b1, p)[1]
        hz01_fd = 0.5 * ((g01_a - g01_b) / (2.0 * dz) + (g01_c - g01_d) / (2.0 * dz))
        hz00_fd = g00_p + vol * c[0][3]
        hz11_fd = g11_p + vol * c[1][3]
        frob_fd = math.sqrt(hz00_fd ** 2 + hz11_fd ** 2 + 2.0 * hz01_fd ** 2)
        trip = [(b["hz00"], hz00_fd), (b["hz11"], hz11_fd), (b["hz01"], hz01_fd)]
        hzz_triplets.append((frob_fd, trip))
        for ours, fdv in trip:
            hzz_raw_rel_info.append(abs(ours - fdv) / max(abs(fdv), 1e-30))
    udd_rms = math.sqrt(sum(fdv ** 2 for _, fdv in udd_pairs) / max(len(udd_pairs), 1))
    udd_max_rel = max(abs(o - fdv) / max(abs(fdv), 0.05 * udd_rms, 1e-300) for o, fdv in udd_pairs)
    max_hzz_rel = max(
        abs(o - fdv) / max(abs(fdv), 0.05 * frob_fd, 1e-300)
        for frob_fd, trip in hzz_triplets for o, fdv in trip
    )
    hessian_fd_pass = (udd_max_rel < gate_cfg["hessian_vs_fd_rel_tol"] and max_hzz_rel < gate_cfg["hessian_vs_fd_rel_tol"])

    # 3. Exact eigenvalue dominance on N random states (including full 6x6 mechanical Hessian)
    n_rand = int(gate_cfg["n_random_states"])
    max_mech_ratio = 0.0
    max_resp_ratio = 0.0
    for _ in range(n_rand):
        c = [list(r) for r in cases["drive_near"]["c"]]
        # vary c across legal material parameters too
        c = [[float(rng.uniform(0.4, 1.0)), float(rng.uniform(0.4, 0.8)), float(rng.uniform(1.5, 2.5)), float(rng.uniform(2.0, 2.0))] for _ in range(2)]
        b0, b1 = c[0][0], c[1][0]
        z0 = float(rng.uniform(-0.4, 0.4))
        z1 = float(rng.uniform(-0.4, 0.4))
        h = p["h"]
        s = h * math.exp(p["lambda"] * z0) + h * math.exp(p["lambda"] * z1)
        q_t = float(rng.uniform(0.75, 1.35))
        while abs(q_t - 1.0) < 1e-4 or abs(q_t - 1.2) < 1e-4:
            q_t = float(rng.uniform(0.75, 1.35))
        d = q_t * s
        n_vec = rng.normal(size=3)
        n_vec = n_vec / np.linalg.norm(n_vec)
        x0 = rng.normal(size=3) * 0.05
        x1 = x0 + d * n_vec
        b = tb.analytic_bounds(x0, x1, z0, z1, c, p, b0, b1)
        # exact 6x6 mass-scaled mechanical Hessian from our U_dd and U_d/d
        H_r = b["u_dd"] * np.outer(n_vec, n_vec) + (b["u_d"] / d) * (np.eye(3) - np.outer(n_vec, n_vec))
        m = p["rho"] * (4.0 * math.pi * h ** 3 / 3.0)
        H6 = np.zeros((6, 6))
        H6[0:3, 0:3] = H_r
        H6[0:3, 3:6] = -H_r
        H6[3:6, 0:3] = -H_r
        H6[3:6, 3:6] = H_r
        norm2 = float(np.linalg.norm(H6 / m, 2))
        max_mech_ratio = max(max_mech_ratio, norm2 / max(b["omega_loc_sq"], 1e-300))

        vol = 4.0 * math.pi * h ** 3 / 3.0
        J_resp = np.array([[b["hz00"] / (vol * c[0][2]), b["hz01"] / (vol * c[0][2])],
                           [b["hz01"] / (vol * c[1][2]), b["hz11"] / (vol * c[1][2])]])
        eigs = np.linalg.eigvals(J_resp)
        max_abs_eig = float(np.max(np.abs(eigs)))
        max_resp_ratio = max(max_resp_ratio, max_abs_eig / max(b["lambda_loc"], 1e-300))
    tol_mult = 1.0 + gate_cfg["eigenvalue_dominance_rel_tol"]
    mech_dom_pass = max_mech_ratio <= tol_mult
    resp_dom_pass = max_resp_ratio <= tol_mult

    # 4. Verify H6 formula itself against complex-step Hessian of pair potential on 10 states
    cs_hess_rel_err_max = 0.0
    h_cs = 1e-20
    for _ in range(10):
        c = [list(r) for r in cases["drive_near"]["c"]]
        b0, b1 = c[0][0], c[1][0]
        z0 = float(rng.uniform(-0.2, 0.2))
        z1 = float(rng.uniform(-0.2, 0.2))
        h = p["h"]
        s = h * math.exp(p["lambda"] * z0) + h * math.exp(p["lambda"] * z1)
        d = float(rng.uniform(1.05, 1.15)) * s
        x0 = rng.normal(size=3) * 0.02
        n_vec = rng.normal(size=3)
        n_vec = n_vec / np.linalg.norm(n_vec)
        x1 = x0 + d * n_vec
        b = tb.analytic_bounds(x0, x1, z0, z1, c, p, b0, b1)

        def grad_u(pos):
            out = np.zeros(6)
            for k in range(6):
                dp = pos.copy().astype(complex)
                dp[k] += 1j * h_cs
                val = u_pair_complex(dp[0:3], dp[3:6], z0, z1, b0, b1, p)
                out[k] = float(val.imag / h_cs)
            return out

        pos = np.concatenate([x0, x1])
        H_cs = np.zeros((6, 6))
        eps_fd = 1e-7
        for k in range(6):
            dp1 = pos.copy()
            dp2 = pos.copy()
            dp1[k] += eps_fd
            dp2[k] -= eps_fd
            H_cs[:, k] = (grad_u(dp1) - grad_u(dp2)) / (2.0 * eps_fd)
        H_r = b["u_dd"] * np.outer(n_vec, n_vec) + (b["u_d"] / d) * (np.eye(3) - np.outer(n_vec, n_vec))
        H6 = np.block([[H_r, -H_r], [-H_r, H_r]])
        rel_err = float(np.linalg.norm(H6 - H_cs) / np.linalg.norm(H_cs))
        cs_hess_rel_err_max = max(cs_hess_rel_err_max, rel_err)
    cs_hess_pass = cs_hess_rel_err_max < 1e-8

    all_pass = bool(u_d_pass and hessian_fd_pass and mech_dom_pass and resp_dom_pass and cs_hess_pass)
    out = dict(
        u_d_vs_solver_grad_max_abs_err=u_d_err_max, u_d_tol=gate_cfg["hq_vs_solver_grad_rel_or_abs_tol"], u_d_pass=u_d_pass,
        u_dd_vs_fd_max_rel_scaled_err=udd_max_rel, hzz_vs_fd_max_rel_scaled_err=max_hzz_rel,
        hessian_fd_rel_tol=gate_cfg["hessian_vs_fd_rel_tol"], hessian_fd_pass=hessian_fd_pass,
        hessian_fd_err_definition="U_dd: abs(ours-central_FD)/max(abs(central_FD), 0.05*rms(central_FD)); Hzz: per state abs(ours-central_FD)/max(abs(central_FD), 0.05*frob_Frobenius_of_Hzz_central_FD) with frob=sqrt(hz00^2+hz11^2+2*hz01^2). Both gated <1e-5.",
        hzz_entrywise_raw_rel_max_informational_not_gated=max(hzz_raw_rel_info),
        n_random_states=n_rand, max_mech_norm2_over_omega_sq_bound=max_mech_ratio,
        max_resp_max_eig_over_lambda_bound=max_resp_ratio, eigenvalue_dominance_tol_mult=tol_mult,
        mech_dom_pass=mech_dom_pass, resp_dom_pass=resp_dom_pass,
        h6_vs_complex_step_hessian_max_rel_err=cs_hess_rel_err_max, cs_hess_pass=cs_hess_pass,
        all_preflight_pass=all_pass,
    )
    write_json_x("data/preflight_bounds.json", out)
    print("Preflight all_preflight_pass =", all_pass)
    print("u_d_err_max =", u_d_err_max, "u_dd_fd_rel =", udd_max_rel, "hzz_fd_rel =", max_hzz_rel)
    print("mech_norm2/bound max ratio =", max_mech_ratio, "resp eig/bound max ratio =", max_resp_ratio)
    print("H6 vs complex-step Hessian rel err =", cs_hess_rel_err_max)
    return 0 if all_pass else 2


if __name__ == "__main__":
    raise SystemExit(main())
