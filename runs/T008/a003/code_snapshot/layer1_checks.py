"""T008 a003 Layer 1 static algebra, independent reference and single-step checks."""
import sys
sys.dont_write_bytecode = True

import json
import math
import numpy as np

from common_t008 import attempt_root, load_json, write_json_x, write_csv_x, add_author_imports
import ref3
import physics3

add_author_imports()
from atomlab.material import internal as author_internal  # noqa: E402


def state_np(st):
    return dict(x=np.array(st["x"], float), v=np.array(st["v"], float),
                w=np.array(st["w"], float), z=np.array(st["z"], float))


def state_ref(st):
    return dict(x=[list(map(float, row)) for row in st["x"]],
                v=[list(map(float, row)) for row in st["v"]],
                w=[list(map(float, row)) for row in st["w"]],
                z=[float(v) for v in st["z"]])
    # (kinetic not needed in ref3)


def ref_bounds(x, z, c, p):
    h = p["h"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    m = p["rho"] * vol
    inc = [0.0, 0.0, 0.0]
    Hzz = np.zeros((3, 3))
    for i in range(3):
        Hzz[i][i] += vol * c[i][3]
    pairs = {}
    for (i, j), pid in zip(physics3.PAIRS_FWD, physics3.PAIR_IDS):
        dx = x[j] - x[i]
        d = float(np.linalg.norm(dx))
        blk = ref3.pair_curvature_blocks(d, float(z[i]), float(z[j]),
                                         float(c[i][0]), float(c[j][0]), p)
        hr = max(abs(blk["u_dd"]), abs(blk["u_d"]) / max(d, 1e-300))
        inc[i] += hr
        inc[j] += hr
        Hzz[i][i] += blk["hz_ii"]
        Hzz[j][j] += blk["hz_jj"]
        Hzz[i][j] += blk["hz_ij"]
        Hzz[j][i] += blk["hz_ij"]
        pairs[pid] = dict(d=d, q=blk["q"], h_r_norm=hr, u_d=blk["u_d"], u_dd=blk["u_dd"])
    omega_sq = 2.0 * max(inc) / m
    lam_b = []
    for i in range(3):
        row = abs(Hzz[i][i]) + sum(abs(Hzz[i][j]) for j in range(3) if j != i)
        lam_b.append(row / (vol * c[i][2]))
    return dict(omega_sq=omega_sq, omega_loc=math.sqrt(max(0.0, omega_sq)),
                lambda_loc=max(lam_b), Hzz=Hzz, pairs=pairs)


def build_full_hessians(x, z, c, p):
    h = p["h"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    m = p["rho"] * vol
    H = np.zeros((9, 9))
    Hzz = np.zeros((3, 3))
    for i in range(3):
        Hzz[i][i] += vol * c[i][3]
    for (i, j) in physics3.PAIRS_FWD:
        dx = x[j] - x[i]
        d = float(np.linalg.norm(dx))
        n = dx / d
        blk = ref3.pair_curvature_blocks(d, float(z[i]), float(z[j]),
                                         float(c[i][0]), float(c[j][0]), p)
        Hr = blk["u_dd"] * np.outer(n, n) + (blk["u_d"] / d) * (np.eye(3) - np.outer(n, n))
        si, sj = slice(3 * i, 3 * i + 3), slice(3 * j, 3 * j + 3)
        H[si, si] += Hr
        H[sj, sj] += Hr
        H[si, sj] -= Hr
        H[sj, si] -= Hr
        Hzz[i][i] += blk["hz_ii"]
        Hzz[j][j] += blk["hz_jj"]
        Hzz[i][j] += blk["hz_ij"]
        Hzz[j][i] += blk["hz_ij"]
    return H, Hzz, m, vol


def gen_random_states(n, p):
    rng = np.random.default_rng(20261224)
    h = p["h"]
    out = []
    while len(out) < n:
        x0 = rng.uniform(-0.025, 0.025, 3)
        x1 = x0 + rng.normal(size=3) * 0.05
        x2 = x0 + rng.normal(size=3) * 0.05
        pts = np.vstack([x0, x1, x2])
        ds = [float(np.linalg.norm(pts[j] - pts[i])) for i in range(3) for j in range(i + 1, 3)]
        if min(ds) < 1.6 * h or max(ds) > 0.085:
            continue
        z = rng.uniform(-0.2, 0.2, 3)
        c = np.zeros((3, 4))
        c[:, 0] = rng.uniform(0.05, 0.95, 3)
        c[:, 1] = rng.uniform(0.05, 0.95, 3)
        c[:, 2] = rng.uniform(0.25, 4.0, 3)
        c[:, 3] = rng.uniform(0.5, 2.0, 3)
        qvals = []
        for (i, j) in physics3.PAIRS_FWD:
            s = h * math.exp(p["lambda"] * z[i]) + h * math.exp(p["lambda"] * z[j])
            qvals.append(ds[physics3.PAIRS_FWD.index((i, j))] / s)
        if min(abs(q - 1.0) for q in qvals) < 1e-6 or min(abs(q - 1.2) for q in qvals) < 1e-6:
            continue
        out.append((pts, z, c, ds, qvals))
    return out


def main():
    prm = load_json("params/layer1_params.json")
    p = prm["physics"]
    settings = dict(prm["solver"])
    tol = prm["tolerances"]
    h = p["h"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    m = p["rho"] * vol
    I = 0.4 * m * h * h

    results = dict(task="T008", attempt="a003",
                   layer1_definition="static algebra + independent reference + author cross-check + single-step conservation",
                   sections={})
    all_pass = True

    # ---------------- A. independent reference vs author ----------------
    rowsA = []
    secA = dict(checks=[])
    for name, st in prm["states"].items():
        c = [list(map(float, row)) for row in st["c"]]
        gamma = list(map(float, st["gamma"]))
        u_cmd = float(st["u"])
        st_ref = {"x": st["x"], "v": st["v"], "w": st["w"], "z": st["z"]}
        ref = ref3.evaluate(st_ref, c, gamma, u_cmd, p)
        xnp = np.array(st["x"], float)
        vnp = np.array(st["v"], float)
        wnp = np.array(st["w"], float)
        znp = np.array(st["z"], float)
        cnp = np.array(c, float)
        out = author_internal(xnp, vnp, wnp, znp, cnp, u_cmd, np.array(gamma, float), p)
        Fref = np.array(ref["force"], float)
        Tref = np.array(ref["torque"], float)
        Gref = np.array(ref["grad"], float)
        Rref = np.array(ref["rate"], float)
        Dref = np.array(ref["drive"], float)
        Faut = np.array(out["force"], float)
        Taut = np.array(out["moment"], float)
        Gaut = np.array(out["grad"], float)
        Raut = np.array(out["rate"], float)
        Daut = np.array(out["drive"], float)
        pot_err = abs(ref["potential"] - float(out["energy"]))
        def relerr(a, b):
            return float(np.max(np.abs(a - b))) / max(1.0, float(np.max(np.abs(a))))
        e_F = relerr(Fref, Faut)
        e_T = relerr(Tref, Taut)
        e_G = relerr(Gref, Gaut)
        e_R = relerr(Rref, Raut)
        e_D = relerr(Dref, Daut)
        e_loss = abs(ref["loss"] - float(out["loss"])) / max(1.0, abs(ref["loss"]))
        e_pow = abs(ref["power"] - float(out["power"])) / max(1.0, abs(ref["power"]))
        # net force / torque / dissipative power balance
        Fsum = np.sum(Fref, axis=0)
        netF = float(np.linalg.norm(Fsum))
        Fscale = float(np.sum(np.linalg.norm(Fref, axis=1)))
        torque_tot = np.zeros(3)
        for i in range(3):
            torque_tot += np.cross(xnp[i], Fref[i]) + Tref[i]
        netT = float(np.linalg.norm(torque_tot))
        Tscale = float(sum(float(np.linalg.norm(xnp[i])) * float(np.linalg.norm(Fref[i]))
                           + float(np.linalg.norm(Tref[i])) for i in range(3)))
        diss_res = abs(ref["mech_diss_power"] + ref["loss"])
        pair_loss_sum = sum(ref["pair_loss"].values())
        loss_sum_err = abs(pair_loss_sum - ref["loss"])
        qvals = ref["pair_q"]
        if name == "multi_contact_3d":
            cov = all(q < 1.0 for q in qvals.values())
        elif name == "cohesive_3pair":
            cov = all(1.0 < q < 1.2 for q in qvals.values())
        elif name == "mixed_three_regimes":
            vals = list(qvals.values())
            cov = (sum(1 for q in vals if q < 1.0) >= 1 and sum(1 for q in vals if 1.0 < q < 1.2) >= 1
                   and sum(1 for q in vals if q > 1.2) >= 1)
        else:
            cov = True
        ok = (pot_err <= tol["author_potential_rel"] * max(1.0, abs(ref["potential"]))
              and e_F <= tol["author_crosscheck_rel"]
              and e_T <= tol["author_crosscheck_rel"]
              and e_G <= tol["author_crosscheck_rel"]
              and e_R <= tol["author_crosscheck_rel"]
              and e_D <= tol["author_crosscheck_rel"]
              and e_loss <= tol["author_crosscheck_rel"]
              and e_pow <= tol["author_crosscheck_rel"]
              and netF <= tol["force_balance_rel"] * max(1e-12, Fscale)
              and netT <= tol["torque_balance_rel"] * max(1e-12, Tscale)
              and diss_res <= tol["diss_power_balance_rel"] * max(1.0, abs(ref["loss"]))
              and loss_sum_err <= 1e-14 * max(1.0, abs(ref["loss"]))
              and cov)
        all_pass = all_pass and ok
        secA["checks"].append(dict(state=name, q_pairs={k: float(v) for k, v in qvals.items()},
                                   pot_err=pot_err, force_rel=e_F, torque_rel=e_T, grad_rel=e_G,
                                   rate_rel=e_R, drive_rel=e_D, loss_rel=e_loss, power_rel=e_pow,
                                   net_force_norm=netF, force_scale=Fscale,
                                   net_torque_norm=netT, torque_scale=Tscale,
                                   diss_power_plus_loss=diss_res, pair_loss_sum_err=loss_sum_err,
                                   coverage_ok=bool(cov), pass_=bool(ok)))
        rowsA.append(dict(state=name, ref_pot=ref["potential"], author_pot=float(out["energy"]),
                          pot_err=pot_err, force_rel=e_F, torque_rel=e_T, grad_rel=e_G,
                          rate_rel=e_R, loss_rel=e_loss, net_force_norm=netF, net_torque_norm=netT,
                          diss_power_plus_loss=diss_res, coverage_ok=cov, passed=ok))
    results["sections"]["A_reference_author"] = secA
    write_csv_x("data/author_crosscheck.csv", list(rowsA[0].keys()), rowsA)

    # ---------------- B1. finite-difference gradient check ----------------
    secB = dict(fd=[], boundary=[], discrete=[], checks=[])
    dx = float(prm["fd_steps"]["x"])
    dz = float(prm["fd_steps"]["z"])
    for name in ("multi_contact_3d", "cohesive_3pair"):
        st = prm["states"][name]
        c = [list(map(float, row)) for row in st["c"]]
        state = {"x": [list(map(float, row)) for row in st["x"]],
                 "v": st["v"], "w": st["w"], "z": [float(v) for v in st["z"]]}
        ref = ref3.evaluate(state, c, st["gamma"], float(st["u"]), p)
        Fc = np.array(ref["conservative_force"], float)
        grad = np.array(ref["grad"], float)
        # smoothness margin check
        qvals = ref["pair_q"]
        margin = min(min(abs(q - 1.0), abs(q - 1.2)) for q in qvals.values())
        max_ferr = 0.0
        max_gerr = 0.0
        for i in range(3):
            for k in range(3):
                xp = [list(row) for row in state["x"]]
                xm = [list(row) for row in state["x"]]
                xp[i][k] += dx
                xm[i][k] -= dx
                Up = ref3.total_potential({"x": xp, "z": state["z"]}, c, p)
                Um = ref3.total_potential({"x": xm, "z": state["z"]}, c, p)
                ffd = -(Up - Um) / (2.0 * dx)
                max_ferr = max(max_ferr, abs(ffd - Fc[i][k]))
            zp = list(state["z"])
            zm = list(state["z"])
            zp[i] += dz
            zm[i] -= dz
            Up = ref3.total_potential({"x": state["x"], "z": zp}, c, p)
            Um = ref3.total_potential({"x": state["x"], "z": zm}, c, p)
            gfd = (Up - Um) / (2.0 * dz)
            max_gerr = max(max_gerr, abs(gfd - grad[i]))
        f_den = max(1e-12, float(np.max(np.abs(Fc))))
        g_den = max(1e-12, float(np.max(np.abs(grad))))
        relF = max_ferr / f_den
        relG = max_gerr / g_den
        ok = (margin >= 0.02 and relF <= tol["fd_gradient_rel"] and relG <= tol["fd_gradient_rel"])
        all_pass = all_pass and ok
        secB["fd"].append(dict(state=name, min_boundary_margin=margin, max_force_fd_err=max_ferr,
                               max_zgrad_fd_err=max_gerr, rel_force=relF, rel_zgrad=relG, pass_=ok))
    write_csv_x("data/fd_gradient.csv", list(secB["fd"][0].keys()), secB["fd"])

    # B2 one-sided boundary checks
    epsq = float(prm["boundary_eps_q"])
    b_rows = []
    for label, q in (("q1_left", 1.0 - epsq), ("q1_right", 1.0 + epsq),
                     ("q12_left", 1.2 - epsq), ("q12_right", 1.2 + epsq)):
        d = q * 0.05
        sc = physics3.pair_scalars(d, 0.0, 0.0, 0.5, 0.5, p)
        exp = prm["boundary_expected"][label]
        errs = {"a_p": abs(sc["a_p"] - exp["a_p"]), "a_pp": abs(sc["a_pp"] - exp["a_pp"]),
                "b_p": abs(sc["b_p"] - exp["b_p"]), "b_pp": abs(sc["b_pp"] - exp["b_pp"])}
        ok = all(v <= tol["boundary_one_sided_abs"] for v in errs.values())
        all_pass = all_pass and ok
        secB["boundary"].append(dict(label=label, q=q, a_p=sc["a_p"], a_pp=sc["a_pp"],
                                     b_p=sc["b_p"], b_pp=sc["b_pp"], max_err=max(errs.values()),
                                     pass_=ok))
        b_rows.append(dict(label=label, q=q, max_err=max(errs.values()), passed=ok))
    write_csv_x("data/boundary_one_sided.csv", list(b_rows[0].keys()), b_rows)

    # B3 discrete gradient endpoint work identity
    dg_rows = []
    for name in ("multi_contact_3d", "cohesive_3pair"):
        st = prm["states"][name]
        c = [list(map(float, row)) for row in st["c"]]
        x = np.array(st["x"], float)
        z = np.array(st["z"], float)
        for (i, j), pid in zip(physics3.PAIRS_FWD, physics3.PAIR_IDS):
            d_m = float(np.linalg.norm(x[j] - x[i]))
            z_i = float(z[i])
            z_j = float(z[j])
            d_p = d_m + 2e-4
            zi_p = z_i + 1e-3
            zj_p = z_j - 1e-3
            dg = physics3.discrete_grad_pair(d_m, d_p, z_i, zi_p, z_j, zj_p,
                                             float(c[i][0]), float(c[j][0]), p, settings)
            lim = tol["dg_endpoint_work_abs"] + tol["dg_endpoint_work_rel"] * abs(dg["u_diff"])
            ok = abs(dg["work_err"]) <= lim and abs(dg["den"]) > 0
            all_pass = all_pass and ok
            secB["discrete"].append(dict(state=name, pair=pid, branch=dg["branch"],
                                         u_diff=dg["u_diff"], work_err=dg["work_err"],
                                         limit=lim, pass_=bool(ok)))
            dg_rows.append(dict(state=name, pair=pid, branch=dg["branch"], u_diff=dg["u_diff"],
                                work_err=dg["work_err"], passed=ok))
    write_csv_x("data/discrete_grad_work.csv", list(dg_rows[0].keys()), dg_rows)
    results["sections"]["B_gradients"] = secB

    # ---------------- C. single-step conservation ----------------
    secC = dict(steps=[])
    ss_rows = []
    k_list = [float(v) for v in prm["single_step_k"]]
    for name in ("multi_contact_3d", "mixed_three_regimes"):
        st = prm["states"][name]
        c = np.array(st["c"], float)
        gamma = np.array(st["gamma"], float)
        u_cmd = float(st["u"])
        state_np_m = state_np(st)
        for k in k_list:
            case = dict(c=c, gamma=gamma, u_fn=(lambda t, val=u_cmd: val), u_kinks=[],
                        dissipation_enabled=True, pair_order=physics3.PAIRS_FWD)
            res = physics3.attempt_substep3(state_np_m, 0.0, k, case, p, settings)
            if not res.get("accepted"):
                all_pass = False
                secC["steps"].append(dict(state=name, k=k, accepted=False, pass_=False))
                ss_rows.append(dict(state=name, k=k, accepted=False, passed=False))
                continue
            row = res["row"]
            diag = res["diag"]
            F_list = diag["F"]
            tau_list = diag["tau"]
            xb = diag["xb"]
            Fscale = max(1e-12, float(np.sum([np.linalg.norm(F_list[i]) for i in range(3)])))
            Tscale = max(1e-12, float(sum(np.linalg.norm(xb[i]) * np.linalg.norm(F_list[i])
                                          + np.linalg.norm(tau_list[i]) for i in range(3))))
            netF_rel = row["net_stage_force_norm"] / Fscale
            netT_rel = row["net_stage_torque_norm"] / Tscale
            pair_sum_cn = sum(row["D_cn_" + pid] for pid in physics3.PAIR_IDS)
            pair_sum_ct = sum(row["D_ct_" + pid] for pid in physics3.PAIR_IDS)
            per_pair_ok = all(row["D_cn_" + pid] >= 0.0 and row["D_ct_" + pid] >= 0.0
                              and row["D_resp_" + str(idx)] >= 0.0 for idx, pid in enumerate(physics3.PAIR_IDS))
            total_match = (abs(pair_sum_cn - row["D_contact_n"]) <= 1e-15 * max(1.0, row["D_contact_n"])
                           and abs(pair_sum_ct - row["D_contact_t"]) <= 1e-15 * max(1.0, row["D_contact_t"]))
            out_stage = author_internal(diag["xb"], diag["vb"], diag["wb"], diag["zb"],
                                        c, float(row["u_stage"]), gamma, p)
            auth_loss_rel = abs(float(out_stage["loss"])
                                - (row["D_contact_n"] + row["D_contact_t"]) / k) / max(
                1.0, abs(float(out_stage["loss"])))
            pair_res_max = max([abs(row["dg_work_pair_resid"]), abs(row["damp_power_resid"]),
                                abs(row["dw_work_err"])]
                               + [abs(v) for v in diag["dg_pair_resids"].values()])
            norm_energy = max(abs(row["R_disc"]),
                              abs(row["delta_E"] - (row["W_drive"] - row["D_resp"]
                                                    - row["D_contact_n"] - row["D_contact_t"]))) / (1.0 + row["work_scale"])
            # independent endpoint energy difference using ref3 potential + kinetic
            pre_state = {"x": state_np_m["x"].tolist(), "v": state_np_m["v"].tolist(),
                         "w": state_np_m["w"].tolist(), "z": state_np_m["z"].tolist()}
            post = res["state_p"]
            post_state = {"x": post["x"].tolist(), "v": post["v"].tolist(),
                          "w": post["w"].tolist(), "z": post["z"].tolist()}
            c_list = [list(map(float, r)) for r in st["c"]]
            def node_energy_ref(sd):
                ke = 0.5 * m * sum(float(np.dot(np.array(sd["v"][i]), np.array(sd["v"][i]))) for i in range(3))
                ks = 0.5 * I * sum(float(np.dot(np.array(sd["w"][i]), np.array(sd["w"][i]))) for i in range(3))
                return ke + ks + ref3.total_potential({"x": sd["x"], "z": sd["z"]}, c_list, p)
            dE_ref = abs((node_energy_ref(post_state) - node_energy_ref(pre_state)) - row["delta_E"])
            ok = (row["newton_scaled_resid"] <= tol["single_step_newton"]
                  and netF_rel <= tol["force_balance_rel"]
                  and netT_rel <= tol["torque_balance_rel"]
                  and per_pair_ok and total_match and auth_loss_rel <= tol["author_crosscheck_rel"]
                  and pair_res_max <= tol["single_step_pairing_abs"]
                  and abs(row["R_disc"]) <= tol["single_step_R_disc_abs"]
                  and norm_energy <= tol["single_step_norm_energy_rel"]
                  and row["dP_norm"] <= tol["single_step_momentum_abs"]
                  and row["dL_norm"] <= tol["single_step_angular_abs"]
                  and dE_ref <= 1e-14)
            all_pass = all_pass and ok
            secC["steps"].append(dict(state=name, k=k, accepted=True,
                                      newton_scaled_resid=row["newton_scaled_resid"],
                                      net_force_rel=netF_rel, net_torque_rel=netT_rel,
                                      per_pair_nn=bool(per_pair_ok), total_match=bool(total_match),
                                      author_loss_rel=auth_loss_rel, pair_res_max=pair_res_max,
                                      R_disc=row["R_disc"], norm_energy=norm_energy,
                                      dP_norm=row["dP_norm"], dL_norm=row["dL_norm"],
                                      independent_deltaE_err=dE_ref, pass_=bool(ok)))
            ss_rows.append(dict(state=name, k=k, accepted=True, newton_scaled_resid=row["newton_scaled_resid"],
                                net_force_rel=netF_rel, net_torque_rel=netT_rel, pair_res_max=pair_res_max,
                                R_disc=row["R_disc"], norm_energy=norm_energy, dP_norm=row["dP_norm"],
                                dL_norm=row["dL_norm"], passed=ok))
    write_csv_x("data/single_step_conservation.csv", list(ss_rows[0].keys()), ss_rows)
    results["sections"]["C_single_step"] = secC

    # ---------------- D. static bound matrix verification ----------------
    secD = dict(states=[], random_summary={}, max_ratio_mech=0.0, max_ratio_resp=0.0,
                max_bound_formula_rel=0.0)
    bound_rows = []
    def check_one(label, x, z, c):
        x = np.asarray(x, float)
        z = np.asarray(z, float)
        c = np.asarray(c, float)
        H, Hzz, mm, vv = build_full_hessians(x, z, c, p)
        Hmass = H / mm
        norm2 = float(np.max(np.abs(np.linalg.eigvalsh(Hmass))))
        Dinv = np.diag([1.0 / (vv * c[i][2]) for i in range(3)])
        spec = float(np.max(np.abs(np.linalg.eigvals(Dinv @ Hzz))))
        ab = physics3.analytic_bounds3(x, z, c, p)
        rb = ref_bounds(x, z, c, p)
        ratio_m = norm2 / ab["omega_sq_bound"] if ab["omega_sq_bound"] > 0 else 0.0
        ratio_r = spec / ab["lambda_loc"] if ab["lambda_loc"] > 0 else 0.0
        rel_formula = max(abs(ab["omega_sq_bound"] - rb["omega_sq"]) / max(1e-300, abs(rb["omega_sq"])),
                          abs(ab["lambda_loc"] - rb["lambda_loc"]) / max(1e-300, abs(rb["lambda_loc"])))
        ok = (ratio_m <= 1.0 + 1e-10) and (ratio_r <= 1.0 + 1e-10) and (rel_formula <= 1e-12)
        return dict(label=label, omega_sq_bound=ab["omega_sq_bound"], hess_norm2=norm2,
                    ratio_mech=ratio_m, lambda_loc=ab["lambda_loc"], resp_spec=spec,
                    ratio_resp=ratio_r, formula_rel=rel_formula, pass_=bool(ok))
    for name in ("multi_contact_3d", "cohesive_3pair", "mixed_three_regimes"):
        st = prm["states"][name]
        r = check_one("state_" + name, st["x"], st["z"], st["c"])
        all_pass = all_pass and r["pass_"]
        secD["states"].append(r)
        bound_rows.append(r)
    rand_states = gen_random_states(200, p)
    worst_m = worst_r = worst_f = 0.0
    for idx, (pts, zz, cc, ds, qvals) in enumerate(rand_states):
        r = check_one("random_%03d" % idx, pts, zz, cc)
        worst_m = max(worst_m, r["ratio_mech"])
        worst_r = max(worst_r, r["ratio_resp"])
        worst_f = max(worst_f, r["formula_rel"])
        all_pass = all_pass and r["pass_"]
        bound_rows.append(r)
    secD["random_summary"] = dict(n=200, max_ratio_mech=worst_m, max_ratio_resp=worst_r,
                                  max_formula_rel=worst_f,
                                  pass_=bool(worst_m <= 1.0 + 1e-10 and worst_r <= 1.0 + 1e-10 and worst_f <= 1e-12))
    write_csv_x("data/bounds_matrix_check.csv", list(bound_rows[0].keys()), bound_rows)
    results["sections"]["D_bounds"] = secD
    results["all_layer1_pass"] = bool(all_pass)
    results["n_checks_summary"] = dict(
        states_author=len(secA["checks"]),
        fd_states=len(secB["fd"]),
        boundary_labels=len(secB["boundary"]),
        discrete_pairs=len(secB["discrete"]),
        single_steps=len(secC["steps"]),
        bounds_checked=len(bound_rows))
    write_json_x("data/layer1_summary.json", results)
    print("LAYER1_ALL_PASS =", results["all_layer1_pass"])
    print("summary:", json.dumps(results["n_checks_summary"], sort_keys=True))
    print("A states:", [(c["state"], c["pass_"]) for c in secA["checks"]])
    print("B fd:", [(c["state"], c["rel_force"], c["rel_zgrad"], c["pass_"]) for c in secB["fd"]])
    print("B boundary max_err:", max(c["max_err"] for c in secB["boundary"]))
    print("B discrete max_work_err:", max(abs(c["work_err"]) for c in secB["discrete"]))
    print("C steps:", [(c["state"], c["k"], c.get("pass_")) for c in secC["steps"]])
    print("D max ratios:", worst_m, worst_r, worst_f)
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
