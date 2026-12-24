"""T009 a008 Part 4 audit: what the paper time-step screens cover and what they miss.

Read-only analysis of frozen exp5 g3-g7 nominal states and substeps. No solver run.
Derives a velocity-dependent dissipative (friction + rotation) local rate from the
formal friction law, checks its analytic Jacobian against independent finite differences,
and compares it with the existing omega_loc, lambda_loc and predicted relative motion.
"""
import sys
sys.dont_write_bytecode = True

import csv
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[4]
A002 = REPO / "runs" / "T009" / "a002"
A002_PARAMS = A002 / "params" / "p1_params.json"
A002_RUNS = A002 / "data" / "runs"
sys.path.insert(0, str(ROOT / "src"))
from common_t008 import write_csv_x, write_json_x  # noqa: E402
import physics3 as ph  # noqa: E402
import svgplot  # noqa: E402

PAIRS = ph.PAIRS_FWD
PAIR_IDS = ph.PAIR_IDS


def read_csv(path):
    with open(path, "r", encoding="ascii", newline="") as fh:
        return list(csv.DictReader(fh))


def load_nominal(path):
    rows = read_csv(path)
    n = len(rows)
    t = np.zeros(n)
    x = np.zeros((n, 3, 3))
    v = np.zeros((n, 3, 3))
    w = np.zeros((n, 3, 3))
    z = np.zeros((n, 3))
    for ri, r in enumerate(rows):
        t[ri] = float(r["t"])
        for i in range(3):
            for k in range(3):
                x[ri, i, k] = float(r["x%d_%d" % (i, k)])
                v[ri, i, k] = float(r["v%d_%d" % (i, k)])
                w[ri, i, k] = float(r["w%d_%d" % (i, k)])
            z[ri, i] = float(r["z%d" % i])
    return dict(t=t, x=x, v=v, w=w, z=z, n=n)


def skew(a):
    ax, ay, az = float(a[0]), float(a[1]), float(a[2])
    return np.array([[0.0, -az, ay], [az, 0.0, -ax], [-ay, ax, 0.0]])


def constants(p):
    h = p["h"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    m = p["rho"] * vol
    I = 0.4 * m * h * h
    cn = 0.5 * h * h * math.sqrt(p["rho"] * p["K"])
    return dict(h=h, vol=vol, m=m, I=I, cn=cn)


def node_rates(x, z, v, w, c, p):
    kc = constants(p)
    m, I, cn = kc["m"], kc["I"], kc["cn"]
    mu, eps = p["mu"], p["epsilon"]
    bounds = ph.analytic_bounds3(x, z, c, p)
    pairs = {}
    inc = [0.0, 0.0, 0.0]
    inc_trans = [0.0, 0.0, 0.0]
    inc_rot = [0.0, 0.0, 0.0]
    inc_norm = [0.0, 0.0, 0.0]
    for (i, j), pid in zip(PAIRS, PAIR_IDS):
        sc = ph.stage_contact_pair(x[i], x[j], z[i], z[j], v[i], v[j], w[i], w[j], p, True)
        q = sc["q"]
        N = sc["n_load"]
        wt = sc["wt_norm"]
        wn = sc["wn"]
        r_eff = math.sqrt(wt * wt + eps * eps)
        kf = mu * N / r_eff if q < 1.0 else 0.0
        ri = float(np.linalg.norm(sc["abi"]))
        rj = float(np.linalg.norm(sc["abj"]))
        kappa = 1.0 / m + 1.0 / m + ri * ri / I + rj * rj / I
        cnd = cn if (q < 1.0 and wn < 0.0) else 0.0
        pair_rate = kf * kappa + cnd * (2.0 / m)
        inc[i] += pair_rate
        inc[j] += pair_rate
        inc_trans[i] += kf * (2.0 / m)
        inc_trans[j] += kf * (2.0 / m)
        inc_rot[i] += kf * (ri * ri + rj * rj) / I
        inc_rot[j] += kf * (ri * ri + rj * rj) / I
        inc_norm[i] += cnd * (2.0 / m)
        inc_norm[j] += cnd * (2.0 / m)
        pairs[pid] = dict(q=q, N=N, wt=wt, wn=wn, r_eff=r_eff, kf=kf,
                          abi=ri, abj=rj, kappa=kappa, normal_damp=cnd,
                          pair_rate=pair_rate, contact=(q < 1.0))
    lam = max(inc)
    return dict(omega_loc=bounds["omega_loc"], lambda_loc=bounds["lambda_loc"],
                pred_rel_motion=max(float(np.linalg.norm(v[j] - v[i])) for (i, j) in PAIRS),
                Lambda_f=lam, Lambda_components=dict(
                    trans=max(inc_trans), rot=max(inc_rot), norm=max(inc_norm)),
                per_particle=inc, pairs=pairs,
                low_slip_ratio=max((pairs[pid]["N"] * mu / eps) /
                                   max(pairs[pid]["kf"], 1e-300)
                                   for pid in PAIR_IDS if pairs[pid]["N"] > 0.0)
                if any(pairs[pid]["N"] > 0.0 for pid in PAIR_IDS) else 1.0)


def gen_force(u, x, z, c, p):
    v = np.zeros((3, 3))
    w = np.zeros((3, 3))
    for i in range(3):
        v[i] = u[6 * i:6 * i + 3]
        w[i] = u[6 * i + 3:6 * i + 6]
    F = np.zeros((3, 3))
    tau = np.zeros((3, 3))
    for (i, j) in PAIRS:
        sc = ph.stage_contact_pair(x[i], x[j], z[i], z[j], v[i], v[j], w[i], w[j], p, True)
        F[i] += sc["f_d"]
        F[j] -= sc["f_d"]
        tau[i] += sc["tau_i"]
        tau[j] += sc["tau_j"]
    return np.concatenate([np.concatenate([F[i], tau[i]]) for i in range(3)])


def analytic_jacobian(x, z, v, w, c, p):
    kc = constants(p)
    m, I, cn = kc["m"], kc["I"], kc["cn"]
    mu, eps = p["mu"], p["epsilon"]
    J = np.zeros((18, 18))
    for (i, j) in PAIRS:
        sc = ph.stage_contact_pair(x[i], x[j], z[i], z[j], v[i], v[j], w[i], w[j], p, True)
        q = sc["q"]
        n = sc["n"]
        N = sc["n_load"]
        wtv = sc["slip"] - sc["wn"] * n
        wt2 = float(np.dot(wtv, wtv))
        r_eff = math.sqrt(wt2 + eps * eps)
        P = np.eye(3) - np.outer(n, n)
        Dg = mu * N * (P / r_eff - np.outer(wtv, wtv) / (r_eff ** 3))
        cnd = cn if (q < 1.0 and sc["wn"] < 0.0) else 0.0
        dfdw = Dg + cnd * np.outer(n, n)
        L = np.zeros((3, 18))
        ii = 6 * i
        jj = 6 * j
        L[:, ii:ii + 3] = -np.eye(3)
        L[:, ii + 3:ii + 6] = skew(sc["abi"])
        L[:, jj:jj + 3] = np.eye(3)
        L[:, jj + 3:jj + 6] = -skew(sc["abj"])
        J += -L.T @ dfdw @ L
    return J


def fd_jacobian(u, x, z, c, p):
    J = np.zeros((18, 18))
    scale = np.maximum(np.abs(u), 1.0)
    for k in range(18):
        hstep = 1e-7 * float(scale[k])
        up = u.copy()
        um = u.copy()
        up[k] += hstep
        um[k] -= hstep
        J[:, k] = (gen_force(up, x, z, c, p) - gen_force(um, x, z, c, p)) / (2.0 * hstep)
    return J


def mass_scaled(J, p):
    kc = constants(p)
    m, I = kc["m"], kc["I"]
    s = np.zeros(18)
    for i in range(3):
        s[6 * i:6 * i + 3] = 1.0 / math.sqrt(m)
        s[6 * i + 3:6 * i + 6] = 1.0 / math.sqrt(I)
    return (s[:, None] * J) * s[None, :]


def dg_eigs(x, z, v, w, c, p, state_label, t):
    kc = constants(p)
    mu, eps = p["mu"], p["epsilon"]
    rows = []
    for (i, j), pid in zip(PAIRS, PAIR_IDS):
        sc = ph.stage_contact_pair(x[i], x[j], z[i], z[j], v[i], v[j], w[i], w[j], p, True)
        n = sc["n"]
        N = sc["n_load"]
        wtv = sc["slip"] - sc["wn"] * n
        wt2 = float(np.dot(wtv, wtv))
        r_eff = math.sqrt(wt2 + eps * eps)
        P = np.eye(3) - np.outer(n, n)
        Dg = mu * N * (P / r_eff - np.outer(wtv, wtv) / (r_eff ** 3))
        # independent FD of friction force map wrt w (normal damping excluded by construction)
        hstep = 1e-7
        Dg_fd = np.zeros((3, 3))
        for kk in range(3):
            wp = sc["slip"].copy()
            wm = sc["slip"].copy()
            wp[kk] += hstep
            wm[kk] -= hstep
            # perturb surface slip directly through velocities at fixed geometry:
            def fric_only(wvec):
                # build perturbed velocities giving w = wvec at fixed geometry is complex;
                # instead differentiate analytic g(w_t) formula directly from the paper law
                wtn = wvec - np.dot(wvec, n) * n
                return mu * N * wtn / math.sqrt(float(np.dot(wtn, wtn)) + eps * eps)
            Dg_fd[:, kk] = (fric_only(wp) - fric_only(wm)) / (2.0 * hstep)
        ev_an = np.linalg.eigvalsh(Dg)
        ev_fd = np.linalg.eigvalsh(Dg_fd)
        rows.append(dict(state=state_label, t=t, pair=pid, N=N, wt=math.sqrt(wt2),
                         r_eff=r_eff,
                         eig_radial_analytic=mu * N * eps * eps / (r_eff ** 3),
                         eig_transverse_analytic=mu * N / r_eff,
                         eig_min_analytic=float(np.min(ev_an)),
                         eig_max_analytic=float(np.max(ev_an)),
                         eig_min_fd=float(np.min(ev_fd)),
                         eig_max_fd=float(np.max(ev_fd)),
                         max_abs_diff=float(np.max(np.abs(Dg - Dg_fd)))))
    return rows


def main():
    params = json.loads(A002_PARAMS.read_text(encoding="ascii"))
    p = params["physics"]
    case = params["case"]
    c = np.asarray(case["c"], float)
    grids = {int(g["grid"]): g for g in params["grids"]}
    kc = constants(p)
    m, I, cn = kc["m"], kc["I"], kc["cn"]

    # ---- 1. rate profiles on g7 nominal nodes
    g7 = load_nominal(A002_RUNS / "p1_exp5_g7_nominal_states.csv")
    k7 = float(grids[7]["k_max"])
    prof = []
    for idx in range(g7["n"]):
        x, z, v, w = g7["x"][idx], g7["z"][idx], g7["v"][idx], g7["w"][idx]
        nr = node_rates(x, z, v, w, c, p)
        row = dict(t=float(g7["t"][idx]), k_cell=k7,
                   omega_loc=nr["omega_loc"], lambda_loc=nr["lambda_loc"],
                   pred_rel_motion=nr["pred_rel_motion"], Lambda_f=nr["Lambda_f"],
                   Lambda_trans=nr["Lambda_components"]["trans"],
                   Lambda_rot=nr["Lambda_components"]["rot"],
                   Lambda_norm=nr["Lambda_components"]["norm"],
                   k_omega=k7 * nr["omega_loc"], k_lambda=k7 * nr["lambda_loc"],
                   k_Lambda=k7 * nr["Lambda_f"],
                   k_pred_rel=k7 * nr["pred_rel_motion"],
                   low_slip_ratio=nr["low_slip_ratio"])
        for pid in PAIR_IDS:
            d = nr["pairs"][pid]
            row["N_" + pid] = d["N"]
            row["wt_" + pid] = d["wt"]
            row["kf_" + pid] = d["kf"]
            row["rate_" + pid] = d["pair_rate"]
        prof.append(row)
    write_csv_x("data/rate_profile_g7.csv", list(prof[0].keys()), prof)

    # ---- 2. grid summary: node maxima and substep stage scan
    grid_rows = []
    for g in (3, 4, 5, 6, 7):
        k = float(grids[g]["k_max"])
        nm = load_nominal(A002_RUNS / ("p1_exp5_g%d_nominal_states.csv" % g))
        maxL = 0.0
        maxkL = 0.0
        tmax = 0.0
        maxkw = 0.0
        maxkl = 0.0
        for idx in range(nm["n"]):
            nr = node_rates(nm["x"][idx], nm["z"][idx], nm["v"][idx], nm["w"][idx], c, p)
            if nr["Lambda_f"] > maxL:
                maxL = nr["Lambda_f"]
                tmax = float(nm["t"][idx])
            maxkL = max(maxkL, k * nr["Lambda_f"])
            maxkw = max(maxkw, k * nr["omega_loc"])
            maxkl = max(maxkl, k * nr["lambda_loc"])
        subs = read_csv(A002_RUNS / ("p1_exp5_g%d_substeps.csv" % g))
        maxLsub = 0.0
        maxkLsub = 0.0
        tsub = 0.0
        ex = None
        frac = 0
        maxkw_csv = 0.0
        maxkl_csv = 0.0
        for r in subs:
            kk = float(r["k"])
            maxkw_csv = max(maxkw_csv, float(r["k_omega"]), float(r.get("k_omega_post", 0.0) or 0.0))
            maxkl_csv = max(maxkl_csv, float(r["k_lambda"]), float(r.get("k_lambda_post", 0.0) or 0.0))
            rate = 0.0
            for pid in PAIR_IDS:
                q = float(r["q_stage_" + pid])
                d = float(r["d_stage_" + pid])
                wt = float(r["wt_norm_stage_" + pid])
                wn = float(r["wn_stage_" + pid])
                if q < 1.0:
                    s = d / q
                    N = p["K"] * kc["h"] ** 3 * (1.0 - q) / (q ** 3 * s)
                    r_eff = math.sqrt(wt * wt + p["epsilon"] ** 2)
                    kf = p["mu"] * N / r_eff
                    kappa = 2.0 / m + d * d / (2.0 * I)
                    cnd = cn if wn < 0.0 else 0.0
                    rate = max(rate, kf * kappa + cnd * (2.0 / m))
            if rate > maxLsub:
                maxLsub = rate
                tsub = float(r["t_start"]) + 0.5 * kk
                ex = dict(t_start=float(r["t_start"]), k=kk, q_min=float(r["q_stage_min"]),
                          omega_loc=float(r["omega_loc"]), k_omega=float(r["k_omega"]))
            maxkLsub = max(maxkLsub, kk * rate)
            if kk * rate > 0.2:
                frac += 1
        grid_rows.append(dict(
            grid=g, k_cell=k, max_node_Lambda=maxL, t_max_node_Lambda=tmax,
            k_max_node_Lambda=maxkL, max_substep_Lambda=maxLsub, t_max_substep_Lambda=tsub,
            max_substep_k_Lambda=maxkLsub,
            frac_substeps_kL_gt_0p2=frac / float(len(subs)), n_substeps=len(subs),
            max_node_k_omega=maxkw, max_node_k_lambda=maxkl,
            max_substep_k_omega_csv=maxkw_csv, max_substep_k_lambda_csv=maxkl_csv))
    write_csv_x("data/screen_rates_by_grid.csv", list(grid_rows[0].keys()), grid_rows)

    # ---- 3. Jacobian analytic vs finite difference at selected states
    labels = {}
    labels["t0"] = 0
    idx_29 = int(np.argmin(np.abs(g7["t"] - 2.9296875e-5)))
    labels["t_2.93e-5"] = idx_29
    # node with minimum slip magnitude on any pair
    best = 1e9
    idx_low = 0
    for idx in range(g7["n"]):
        nr = node_rates(g7["x"][idx], g7["z"][idx], g7["v"][idx], g7["w"][idx], c, p)
        wmin = min(nr["pairs"][pid]["wt"] for pid in PAIR_IDS)
        if wmin < best:
            best = wmin
            idx_low = idx
    labels["min_slip"] = idx_low
    jrows = []
    eig_rows = []
    for lab, idx in labels.items():
        x, z, v, w = g7["x"][idx], g7["z"][idx], g7["v"][idx], g7["w"][idx]
        u = np.concatenate([np.concatenate([v[i], w[i]]) for i in range(3)])
        Ja = analytic_jacobian(x, z, v, w, c, p)
        Jf = fd_jacobian(u, x, z, c, p)
        diff = Ja - Jf
        rel = float(np.linalg.norm(diff) / max(np.linalg.norm(Jf), 1e-300))
        Js = mass_scaled(Jf, p)
        ev = np.linalg.eigvalsh(Js)
        spec = float(np.max(np.abs(ev)))
        nr = node_rates(x, z, v, w, c, p)
        jrows.append(dict(
            state=lab, t=float(g7["t"][idx]), fd_frob=float(np.linalg.norm(Jf)),
            analytic_frob=float(np.linalg.norm(Ja)), rel_frob_diff=rel,
            max_abs_diff=float(np.max(np.abs(diff))),
            spectral_norm_mass_scaled=spec,
            most_negative_eig=float(np.min(ev)), least_eig=float(np.max(ev)),
            Lambda_f_bound=nr["Lambda_f"],
            bound_over_spectral=nr["Lambda_f"] / spec if spec > 0 else None,
            k7_times_spectral=k7 * spec,
            k7_times_Lambda=k7 * nr["Lambda_f"],
            omega_loc=nr["omega_loc"], lambda_loc=nr["lambda_loc"],
            k7_times_omega=k7 * nr["omega_loc"], k7_times_lambda=k7 * nr["lambda_loc"]))
        eig_rows.extend(dg_eigs(x, z, v, w, c, p, lab, float(g7["t"][idx])))
    write_csv_x("data/jacobian_check.csv", list(jrows[0].keys()), jrows)
    write_csv_x("data/dg_eigen_check.csv", list(eig_rows[0].keys()), eig_rows)

    # ---- 4. figures
    ts = [r["t"] for r in prof]
    figs = []
    svgplot.write_plot(
        "data/figures/fig_rate_scales_g7.svg",
        "T009 a008: local rate scales on g7 nodes (log y)",
        "t (s)", "rate (1/s)",
        [dict(label="Lambda_f friction+spin", xs=ts, ys=[r["Lambda_f"] for r in prof]),
         dict(label="omega_loc elastic", xs=ts, ys=[r["omega_loc"] for r in prof]),
         dict(label="lambda_loc internal z", xs=ts, ys=[r["lambda_loc"] for r in prof])],
        logy=True, xlim=(0.0, 0.005))
    figs.append("data/figures/fig_rate_scales_g7.svg")
    # substep k*Lambda for g7
    subs = read_csv(A002_RUNS / "p1_exp5_g7_substeps.csv")
    xs = []
    ys = []
    for r in subs:
        kk = float(r["k"])
        rate = 0.0
        for pid in PAIR_IDS:
            q = float(r["q_stage_" + pid])
            d = float(r["d_stage_" + pid])
            wt = float(r["wt_norm_stage_" + pid])
            wn = float(r["wn_stage_" + pid])
            if q < 1.0:
                s = d / q
                N = p["K"] * kc["h"] ** 3 * (1.0 - q) / (q ** 3 * s)
                r_eff = math.sqrt(wt * wt + p["epsilon"] ** 2)
                kf = p["mu"] * N / r_eff
                kappa = 2.0 / m + d * d / (2.0 * I)
                cnd = cn if wn < 0.0 else 0.0
                rate = max(rate, kf * kappa + cnd * (2.0 / m))
        xs.append(float(r["t_start"]) + 0.5 * kk)
        ys.append(kk * rate)
    svgplot.write_plot(
        "data/figures/fig_substep_k_lambda_g7.svg",
        "T009 a008: accepted g7 substeps k*Lambda_f (log y)",
        "t (s)", "k * Lambda_f",
        [dict(label="k*Lambda_f g7", xs=xs, ys=ys, width=1.0)],
        logy=True, xlim=(0.0, 0.001), hlines=[0.2])
    figs.append("data/figures/fig_substep_k_lambda_g7.svg")

    summary = dict(task="T009", attempt="a008", part="Part 4 time-step control audit",
                   constants=dict(m=m, I=I, cn=cn, mu=p["mu"], epsilon=p["epsilon"]),
                   grids=grid_rows, jacobian=jrows, dg_eigen=eig_rows[:12],
                   selected_states={k: float(g7["t"][v]) for k, v in labels.items()},
                   peak_profile=dict(
                       max_Lambda=max(prof, key=lambda r: r["Lambda_f"])["Lambda_f"],
                       t_max_Lambda=max(prof, key=lambda r: r["Lambda_f"])["t"],
                       max_k_Lambda=max(r["k_Lambda"] for r in prof),
                       max_k_omega=max(r["k_omega"] for r in prof),
                       max_k_lambda=max(r["k_lambda"] for r in prof),
                       min_wt=min(min(r["wt_" + pid] for pid in PAIR_IDS) for r in prof)),
                   files=["data/rate_profile_g7.csv", "data/screen_rates_by_grid.csv",
                          "data/jacobian_check.csv", "data/dg_eigen_check.csv"] + figs)
    write_json_x("data/rate_summary.json", summary)
    print("AUDIT_DONE rows", len(prof), "grid rows", len(grid_rows))
    for r in grid_rows:
        print("GRID %d k %.4g maxkL %.3g maxsubkL %.3g frac>0.2 %.3f maxkw %.4g maxkl %.4g" % (
            r["grid"], r["k_cell"], r["k_max_node_Lambda"], r["max_substep_k_Lambda"],
            r["frac_substeps_kL_gt_0p2"], r["max_node_k_omega"], r["max_node_k_lambda"]))
    for r in jrows:
        print("JAC", r["state"], "t %.4g rel_diff %.2e spec %.3e Lambda %.3e ratio %.3f k7spec %.3f k7Lambda %.3f k7omega %.4f k7lambda %.5f" % (
            r["t"], r["rel_frob_diff"], r["spectral_norm_mass_scaled"], r["Lambda_f_bound"],
            r["bound_over_spectral"], r["k7_times_spectral"], r["k7_times_Lambda"],
            r["k7_times_omega"], r["k7_times_lambda"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
