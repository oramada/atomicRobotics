"""T007 a001 Part 1: observation-only Newton trace and fixed-branch diagnosis.

Imports T006 a005 src/dg_solver.py directly (sha256 verified) for all physics.
Original solver arithmetic is never modified for production/baseline runs.
Fixed-branch residuals are DIAGNOSTIC ONLY and checked for self-consistency.
"""
import sys
sys.dont_write_bytecode = True

import csv
import json
import math
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common_a001 import T006_ROOT, attempt_root, load_t006_cases, load_t006_dg, load_t006_settings, write_csv_x, write_json_x


def residual_raw_fixed(Y, ctx, b_fix, dg):
    vb0, vb1, wb0, wb1, zb0, zb1 = dg.unpack_Y(Y)
    k = ctx["k"]
    x0p = ctx["x0m"] + k * vb0
    x1p = ctx["x1m"] + k * vb1
    x0b = 0.5 * (ctx["x0m"] + x0p)
    x1b = 0.5 * (ctx["x1m"] + x1p)
    z0p = 2.0 * zb0 - ctx["z0m"]
    z1p = 2.0 * zb1 - ctx["z1m"]
    d_plus = float(np.linalg.norm(x1p - x0p))
    settings = ctx["settings"]
    dg_res = dg.discrete_grad_pair(ctx["d_minus"], d_plus, ctx["z0m"], z0p, ctx["z1m"], z1p,
                                   ctx["b0"], ctx["b1"], ctx["p"], settings)
    g = dg_res["g"]
    a_plus = x1p - x0p
    a_minus = ctx["x1m"] - ctx["x0m"]
    n_bar = (a_plus + a_minus) / (d_plus + ctx["d_minus"])
    fc0 = g[0] * n_bar
    fc1 = -fc0
    sc = dg.stage_contact(x0b, x1b, zb0, zb1, vb0, vb1, wb0, wb1, ctx["case"]["c"], ctx["p"],
                          ctx["dissipation_enabled"])
    p = ctx["p"]
    c = ctx["case"]["c"]
    h = p["h"]
    cn = 0.5 * h * h * math.sqrt(p["rho"] * p["K"])
    mu = p["mu"]
    wn = sc["wn"]
    n = sc["n"]
    wt = sc["slip"] - wn * n
    wt2 = float(np.dot(wt, wt))
    n_load = sc["n_load"]
    # EXACT same arithmetic as dg_solver.stage_contact lines 130-133, only indicator replaced
    f_d = (-cn * max(0.0, -wn) * float(b_fix)) * n
    f_d = f_d + (mu * n_load / math.sqrt(wt2 + p["epsilon"] ** 2)) * wt
    tau0 = np.cross(sc["ab0"], f_d)
    tau1 = np.cross(sc["ab1"], (-f_d))
    if not ctx["dissipation_enabled"]:
        f_d = np.zeros(3)
        tau0 = np.zeros(3)
        tau1 = np.zeros(3)
    f0 = fc0 + f_d
    f1 = fc1 - f_d
    m, I, vol = ctx["m"], ctx["I"], ctx["vol"]
    rv0 = m * 2.0 * (vb0 - ctx["v0m"]) - k * f0
    rv1 = m * 2.0 * (vb1 - ctx["v1m"]) - k * f1
    rw0 = I * 2.0 * (wb0 - ctx["w0m"]) - k * tau0
    rw1 = I * 2.0 * (wb1 - ctx["w1m"]) - k * tau1
    rz0 = (vol * c[0][2]) * 2.0 * (zb0 - ctx["z0m"]) / k + g[1] + vol * c[0][3] * zb0 - ctx["p_bar"][0]
    rz1 = (vol * c[1][2]) * 2.0 * (zb1 - ctx["z1m"]) / k + g[2] + vol * c[1][3] * zb1 - ctx["p_bar"][1]
    raw = np.concatenate([rv0, rv1, rw0, rw1, np.array([rz0, rz1])])
    internal = dict(dg=dg_res, n_bar=n_bar, fc0=fc0, fc1=fc1, sc=sc, x0p=x0p, x1p=x1p,
                    x0b=x0b, x1b=x1b, z0p=z0p, z1p=z1p, d_plus=d_plus, f_d=f_d, tau0=tau0, tau1=tau1)
    return raw, internal


def scaled_residual_fixed(Y, ctx, b_fix, dg):
    raw, internal = residual_raw_fixed(Y, ctx, b_fix, dg)
    k, m, I = ctx["k"], ctx["m"], ctx["I"]
    vs, ws = ctx["v_scale"], ctx["w_scale"]
    vol = ctx["vol"]
    c = ctx["case"]["c"]
    r = np.empty(14)
    s_f = m * vs
    s_t = I * ws
    s_z0 = 2.0 * vol * c[0][2] / k
    s_z1 = 2.0 * vol * c[1][2] / k
    r[0:3] = raw[0:3] / s_f
    r[3:6] = raw[3:6] / s_f
    r[6:9] = raw[6:9] / s_t
    r[9:12] = raw[9:12] / s_t
    r[12] = raw[12] / s_z0
    r[13] = raw[13] / s_z1
    return r, internal


def res_fn_for(b_fix, dg):
    if b_fix is None:
        return lambda Y, ctx: dg.scaled_residual(Y, ctx)
    return lambda Y, ctx: scaled_residual_fixed(Y, ctx, b_fix, dg)


def geom_from_Y(Y, ctx, dg):
    vb0, vb1, wb0, wb1, zb0, zb1 = dg.unpack_Y(Y)
    k = ctx["k"]
    x0p = ctx["x0m"] + k * vb0
    x1p = ctx["x1m"] + k * vb1
    x0b = 0.5 * (ctx["x0m"] + x0p)
    x1b = 0.5 * (ctx["x1m"] + x1p)
    z0p = 2.0 * zb0 - ctx["z0m"]
    z1p = 2.0 * zb1 - ctx["z1m"]
    q_stage = dg.stage_q_from_arrays(x0b, x1b, zb0, zb1, ctx["p"])
    q_post = dg.stage_q_from_arrays(x0p, x1p, z0p, z1p, ctx["p"])
    return q_stage, q_post


def point_summary(Y, ctx, dg, tag_label, b_fix=None):
    q_pre = dg.stage_q_from_arrays(ctx["x0m"], ctx["x1m"], ctx["z0m"], ctx["z1m"], ctx["p"])
    q_stage, q_post = geom_from_Y(Y, ctx, dg)
    sc = dg.stage_contact(0.5 * (ctx["x0m"] + (ctx["x0m"] + ctx["k"] * Y[0:3])),
                          0.5 * (ctx["x1m"] + (ctx["x1m"] + ctx["k"] * Y[3:6])),
                          float(Y[12]), float(Y[13]), Y[0:3], Y[3:6], Y[6:9], Y[9:12],
                          ctx["case"]["c"], ctx["p"], ctx["dissipation_enabled"])
    if b_fix is None:
        r_scaled, raw_int = dg.scaled_residual(Y, ctx)
        raw, _ = dg.residual_raw(Y, ctx)
    else:
        r_scaled, intl = scaled_residual_fixed(Y, ctx, b_fix, dg)
        raw, _ = residual_raw_fixed(Y, ctx, b_fix, dg)
        raw_int = intl
    fc0 = raw_int["fc0"]
    n = sc["n"]
    wn = sc["wn"]
    p = ctx["p"]
    cn = 0.5 * p["h"] * p["h"] * math.sqrt(p["rho"] * p["K"])
    b_ind = float(b_fix) if b_fix is not None else (1.0 if sc["q"] < 1.0 else 0.0)
    f_dn = (-cn * max(0.0, -wn) * b_ind) * n
    f_dt = raw_int["sc"]["f_d"] - f_dn if b_fix is None else (raw_int["f_d"] - f_dn)
    tau0 = raw_int.get("tau0") if "tau0" in raw_int else np.zeros(3)
    groups = {}
    raw_groups = {}
    for name, sl in (("mom0", slice(0, 3)), ("mom1", slice(3, 6)), ("spin0", slice(6, 9)),
                     ("spin1", slice(9, 12)), ("resp", slice(12, 14))):
        rv = r_scaled[sl]
        groups[name + "_l2"] = float(np.linalg.norm(rv))
        groups[name + "_max"] = float(np.max(np.abs(rv)))
        rv_raw = raw[sl]
        raw_groups[name + "_raw_l2"] = float(np.linalg.norm(rv_raw))
        raw_groups[name + "_raw_max"] = float(np.max(np.abs(rv_raw)))
    out = dict(
        q_pre=float(q_pre), q_stage=float(q_stage), q_post=float(q_post),
        d_stage=float(sc["d"]), s_stage=float(sc["s"]),
        damping_on=bool(sc["q"] < 1.0) if b_fix is None else bool(b_fix),
        branch_match_original=bool((sc["q"] < 1.0) == (b_fix if b_fix is not None else (sc["q"] < 1.0))),
        wn=float(wn), approach_speed=float(-wn), wt_norm=float(sc["wt_norm"]),
        n_load=float(sc["n_load"]),
        fc0=[float(v) for v in fc0], fc0_norm=float(np.linalg.norm(fc0)),
        f_dn=[float(v) for v in f_dn], f_dn_norm=float(np.linalg.norm(f_dn)),
        f_dt=[float(v) for v in f_dt], f_dt_norm=float(np.linalg.norm(f_dt)),
        l2_r_scaled=float(np.linalg.norm(r_scaled)), max_abs_r_scaled=float(np.max(np.abs(r_scaled))),
        Y=[float(v) for v in Y], label=tag_label,
    )
    out.update(groups)
    out.update(raw_groups)
    return out, r_scaled


def compute_J_fd(Y, r, ctx, res_fn, fd_rel, fd_floor, dg):
    J = np.zeros((14, 14))
    h_list = []
    q_base = geom_from_Y(Y, ctx, dg)[0] < 1.0
    cross_cols = []
    for j in range(14):
        h_j = fd_rel * max(abs(float(Y[j])), fd_floor)
        Yj = Y.copy()
        Yj[j] += h_j
        rj, _ = res_fn(Yj, ctx)
        J[:, j] = (rj - r) / h_j
        h_list.append(float(h_j))
        q_pert = geom_from_Y(Yj, ctx, dg)[0] < 1.0
        if q_pert != q_base:
            cross_cols.append(j)
    try:
        sv = np.linalg.svd(J, compute_uv=False)
        smin = float(sv[-1])
        smax = float(sv[0])
        cond2 = float(smax / smin) if smin > 0.0 else float("inf")
    except np.linalg.LinAlgError:
        smin, smax, cond2 = 0.0, float("inf"), float("inf")
    return J, dict(h_list=h_list, fd_cross_cols=cross_cols, fd_n_cross=len(cross_cols),
                   sigma_min=smin, sigma_max=smax, cond_2=cond2)


def trace_newton(ctx, dg, b_fix=None, max_iter=None, max_ls=None, seed_Y=None, verbose=True, tag=""):
    settings = ctx["settings"]
    tol = settings["newton_tol"]
    mi = int(settings["newton_max_iter"] if max_iter is None else max_iter)
    mls = int(settings["newton_max_linesearch"] if max_ls is None else max_ls)
    fd_rel = settings["newton_fd_rel"]
    fd_floor = settings["newton_fd_floor"]
    if seed_Y is None:
        Y = np.concatenate([ctx["v0m"], ctx["v1m"], ctx["w0m"], ctx["w1m"],
                            np.array([ctx["z0m"], ctx["z1m"]])]).astype(float)
    else:
        Y = np.array(seed_Y, dtype=float).copy()
    res_fn = res_fn_for(b_fix, dg)
    r, internal = res_fn(Y, ctx)
    nrm = float(np.linalg.norm(r))
    iters = 0
    reason = "max_iter"
    iter_logs = []
    trial_logs = []
    last_J_info = None
    last_step = None
    prev_branch = None
    n_branch_flips_accepted = 0
    for it in range(1, mi + 1):
        max_r = float(np.max(np.abs(r)))
        if not np.isfinite(max_r):
            reason = "nonfinite_residual"
            break
        if max_r <= tol:
            reason = "converged"
            break
        iters = it
        ps, r_check = point_summary(Y, ctx, dg, f"it_{it}_start", b_fix=b_fix)
        cur_branch = ps["damping_on"] if b_fix is None else (ps["q_stage"] < 1.0)
        J, jinfo = compute_J_fd(Y, r, ctx, res_fn, fd_rel, fd_floor, dg)
        last_J_info = jinfo
        try:
            step = np.linalg.solve(J, -r)
        except np.linalg.LinAlgError:
            reason = "singular_jacobian"
            break
        if not np.all(np.isfinite(step)):
            reason = "nonfinite_newton_step"
            break
        last_step = step.copy()
        alpha = 1.0
        accepted = False
        ls_trials_this = 0
        rej_branch_cross = 0
        nrm_before = nrm
        for _ls in range(mls + 1):
            Y_try = Y + alpha * step
            r_try, int_try = res_fn(Y_try, ctx)
            nrm_try = float(np.linalg.norm(r_try))
            max_try = float(np.max(np.abs(r_try))) if np.isfinite(nrm_try) else float("inf")
            armijo_bound = (1.0 - 1e-4 * alpha) * nrm
            ok = (np.isfinite(nrm_try) and nrm_try < armijo_bound) or max_try <= tol
            qs_try, qp_try = geom_from_Y(Y_try, ctx, dg)
            branch_try = (qs_try < 1.0) if b_fix is None else (qs_try < 1.0)
            ls_trials_this += 1
            if not ok and branch_try != cur_branch:
                rej_branch_cross += 1
            decision = "rejected"
            if ok:
                if max_try <= tol and not (np.isfinite(nrm_try) and nrm_try < armijo_bound):
                    decision = "accepted_maxtol"
                else:
                    decision = "accepted_armijo"
            if verbose:
                sc_try = dg.stage_contact(
                    0.5 * (ctx["x0m"] + (ctx["x0m"] + ctx["k"] * Y_try[0:3])),
                    0.5 * (ctx["x1m"] + (ctx["x1m"] + ctx["k"] * Y_try[3:6])),
                    float(Y_try[12]), float(Y_try[13]), Y_try[0:3], Y_try[3:6], Y_try[6:9], Y_try[9:12],
                    ctx["case"]["c"], ctx["p"], ctx["dissipation_enabled"])
            if verbose:
                trial_logs.append(dict(
                    tag=tag, b_fix=(-1 if b_fix is None else b_fix), it=it, ls_index=_ls,
                    alpha=float(alpha), q_stage=float(qs_try), q_post=float(qp_try),
                    trial_branch_contact=bool(qs_try < 1.0), start_branch_contact=bool(cur_branch),
                    branch_differs_from_start=bool(branch_try != cur_branch),
                    wn=float(sc_try["wn"]), wt_norm=float(sc_try["wt_norm"]),
                    nrm_before=float(nrm_before), nrm_try=float(nrm_try), max_try=float(max_try),
                    armijo_bound=float(armijo_bound), accepted=bool(ok),
                    rejection_reason=("accepted_maxtol" if (ok and decision == "accepted_maxtol") else ("accepted_armijo" if ok else ("nonfinite_residual" if not np.isfinite(nrm_try) else "armijo_not_satisfied"))),
                ))
            if ok:
                Y, r, internal, nrm = Y_try, r_try, int_try, nrm_try
                accepted = True
                break
            alpha *= 0.5
        if verbose or it <= 3:
            ps_after, _ = point_summary(Y, ctx, dg, f"it_{it}_end", b_fix=b_fix)
            iter_logs.append(dict(
                tag=tag, b_fix=(-1 if b_fix is None else b_fix), it=it, accepted=bool(accepted),
                max_abs_r_before=float(max_r), l2_r_before=float(nrm_before),
                max_abs_r_after=float(ps_after["max_abs_r_scaled"]), l2_r_after=float(ps_after["l2_r_scaled"]),
                q_stage_start=float(ps["q_stage"]), q_stage_end=float(ps_after["q_stage"]),
                branch_start=bool(cur_branch), branch_end=bool(ps_after["q_stage"] < 1.0),
                branch_changed_this_iter=bool((ps_after["q_stage"] < 1.0) != cur_branch),
                wn_start=float(ps["wn"]), wt_norm_start=float(ps["wt_norm"]),
                f_dn_norm_start=float(ps["f_dn_norm"]), f_dt_norm_start=float(ps["f_dt_norm"]),
                fc0_norm_start=float(ps["fc0_norm"]),
                mom0_l2_start=float(ps["mom0_l2"]), mom1_l2_start=float(ps["mom1_l2"]),
                spin0_l2_start=float(ps["spin0_l2"]), spin1_l2_start=float(ps["spin1_l2"]),
                resp_l2_start=float(ps["resp_l2"]), resp_max_start=float(ps["resp_max"]),
                mom0_max_start=float(ps["mom0_max"]), mom1_max_start=float(ps["mom1_max"]),
                spin0_max_start=float(ps["spin0_max"]), spin1_max_start=float(ps["spin1_max"]),
                step_norm=float(np.linalg.norm(step)), step_max=float(np.max(np.abs(step))),
                alpha_last=float(alpha), n_ls_trials=ls_trials_this, n_rej_crossing_branch=rej_branch_cross,
                cond_2=jinfo["cond_2"], sigma_min=jinfo["sigma_min"], sigma_max=jinfo["sigma_max"],
                fd_n_cross=jinfo["fd_n_cross"], fd_cross_cols=jinfo["fd_cross_cols"],
            ))
        if not accepted:
            reason = "linesearch_failed"
            break
        end_branch = (geom_from_Y(Y, ctx, dg)[0] < 1.0)
        if prev_branch is not None and end_branch != prev_branch:
            n_branch_flips_accepted += 1
        prev_branch = end_branch
    else:
        iters = mi

    max_r_final = float(np.max(np.abs(r))) if np.all(np.isfinite(r)) else float("inf")
    if max_r_final <= tol:
        converged = True
        reason = "converged"
    else:
        converged = False
    summary_ps, _ = point_summary(Y, ctx, dg, "final", b_fix=b_fix)
    return dict(converged=converged, reason=reason, Y=Y, n_iter=iters,
                scaled_resid=max_r_final, l2_resid=float(np.linalg.norm(r)),
                final_ps=summary_ps, iter_logs=iter_logs, trial_logs=trial_logs,
                last_J_info=last_J_info, last_step=last_step,
                n_branch_flips_accepted=n_branch_flips_accepted)


def find_segment_q1_jumps(P0, P1, ctx, dg, n_scan=200, n_bisect=60):
    P0 = np.asarray(P0, dtype=float)
    P1 = np.asarray(P1, dtype=float)
    def g(s):
        Y = P0 + s * (P1 - P0)
        return geom_from_Y(Y, ctx, dg)[0] - 1.0
    grid = np.linspace(0.0, 1.0, n_scan + 1)
    vals = [g(float(s)) for s in grid]
    jumps = []
    for i in range(n_scan):
        ga, gb = vals[i], vals[i + 1]
        if (ga < 0.0 <= gb) or (gb < 0.0 <= ga):
            lo, hi = float(grid[i]), float(grid[i + 1])
            for _ in range(n_bisect):
                mid = 0.5 * (lo + hi)
                gm = g(mid)
                # maintain lo as g<0 side and hi as g>=0 side
                if gm < 0.0:
                    lo = mid
                else:
                    hi = mid
            Ylo = P0 + lo * (P1 - P0)
            Yhi = P0 + hi * (P1 - P0)
            r_lo, _ = dg.scaled_residual(Ylo, ctx)
            r_hi, _ = dg.scaled_residual(Yhi, ctx)
            Ymid = 0.5 * (Ylo + Yhi)
            rb1, _ = scaled_residual_fixed(Ymid, ctx, 1, dg)
            rb0, _ = scaled_residual_fixed(Ymid, ctx, 0, dg)
            jumps.append(dict(
                s_lo=lo, s_hi=hi, q_stage_lo=geom_from_Y(Ylo, ctx, dg)[0],
                q_stage_hi=geom_from_Y(Yhi, ctx, dg)[0],
                l2_r_lo=float(np.linalg.norm(r_lo)), l2_r_hi=float(np.linalg.norm(r_hi)),
                max_r_lo=float(np.max(np.abs(r_lo))), max_r_hi=float(np.max(np.abs(r_hi))),
                jump_l2=float(np.linalg.norm(r_lo - r_hi)),
                jump_max=float(np.max(np.abs(r_lo - r_hi))),
                jump_mom_l2=float(np.linalg.norm((r_lo - r_hi)[0:6])),
                jump_spin_l2=float(np.linalg.norm((r_lo - r_hi)[6:12])),
                jump_resp_l2=float(np.linalg.norm((r_lo - r_hi)[12:14])),
                toggle_jump_l2_at_mid=float(np.linalg.norm(rb1 - rb0)),
                toggle_jump_max_at_mid=float(np.max(np.abs(rb1 - rb0))),
            ))
    return jumps


def main():
    t_wall0 = time.perf_counter()
    root = attempt_root()
    dg, a001p = load_t006_dg()
    cases_j = load_t006_cases()
    p, settings, gates = load_t006_settings()
    p1p = a001p["part1"]

    # Verify code hash of this file vs frozen params/code_hashes if present is handled by runner tests.

    all_iter_rows = []
    all_trial_rows = []
    all_fd_rows = []
    all_root_rows = []
    all_orig_seed_rows = []
    all_ladder_rows = []
    case_reports = {}
    recon_all_ok = True
    trace_identical_all = True

    # Verify fixed-branch residual identity on random and stage points once
    ident_checks = []
    case_j_dn = cases_j["drive_near"]
    st0_j = case_j_dn["initial_state"]
    for dt_test in (0.001,):
        case_rt = dg.make_runtime_case(case_j_dn, dt_test)
        rng = np.random.default_rng(20261224)
        st_test = {"x": (np.array(st0_j["x"][0]), np.array(st0_j["x"][1])),
                   "v": (np.array(st0_j["v"][0]), np.array(st0_j["v"][1])),
                   "w": (np.array(st0_j["w"][0]), np.array(st0_j["w"][1])),
                   "z": tuple(st0_j["z"])}
        ctx_test = dg.make_context(st_test, dt_test, 0.017, case_rt, p, settings)
        ctx_test["settings"] = settings
        for _ in range(200):
            Yr = np.concatenate([ctx_test["v0m"], ctx_test["v1m"], ctx_test["w0m"], ctx_test["w1m"],
                                 [ctx_test["z0m"], ctx_test["z1m"]]]).astype(float)
            Yr += rng.normal(0.0, 0.01, size=14) * np.array([0.05] * 6 + [0.5] * 6 + [0.01] * 2)
            qs = geom_from_Y(Yr, ctx_test, dg)[0]
            b_ind = 1 if qs < 1.0 else 0
            r_orig, _ = dg.scaled_residual(Yr, ctx_test)
            r_fix, _ = scaled_residual_fixed(Yr, ctx_test, b_ind, dg)
            ident_checks.append(float(np.max(np.abs(r_orig - r_fix))))
    max_ident_err = max(ident_checks)
    write_json_x("data/part1_identity_selftest.json", dict(
        description="When b_fix equals actual (q_stage<1), fixed-branch scaled residual equals original T006 scaled residual",
        n_samples=len(ident_checks), max_abs_diff=max_ident_err, pass_tol=1e-12,
        passed=bool(max_ident_err <= 1e-12)))
    if max_ident_err > 1e-12:
        raise SystemExit("fixed-branch residual identity check failed")

    for cinfo in p1p["cases"]:
        tag = cinfo["tag"]
        case_id = cinfo["case_id"]
        dt_nom = float(cinfo["dt_nom"])
        tdir = T006_ROOT / "data" / "trajectories"
        with open(tdir / f"{tag}_summary_core.json", "r", encoding="ascii") as fh:
            summ_core = json.load(fh)
        fd_t006 = summ_core["failure_detail"]
        k_fail = float(fd_t006["k"])
        t_start = float(fd_t006["t_start"])

        with open(tdir / f"{tag}_trajectory.csv", "r", encoding="ascii", newline="") as fh:
            tr_rows = list(csv.DictReader(fh))
        matches = [r for r in tr_rows if abs(float(r["t"]) - t_start) <= p1p["reconstruction"]["state_time_match_tol"]]
        last_row = matches[-1]
        x0 = np.array([float(last_row["x0_0"]), float(last_row["x0_1"]), float(last_row["x0_2"])])
        x1 = np.array([float(last_row["x1_0"]), float(last_row["x1_1"]), float(last_row["x1_2"])])
        v0 = np.array([float(last_row["v0_0"]), float(last_row["v0_1"]), float(last_row["v0_2"])])
        v1 = np.array([float(last_row["v1_0"]), float(last_row["v1_1"]), float(last_row["v1_2"])])
        w0 = np.array([float(last_row["w0_0"]), float(last_row["w0_1"]), float(last_row["w0_2"])])
        w1 = np.array([float(last_row["w1_0"]), float(last_row["w1_1"]), float(last_row["w1_2"])])
        z0, z1 = float(last_row["z0"]), float(last_row["z1"])
        state_start = dict(x=(x0, x1), v=(v0, v1), w=(w0, w1), z=(z0, z1))

        case_rt = dg.make_runtime_case(case_j_dn if case_id == "drive_near" else load_t006_cases()[case_id], dt_nom)
        ctx = dg.make_context(state_start, k_fail, t_start, case_rt, p, settings)
        ctx["settings"] = settings

        q_pre_recon = dg.stage_q_from_state(state_start, p)
        q_pre_err = abs(q_pre_recon - float(fd_t006["q_pre"]))
        unmod = dg.solve_newton(ctx)
        u_resid_err = abs(float(unmod["scaled_resid"]) - float(fd_t006["scaled_resid"]))
        recon_ok = (unmod["converged"] is False
                    and unmod["reason"] == p1p["reconstruction"]["unmodified_reason_must_equal"]
                    and q_pre_err <= p1p["reconstruction"]["q_pre_match_tol"]
                    and u_resid_err <= p1p["reconstruction"]["unmodified_scaled_resid_abs_tol"])
        recon_all_ok = recon_all_ok and recon_ok

        # Observation-only verbose trace (original b_fix=None)
        tr = trace_newton(ctx, dg, b_fix=None, verbose=True, tag=tag)
        Y_diff_exact = bool(np.array_equal(tr["Y"], unmod["Y"]))
        trace_identical = (tr["converged"] == unmod["converged"] and tr["reason"] == unmod["reason"]
                           and tr["n_iter"] == unmod["n_iter"] and Y_diff_exact
                           and tr["scaled_resid"] == unmod["scaled_resid"])
        trace_identical_all = trace_identical_all and trace_identical

        all_iter_rows.extend(tr["iter_logs"])
        all_trial_rows.extend(tr["trial_logs"])

        # Per-iteration same-point exact branch toggle jump at accepted/start Y of each verbose iteration
        toggle_jumps = []
        Y_walk = np.concatenate([ctx["v0m"], ctx["v1m"], ctx["w0m"], ctx["w1m"],
                                 np.array([ctx["z0m"], ctx["z1m"]])]).astype(float)
        # Also measure toggle jump along line-search trial points from trial logs Y? We logged q not Y in CSV, so
        # reconstruct trial Y from iter logs is not stored there; use trace iter Y stored below via re-trace hook:
        # simpler: toggle jump at Y_init, final Y, and segment crossings covers exact jump.
        rb1_0, _ = scaled_residual_fixed(tr["Y"], ctx, 1, dg)
        rb0_0, _ = scaled_residual_fixed(tr["Y"], ctx, 0, dg)
        y_init = np.concatenate([ctx["v0m"], ctx["v1m"], ctx["w0m"], ctx["w1m"],
                                 np.array([ctx["z0m"], ctx["z1m"]])]).astype(float)
        rb1_i, _ = scaled_residual_fixed(y_init, ctx, 1, dg)
        rb0_i, _ = scaled_residual_fixed(y_init, ctx, 0, dg)

        # Segment q=1 crossings: Y_init -> Y_last, and Y_last -> Y_last + last_step
        jumps_init_to_last = find_segment_q1_jumps(y_init, tr["Y"], ctx, dg, n_bisect=p1p["trace"]["jump_bisection_steps"])
        jumps_along_step = []
        if tr["last_step"] is not None:
            jumps_along_step = find_segment_q1_jumps(tr["Y"], tr["Y"] + tr["last_step"], ctx, dg,
                                                     n_bisect=p1p["trace"]["jump_bisection_steps"])

        # FD sensitivity at initial Y and final Y
        base_J0, base_info0 = compute_J_fd(y_init, dg.scaled_residual(y_init, ctx)[0], ctx,
                                           res_fn_for(None, dg), settings["newton_fd_rel"], settings["newton_fd_floor"], dg)
        for fd_r in p1p["trace"]["fd_rel_sensitivity_values"]:
            Jr, jir = compute_J_fd(y_init, dg.scaled_residual(y_init, ctx)[0], ctx,
                                   res_fn_for(None, dg), fd_r, settings["newton_fd_floor"], dg)
            relF = float(np.linalg.norm(Jr - base_J0) / max(np.linalg.norm(base_J0), 1e-300))
            all_fd_rows.append(dict(tag=tag, point="Y_init", fd_rel=fd_r, rel_frob_diff_from_base=relF,
                                    fd_n_cross=jir["fd_n_cross"], fd_cross_cols=jir["fd_cross_cols"],
                                    cond_2=jir["cond_2"], sigma_min=jir["sigma_min"]))
        base_Jf, base_infof = compute_J_fd(tr["Y"], dg.scaled_residual(tr["Y"], ctx)[0], ctx,
                                           res_fn_for(None, dg), settings["newton_fd_rel"], settings["newton_fd_floor"], dg)
        for fd_r in p1p["trace"]["fd_rel_sensitivity_values"]:
            Jr, jir = compute_J_fd(tr["Y"], dg.scaled_residual(tr["Y"], ctx)[0], ctx,
                                   res_fn_for(None, dg), fd_r, settings["newton_fd_floor"], dg)
            relF = float(np.linalg.norm(Jr - base_Jf) / max(np.linalg.norm(base_Jf), 1e-300))
            all_fd_rows.append(dict(tag=tag, point="Y_last", fd_rel=fd_r, rel_frob_diff_from_base=relF,
                                    fd_n_cross=jir["fd_n_cross"], fd_cross_cols=jir["fd_cross_cols"],
                                    cond_2=jir["cond_2"], sigma_min=jir["sigma_min"]))

        # Local single-step halving ladder from FROZEN state_start (n=0..20)
        ladder_results = {}
        for n in range(p1p["local_halving_ladder"]["max_n"] + 1):
            kn = k_fail / (2.0 ** n)
            ctx_n = dg.make_context(state_start, kn, t_start, case_rt, p, settings)
            ctx_n["settings"] = settings
            res_n = dg.solve_newton(ctx_n)
            intl_n = res_n.get("internal")
            qs_n = float(intl_n["sc"]["q"]) if intl_n is not None and "sc" in intl_n else None
            x0p_n, x1p_n, v0p_n, v1p_n, w0p_n, w1p_n, z0p_n, z1p_n = dg.state_plus_arrays(res_n["Y"], ctx_n)
            qp_n = float(dg.stage_q_from_arrays(x0p_n, x1p_n, z0p_n, z1p_n, p))
            x0b_n = 0.5 * (ctx_n["x0m"] + x0p_n)
            x1b_n = 0.5 * (ctx_n["x1m"] + x1p_n)
            d_mid_n = float(np.linalg.norm(x1b_n - x0b_n))
            d_post_n = float(np.linalg.norm(x1p_n - x0p_n))
            core_ok_n = bool(min(ctx["d_minus"], d_post_n, d_mid_n) >= 1.4 * p["h"])
            row_l = dict(tag=tag, n_halvings=n, k=kn, converged=bool(res_n["converged"]), reason=res_n["reason"],
                         n_iter=int(res_n["n_iter"]), scaled_resid=float(res_n["scaled_resid"]),
                         q_pre=float(q_pre_recon), q_stage=qs_n, q_post=qp_n,
                         q_stage_contact=bool(qs_n < 1.0) if qs_n is not None else None,
                         z_abs_max=max(abs(z0p_n), abs(z1p_n), abs(float(res_n["Y"][12])), abs(float(res_n["Y"][13]))),
                         core_ok=core_ok_n)
            all_ladder_rows.append(row_l)
            ladder_results[n] = (res_n, row_l)

        # Build pre-registered extended seed list
        seeds = [("Y_init", y_init)]
        for f_scale in p1p["branch_fixed"]["extended_pass"]["extra_relative_vbar_scale_factors"]:
            Ys = y_init.copy()
            vcm = 0.5 * (Ys[0:3] + Ys[3:6])
            dvb = Ys[3:6] - Ys[0:3]
            Ys[0:3] = vcm - 0.5 * f_scale * dvb
            Ys[3:6] = vcm + 0.5 * f_scale * dvb
            seeds.append((f"rel_vbar_scale_{f_scale}", Ys))
        for n in range(1, int(p1p["branch_fixed"]["extended_pass"]["seed_from_halved_ladder_max_n"]) + 1):
            res_n, row_n = ladder_results[n]
            if row_n["converged"]:
                seeds.append((f"halved_n{n}_Y", res_n["Y"]))

        # Original unmodified solver multi-seed checks
        orig_multi_converged = 0
        for sname, Ys in seeds:
            for mode_label, mi, mls in (("standard_settings", None, None),
                                        ("extended_iter_ls", p1p["branch_fixed"]["extended_pass"]["max_iter"],
                                         p1p["branch_fixed"]["extended_pass"]["max_ls"])):
                # Run trace_newton on original equations with given seed (non-verbose) and cross-check standard with solve_newton
                tr_s = trace_newton(ctx, dg, b_fix=None, max_iter=mi, max_ls=mls, seed_Y=Ys, verbose=False, tag=tag)
                ok_s = bool(tr_s["converged"])
                if ok_s:
                    orig_multi_converged += 1
                all_orig_seed_rows.append(dict(
                    tag=tag, seed=sname, mode=mode_label, converged=ok_s, reason=tr_s["reason"],
                    n_iter=int(tr_s["n_iter"]), max_abs_r_scaled=float(tr_s["scaled_resid"]),
                    q_pre=float(q_pre_recon), q_stage=float(tr_s["final_ps"]["q_stage"]),
                    q_post=float(tr_s["final_ps"]["q_post"]), branch_contact=bool(tr_s["final_ps"]["q_stage"] < 1.0),
                    branch_flips_accepted=tr_s["n_branch_flips_accepted"]))

        # Fixed-branch auxiliary solves (DIAGNOSTIC ONLY)
        branch_results = {}
        for b_fix in (0, 1):
            conv_roots = []
            attempts_log = []
            # Standard pass from Y_init
            tr_std = trace_newton(ctx, dg, b_fix=b_fix, max_iter=p1p["branch_fixed"]["standard_pass"]["max_iter"],
                                  max_ls=p1p["branch_fixed"]["standard_pass"]["max_ls"], seed_Y=y_init, verbose=False,
                                  tag=f"{tag}_b{b_fix}_std")
            attempts_log.append(dict(pass_type="standard_Y_init", seed="Y_init", converged=bool(tr_std["converged"]),
                                     reason=tr_std["reason"], n_iter=int(tr_std["n_iter"]),
                                     scaled_resid=float(tr_std["scaled_resid"]),
                                     q_stage=float(tr_std["final_ps"]["q_stage"])))
            if tr_std["converged"]:
                conv_roots.append(("standard_Y_init", tr_std["Y"], tr_std))
            # Extended pass from all seeds
            for sname, Ys in seeds:
                tr_e = trace_newton(ctx, dg, b_fix=b_fix, max_iter=p1p["branch_fixed"]["extended_pass"]["max_iter"],
                                    max_ls=p1p["branch_fixed"]["extended_pass"]["max_ls"], seed_Y=Ys, verbose=False,
                                    tag=f"{tag}_b{b_fix}_ext")
                attempts_log.append(dict(pass_type="extended", seed=sname, converged=bool(tr_e["converged"]),
                                         reason=tr_e["reason"], n_iter=int(tr_e["n_iter"]),
                                         scaled_resid=float(tr_e["scaled_resid"]),
                                         q_stage=float(tr_e["final_ps"]["q_stage"])))
                if tr_e["converged"]:
                    is_new = True
                    for _, Yr, _ in conv_roots:
                        if float(np.max(np.abs(Yr - tr_e["Y"]))) < p1p["branch_fixed"]["root_dedup_inf_norm_tol"]:
                            is_new = False
                            break
                    if is_new:
                        conv_roots.append((sname, tr_e["Y"], tr_e))
            root_list = []
            for r_idx, (sname, Ystar, trr) in enumerate(conv_roots):
                r_orig_s, _ = dg.scaled_residual(Ystar, ctx)
                orig_max_r = float(np.max(np.abs(r_orig_s)))
                qs = float(trr["final_ps"]["q_stage"])
                qp = float(trr["final_ps"]["q_post"])
                sc_ok = (qs >= 1.0) if b_fix == 0 else (qs < 1.0)
                valid_cert = bool(sc_ok and orig_max_r <= p1p["branch_fixed"]["original_resid_certificate_tol"])
                rec = dict(
                    tag=tag, b_fix=b_fix, root_index=r_idx, found_from_seed=sname,
                    n_iter=int(trr["n_iter"]), fixed_scaled_resid=float(trr["scaled_resid"]),
                    original_scaled_resid=orig_max_r, q_pre=float(q_pre_recon), q_stage=qs, q_post=qp,
                    self_consistent_stage=bool(sc_ok), valid_certificate=bool(valid_cert),
                    verdict=("SELF_CONSISTENT_VALID" if valid_cert else "INVALID_NON_SELF_CONSISTENT"),
                    wn=float(trr["final_ps"]["wn"]), wt_norm=float(trr["final_ps"]["wt_norm"]),
                    approach_speed=float(trr["final_ps"]["approach_speed"]),
                    f_dn_norm=float(trr["final_ps"]["f_dn_norm"]), fc0_norm=float(trr["final_ps"]["fc0_norm"]),
                    z0p=float(2.0 * Ystar[12] - z0), z1p=float(2.0 * Ystar[13] - z1),
                    Y=[float(v) for v in Ystar])
                root_list.append(rec)
                all_root_rows.append(rec)
            branch_results[str(b_fix)] = dict(
                n_converged_distinct_roots=len(root_list),
                n_self_consistent_valid=sum(1 for r in root_list if r["valid_certificate"]),
                roots=root_list, attempts=attempts_log)

        # Additional segment jumps from Y_init to branch roots (if any root on opposite side of Y_init branch)
        init_branch_contact = geom_from_Y(y_init, ctx, dg)[0] < 1.0
        jumps_to_roots = {}
        for bkey in ("0", "1"):
            for rec in branch_results[bkey]["roots"]:
                s_label = f"b{bkey}_r{rec['root_index']}"
                if (rec["q_stage"] < 1.0) != init_branch_contact:
                    jumps_to_roots[s_label] = find_segment_q1_jumps(y_init, rec["Y"], ctx, dg,
                                                                    n_bisect=p1p["trace"]["jump_bisection_steps"])

        # Also exact toggle jump along traced accepted iterates by re-running trace capturing Y per iterate
        # Use compact trace storing Y snapshots at iteration start:
        Y_snap = []
        Yw = y_init.copy()
        # Reconstruct Y snapshots from trial/iteration data is easier via direct re-run storing Y:
        # (cheap, 3 cases only)
        r_w, _ = dg.scaled_residual(Yw, ctx)
        nrm_w = float(np.linalg.norm(r_w))
        for it in range(1, settings["newton_max_iter"] + 1):
            if np.max(np.abs(r_w)) <= settings["newton_tol"]:
                break
            Y_snap.append(Yw.copy())
            J, _ = compute_J_fd(Yw, r_w, ctx, res_fn_for(None, dg), settings["newton_fd_rel"], settings["newton_fd_floor"], dg)
            step = np.linalg.solve(J, -r_w)
            alpha = 1.0
            acc = False
            for _ls in range(settings["newton_max_linesearch"] + 1):
                Yt = Yw + alpha * step
                rt, _ = dg.scaled_residual(Yt, ctx)
                nt = float(np.linalg.norm(rt))
                mt = float(np.max(np.abs(rt))) if np.isfinite(nt) else float("inf")
                if (np.isfinite(nt) and nt < (1.0 - 1e-4 * alpha) * nrm_w) or mt <= settings["newton_tol"]:
                    Yw, r_w, nrm_w = Yt, rt, nt
                    acc = True
                    break
                alpha *= 0.5
            if not acc:
                break
        iter_toggle_jumps = []
        for idx, Ys in enumerate(Y_snap):
            r1, _ = scaled_residual_fixed(Ys, ctx, 1, dg)
            r0, _ = scaled_residual_fixed(Ys, ctx, 0, dg)
            iter_toggle_jumps.append(dict(it=idx + 1, q_stage=geom_from_Y(Ys, ctx, dg)[0],
                                          branch_on=geom_from_Y(Ys, ctx, dg)[0] < 1.0,
                                          toggle_jump_l2=float(np.linalg.norm(r1 - r0)),
                                          toggle_jump_max=float(np.max(np.abs(r1 - r0)))))

        # Count line-search trial branch differences and rejections
        n_trials_total = len(tr["trial_logs"])
        n_trials_branch_diff = sum(1 for t in tr["trial_logs"] if t["branch_differs_from_start"])
        n_rej_branch_diff = sum(1 for t in tr["trial_logs"] if t["branch_differs_from_start"] and not t["accepted"])
        max_rej_nrm_trial = max([t["nrm_try"] for t in tr["trial_logs"] if not t["accepted"]] or [0.0])
        min_rej_nrm_trial = min([t["nrm_try"] for t in tr["trial_logs"] if not t["accepted"]] or [0.0])

        rep = dict(
            tag=tag, case_id=case_id, dt_nom=dt_nom, t_start=t_start, k_fail=k_fail,
            nominal_interval_t_start=t_start,
            t006_failure_detail=fd_t006,
            reconstruction=dict(
                q_pre_reconstructed=float(q_pre_recon), q_pre_t006=float(fd_t006["q_pre"]), q_pre_err=float(q_pre_err),
                unmodified_reason=unmod["reason"], unmodified_converged=bool(unmod["converged"]),
                unmodified_n_iter=int(unmod["n_iter"]), unmodified_scaled_resid=float(unmod["scaled_resid"]),
                t006_scaled_resid=float(fd_t006["scaled_resid"]), unmodified_scaled_resid_err=float(u_resid_err),
                state_from_csv_t=float(last_row["t"]), passed=bool(recon_ok)),
            trace_certificate=dict(
                final_Y_exact_equal=Y_diff_exact, reason_equal=(tr["reason"] == unmod["reason"]),
                n_iter_equal=(tr["n_iter"] == unmod["n_iter"]), identical=bool(trace_identical)),
            trace_summary=dict(
                n_iter_logged=len(tr["iter_logs"]), n_line_search_trials=n_trials_total,
                n_trials_branch_diff_from_start=n_trials_branch_diff, n_rej_branch_diff=n_rej_branch_diff,
                max_l2_nrm_among_rejected_trials=float(max_rej_nrm_trial), min_l2_nrm_among_rejected_trials=float(min_rej_nrm_trial),
                n_iter_with_branch_change=sum(1 for r in tr["iter_logs"] if r["branch_changed_this_iter"]),
                max_cond_2=max(r["cond_2"] for r in tr["iter_logs"]) if tr["iter_logs"] else None,
                min_sigma_min=min(r["sigma_min"] for r in tr["iter_logs"]) if tr["iter_logs"] else None,
                max_fd_n_cross=max(r["fd_n_cross"] for r in tr["iter_logs"]) if tr["iter_logs"] else None,
                final_y_ps=tr["final_ps"], y_init_ps=point_summary(y_init, ctx, dg, "Y_init")[0]),
            same_point_toggle_jump_at_Y_init=dict(
                l2=float(np.linalg.norm(rb1_i - rb0_i)), max=float(np.max(np.abs(rb1_i - rb0_i))),
                mom_l2=float(np.linalg.norm((rb1_i - rb0_i)[0:6])),
                spin_l2=float(np.linalg.norm((rb1_i - rb0_i)[6:12]))),
            same_point_toggle_jump_at_Y_last=dict(
                l2=float(np.linalg.norm(rb1_0 - rb0_0)), max=float(np.max(np.abs(rb1_0 - rb0_0))),
                mom_l2=float(np.linalg.norm((rb1_0 - rb0_0)[0:6])),
                spin_l2=float(np.linalg.norm((rb1_0 - rb0_0)[6:12]))),
            iter_toggle_jumps=iter_toggle_jumps,
            segment_crossing_jumps_init_to_last=jumps_init_to_last,
            segment_crossing_jumps_along_last_newton_step=jumps_along_step,
            segment_crossing_jumps_to_branch_roots=jumps_to_roots,
            branch_fixed=branch_results,
            original_solver_multiseed=dict(n_seeds=len(seeds) * 2, n_converged=orig_multi_converged),
            local_halving_ladder=[r for r in all_ladder_rows if r["tag"] == tag],
        )
        # Compact summary row
        case_reports[tag] = rep
        print(f"[{tag}] recon_ok={recon_ok} trace_identical={trace_identical} "
              f"b0 valid={branch_results['0']['n_self_consistent_valid']}/{branch_results['0']['n_converged_distinct_roots']} "
              f"b1 valid={branch_results['1']['n_self_consistent_valid']}/{branch_results['1']['n_converged_distinct_roots']} "
              f"orig_multiseed_conv={orig_multi_converged}", flush=True)

    write_csv_x("data/part1_newton_iterations.csv",
                ["tag", "b_fix", "it", "accepted", "max_abs_r_before", "l2_r_before", "max_abs_r_after", "l2_r_after",
                 "q_stage_start", "q_stage_end", "branch_start", "branch_end", "branch_changed_this_iter",
                 "wn_start", "wt_norm_start", "f_dn_norm_start", "f_dt_norm_start", "fc0_norm_start",
                 "mom0_l2_start", "mom1_l2_start", "spin0_l2_start", "spin1_l2_start", "resp_l2_start", "resp_max_start",
                 "mom0_max_start", "mom1_max_start", "spin0_max_start", "spin1_max_start",
                 "step_norm", "step_max", "alpha_last", "n_ls_trials", "n_rej_crossing_branch",
                 "cond_2", "sigma_min", "sigma_max", "fd_n_cross", "fd_cross_cols"],
                all_iter_rows)
    write_csv_x("data/part1_linesearch_trials.csv",
                ["tag", "b_fix", "it", "ls_index", "alpha", "q_stage", "q_post", "trial_branch_contact",
                 "start_branch_contact", "branch_differs_from_start", "wn", "wt_norm", "nrm_before", "nrm_try",
                 "max_try", "armijo_bound", "accepted", "rejection_reason"],
                all_trial_rows)
    write_csv_x("data/part1_fd_sensitivity.csv",
                ["tag", "point", "fd_rel", "rel_frob_diff_from_base", "fd_n_cross", "fd_cross_cols", "cond_2", "sigma_min"],
                all_fd_rows)
    write_csv_x("data/part1_branch_fixed_roots.csv",
                ["tag", "b_fix", "root_index", "found_from_seed", "n_iter", "fixed_scaled_resid", "original_scaled_resid",
                 "q_pre", "q_stage", "q_post", "self_consistent_stage", "valid_certificate", "verdict",
                 "wn", "wt_norm", "approach_speed", "f_dn_norm", "fc0_norm", "z0p", "z1p", "Y"],
                all_root_rows)
    write_csv_x("data/part1_original_multiseed.csv",
                ["tag", "seed", "mode", "converged", "reason", "n_iter", "max_abs_r_scaled", "q_pre", "q_stage", "q_post",
                 "branch_contact", "branch_flips_accepted"],
                all_orig_seed_rows)
    write_csv_x("data/part1_local_halving_ladder.csv",
                ["tag", "n_halvings", "k", "converged", "reason", "n_iter", "scaled_resid", "q_pre", "q_stage", "q_post",
                 "q_stage_contact", "z_abs_max", "core_ok"],
                all_ladder_rows)

    summary = dict(
        all_reconstructions_passed=bool(recon_all_ok),
        all_traces_identical_to_unmodified=bool(trace_identical_all),
        fixed_branch_identity_max_err=max_ident_err,
        cases=case_reports,
        wall_seconds=time.perf_counter() - t_wall0,
    )
    write_json_x("data/part1_summary.json", summary)
    print("Part 1 summary written. all_recon=", recon_all_ok, "trace_identical=", trace_identical_all,
          "wall_s=", summary["wall_seconds"], flush=True)
    if not (recon_all_ok and trace_identical_all):
        raise SystemExit(2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
