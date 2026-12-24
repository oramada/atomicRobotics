"""Two-particle time integration diagnostic program (NOT a production solver).

Implements the manuscript pairwise discrete energy gradient format for law D:
- midpoint position/spin/response updates (x^+ = x^- + k v_bar, z^+ = 2 z_bar - z^-)
- discrete gradient of U_pair in (d, z0, z1) with unnormalized n_bar
- single midpoint contact point, stage velocities, matching spin torques
- fixed nominal control clock with recursive equal-halving subdivision on contact
  (q=1) and cohesive cutoff (q=1+delta) changes and command kinks
- full discrete energy work ledger and linear/angular momentum audit.

Never writes to author directories. Does not clip z in main tests: reaching
|z| >= 1 is recorded as a failure per pre-registration.
"""
import sys
sys.dont_write_bytecode = True

import csv
import math
import numpy as np


def solver_u(d, z0, z1, b0, b1, p):
    h = p["h"]
    lam = p["lambda"]
    r0 = h * math.exp(lam * z0)
    r1 = h * math.exp(lam * z1)
    s = r0 + r1
    q = d / s
    if q < 1.0:
        comp = 1.0 / q - 1.0
        a = 0.5 * comp * comp
    else:
        a = 0.0
    if q <= 1.0:
        b = 1.0
    elif q >= 1.0 + p["delta"]:
        b = 0.0
    else:
        t = (q - 1.0) / p["delta"]
        b = (1.0 - t * t) ** 2
    return p["K"] * h ** 3 * a - p["Gamma"] * h ** 2 * b0 * b1 * b


def solver_grad(d, z0, z1, b0, b1, p):
    h = p["h"]
    lam = p["lambda"]
    r0 = h * math.exp(lam * z0)
    r1 = h * math.exp(lam * z1)
    s = r0 + r1
    q = d / s
    if q < 1.0:
        comp = 1.0 / q - 1.0
        ap = -comp / (q * q)
    else:
        ap = 0.0
    if q <= 1.0 or q >= 1.0 + p["delta"]:
        bp = 0.0
    else:
        t = (q - 1.0) / p["delta"]
        bp = -4.0 * t * (1.0 - t * t) / p["delta"]
    hq = p["K"] * h ** 3 * ap - p["Gamma"] * h ** 2 * b0 * b1 * bp
    return (hq / s, -lam * (r0 / s) * q * hq, -lam * (r1 / s) * q * hq)


def discrete_grad_pair(d_minus, d_plus, z0m, z0p, z1m, z1p, b0, b1, p, settings):
    """Gonzalez-style weighted discrete gradient in the 3 scalar arguments (d, z0, z1)."""
    h = p["h"]
    y_bar = (0.5 * (d_minus + d_plus), 0.5 * (z0m + z0p), 0.5 * (z1m + z1p))
    y_minus = (d_minus, z0m, z1m)
    y_plus = (d_plus, z0p, z1p)
    delta = np.array([y_plus[i] - y_minus[i] for i in range(3)], dtype=float)
    gm = np.array(solver_grad(y_bar[0], y_bar[1], y_bar[2], b0, b1, p), dtype=float)
    u_minus = solver_u(*y_minus, b0, b1, p)
    u_plus = solver_u(*y_plus, b0, b1, p)
    wm = np.array([1.0 / (h * h), 1.0, 1.0], dtype=float)
    den = float(np.dot(delta * wm, delta))
    if den > settings["dg_denom_min"]:
        resid = (u_plus - u_minus) - float(np.dot(gm, delta))
        g = gm + (resid / den) * (wm * delta)
        branch = "secant_correction"
    else:
        g = gm.copy()
        branch = "continuous_limit"
    work_err = float(np.dot(g, delta) - (u_plus - u_minus))
    return dict(g=g, grad_mid=gm, delta=delta, y_bar=y_bar, u_minus=u_minus,
                u_plus=u_plus, den=den, branch=branch, work_err=work_err,
                u_diff=u_plus - u_minus)


def a_b_prime(q, delta):
    if q < 1.0:
        comp = 1.0 / q - 1.0
        ap = -comp / (q * q)
    else:
        ap = 0.0
    if q <= 1.0 or q >= 1.0 + delta:
        bp = 0.0
    else:
        t = (q - 1.0) / delta
        bp = -4.0 * t * (1.0 - t * t) / delta
    return ap, bp


def stage_contact(x0, x1, z0, z1, vb0, vb1, wb0, wb1, c, p, dissipation_enabled=True):
    """Stage contact force on particle 0, moments on both, and D_c powers (normal, tangential)."""
    h = p["h"]
    lam = p["lambda"]
    r0 = h * math.exp(lam * z0)
    r1 = h * math.exp(lam * z1)
    s = r0 + r1
    dx = x1 - x0
    d = float(np.linalg.norm(dx))
    d_safe = max(d, 1e-12)
    n = dx / d_safe
    q = d / s
    c_pt = x0 + (r0 / s) * dx
    ab0 = c_pt - x0
    ab1 = c_pt - x1
    slip = vb1 + np.cross(wb1, ab1) - vb0 - np.cross(wb0, ab0)
    wn = float(np.dot(slip, n))
    wt = slip - wn * n
    wt2 = float(np.dot(wt, wt))
    ap, _ = a_b_prime(q, p["delta"])
    k_load = p["K"] * h ** 3
    n_load = k_load * (-ap) / s
    cn = 0.5 * h * h * math.sqrt(p["rho"] * p["K"])
    mu = p["mu"]
    if dissipation_enabled:
        # force on particle 0; manuscript f_d = cn[-wn]_+(-n) + mu N wt/sqrt(...)
        f_d = (-cn * max(0.0, -wn) * (1.0 if q < 1.0 else 0.0)) * n
        f_d = f_d + (mu * n_load / math.sqrt(wt2 + p["epsilon"] ** 2)) * wt
        tau0 = np.cross(ab0, f_d)
        tau1 = np.cross(ab1, (-f_d))
        dc_n_pow = cn * (max(0.0, -wn) ** 2) * (1.0 if q < 1.0 else 0.0)
        dc_t_pow = mu * n_load * wt2 / math.sqrt(wt2 + p["epsilon"] ** 2)
    else:
        f_d = np.zeros(3)
        tau0 = np.zeros(3)
        tau1 = np.zeros(3)
        dc_n_pow = 0.0
        dc_t_pow = 0.0
    return dict(f_d=f_d, tau0=tau0, tau1=tau1, dc_n_pow=dc_n_pow, dc_t_pow=dc_t_pow,
                slip=slip, wn=wn, wt_norm=math.sqrt(wt2), q=q, n=n, c_pt=c_pt,
                ab0=ab0, ab1=ab1, s=s, n_load=n_load, d=d)


def local_screens(x0b, x1b, zb0, zb1, vb0m, vb1m, k, c, p):
    """Block row-sum local frequency and response relaxation rate bounds (manuscript 1191)."""
    lam = p["lambda"]
    h = p["h"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    m = p["rho"] * vol
    b0, b1 = c[0][0], c[1][0]
    eta0, eta1 = c[0][2], c[1][2]
    d = float(np.linalg.norm(x1b - x0b))
    s = h * math.exp(lam * zb0) + h * math.exp(lam * zb1)
    q = d / s
    # U_d and U_dd wrt d via analytic H_q and finite diff in d of H_q
    def hq_of_d(dv):
        qq = dv / s
        ap, bp = a_b_prime(qq, p["delta"])
        return p["K"] * h ** 3 * ap - p["Gamma"] * h ** 2 * b0 * b1 * bp, qq

    hq, _ = hq_of_d(d)
    ud = hq / s
    dd = 1e-6 * h
    hqp, _ = hq_of_d(d + dd)
    hqm, _ = hq_of_d(max(d - dd, 1e-9))
    udd = (hqp - hqm) / (2.0 * dd * s)
    # isotropic pair Hessian block spectral norm <= max(|U_dd|, |U_d|/d)
    h_norm = max(abs(udd), abs(ud) / max(d, 1e-12))
    omega_loc_sq = 2.0 * h_norm / m
    omega_loc = math.sqrt(max(0.0, omega_loc_sq))

    # response Hessian H_zz (2x2) of U = W + U_pair via central FD of analytic pair z-grad
    dz = 1e-5
    grad_pair_z = lambda zz0, zz1: solver_grad(d, zz0, zz1, b0, b1, p)[1:]
    g00 = grad_pair_z(zb0 + dz, zb1)
    g01 = grad_pair_z(zb0 - dz, zb1)
    g10 = grad_pair_z(zb0, zb1 + dz)
    g11 = grad_pair_z(zb0, zb1 - dz)
    h00 = (g00[0] - g01[0]) / (2.0 * dz) + vol * c[0][3]
    h01 = 0.5 * ((g00[1] - g01[1]) / (2.0 * dz) + (g10[0] - g11[0]) / (2.0 * dz))
    h11 = (g10[1] - g11[1]) / (2.0 * dz) + vol * c[1][3]
    lam0 = (abs(h00) + abs(h01)) / (vol * eta0)
    lam1 = (abs(h01) + abs(h11)) / (vol * eta1)
    return dict(omega_loc=omega_loc, lambda_loc=max(lam0, lam1), q_stage_geom=q,
                pred_rel_motion=k * float(np.linalg.norm(vb1m - vb0m)))


def make_context(state_m, k, t_start, case, p, settings):
    """Build immutable context for one attempted substep."""
    h = p["h"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    m = p["rho"] * vol
    inertia = 0.4 * m * h * h
    c = case["c"]
    b0, b1 = c[0][0], c[1][0]
    x0m, x1m = np.array(state_m["x"][0], float), np.array(state_m["x"][1], float)
    v0m, v1m = np.array(state_m["v"][0], float), np.array(state_m["v"][1], float)
    w0m, w1m = np.array(state_m["w"][0], float), np.array(state_m["w"][1], float)
    z0m, z1m = float(state_m["z"][0]), float(state_m["z"][1])
    d_minus = float(np.linalg.norm(x1m - x0m))
    t_mid = t_start + 0.5 * k
    u_stage = case["u_fn"](t_mid)
    v_h = vol
    p_bar = np.array([v_h * c[i][1] * case["gamma"][i] * u_stage for i in range(2)])
    v_scale = max(settings["newton_v_floor"], float(np.linalg.norm(v0m)), float(np.linalg.norm(v1m)))
    w_scale = max(settings["newton_w_floor"], float(np.linalg.norm(w0m)), float(np.linalg.norm(w1m)))
    return dict(k=k, t_start=t_start, t_mid=t_mid, m=m, I=inertia, vol=vol, p=p, case=case,
                x0m=x0m, x1m=x1m, v0m=v0m, v1m=v1m, w0m=w0m, w1m=w1m,
                z0m=z0m, z1m=z1m, d_minus=d_minus, u_stage=u_stage, p_bar=p_bar,
                v_scale=v_scale, w_scale=w_scale, b0=b0, b1=b1,
                dissipation_enabled=case["dissipation_enabled"])


def unpack_Y(Y):
    return (Y[0:3], Y[3:6], Y[6:9], Y[9:12], float(Y[12]), float(Y[13]))


def residual_raw(Y, ctx):
    """Unscaled 14-vector residual (momentum 6, spin 6, response 2 in physical units) + internals."""
    vb0, vb1, wb0, wb1, zb0, zb1 = unpack_Y(Y)
    k = ctx["k"]
    x0p = ctx["x0m"] + k * vb0
    x1p = ctx["x1m"] + k * vb1
    x0b = 0.5 * (ctx["x0m"] + x0p)
    x1b = 0.5 * (ctx["x1m"] + x1p)
    z0p = 2.0 * zb0 - ctx["z0m"]
    z1p = 2.0 * zb1 - ctx["z1m"]
    d_plus = float(np.linalg.norm(x1p - x0p))
    settings = ctx["settings"]
    dg = discrete_grad_pair(ctx["d_minus"], d_plus, ctx["z0m"], z0p, ctx["z1m"], z1p,
                            ctx["b0"], ctx["b1"], ctx["p"], settings)
    g = dg["g"]
    a_plus = x1p - x0p
    a_minus = x1m_minus_x0m(ctx)
    n_bar = (a_plus + a_minus) / (d_plus + ctx["d_minus"])
    fc0 = g[0] * n_bar
    fc1 = -fc0
    sc = stage_contact(x0b, x1b, zb0, zb1, vb0, vb1, wb0, wb1, ctx["case"]["c"], ctx["p"],
                       ctx["dissipation_enabled"])
    f0 = fc0 + sc["f_d"]
    f1 = fc1 - sc["f_d"]
    m, I, vol, p = ctx["m"], ctx["I"], ctx["vol"], ctx["p"]
    c = ctx["case"]["c"]
    rv0 = m * 2.0 * (vb0 - ctx["v0m"]) - k * f0
    rv1 = m * 2.0 * (vb1 - ctx["v1m"]) - k * f1
    rw0 = I * 2.0 * (wb0 - ctx["w0m"]) - k * sc["tau0"]
    rw1 = I * 2.0 * (wb1 - ctx["w1m"]) - k * sc["tau1"]
    rz0 = (vol * c[0][2]) * 2.0 * (zb0 - ctx["z0m"]) / k + g[1] + vol * c[0][3] * zb0 - ctx["p_bar"][0]
    rz1 = (vol * c[1][2]) * 2.0 * (zb1 - ctx["z1m"]) / k + g[2] + vol * c[1][3] * zb1 - ctx["p_bar"][1]
    raw = np.concatenate([rv0, rv1, rw0, rw1, np.array([rz0, rz1])])
    internal = dict(dg=dg, n_bar=n_bar, fc0=fc0, fc1=fc1, sc=sc, x0p=x0p, x1p=x1p,
                    x0b=x0b, x1b=x1b, z0p=z0p, z1p=z1p, d_plus=d_plus)
    return raw, internal


def x1m_minus_x0m(ctx):
    return ctx["x1m"] - ctx["x0m"]


def scaled_residual(Y, ctx):
    raw, internal = residual_raw(Y, ctx)
    k, m, I = ctx["k"], ctx["m"], ctx["I"]
    vs, ws = ctx["v_scale"], ctx["w_scale"]
    vol = ctx["vol"]
    c = ctx["case"]["c"]
    # dimensionless scaling (derive from raw physical residual divided by fixed step-start scales)
    # momentum raw units force -> divide by m*vs/k; here raw = m*2*dv - k*F, divide by m*vs/k:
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


def solve_newton(ctx):
    settings = ctx["settings"]
    p = ctx["p"]
    Y = np.concatenate([ctx["v0m"], ctx["v1m"], ctx["w0m"], ctx["w1m"],
                        np.array([ctx["z0m"], ctx["z1m"]])]).astype(float)
    tol = settings["newton_tol"]
    max_iter = settings["newton_max_iter"]
    fd_rel = settings["newton_fd_rel"]
    fd_floor = settings["newton_fd_floor"]
    max_ls = settings["newton_max_linesearch"]
    r, internal = scaled_residual(Y, ctx)
    nrm = float(np.linalg.norm(r))
    iters = 0
    reason = "max_iter"
    for it in range(1, max_iter + 1):
        max_r = float(np.max(np.abs(r)))
        if not np.isfinite(max_r):
            return dict(converged=False, reason="nonfinite_residual", Y=Y, n_iter=iters,
                        scaled_resid=max_r, internal=internal)
        if max_r <= tol:
            reason = "converged"
            break
        iters = it
        J = np.zeros((14, 14))
        for j in range(14):
            h_j = fd_rel * max(abs(float(Y[j])), fd_floor)
            Yj = Y.copy()
            Yj[j] += h_j
            rj, _ = scaled_residual(Yj, ctx)
            J[:, j] = (rj - r) / h_j
        try:
            step = np.linalg.solve(J, -r)
        except np.linalg.LinAlgError:
            reason = "singular_jacobian"
            break
        if not np.all(np.isfinite(step)):
            reason = "nonfinite_newton_step"
            break
        alpha = 1.0
        accepted = False
        for _ls in range(max_ls + 1):
            Y_try = Y + alpha * step
            r_try, int_try = scaled_residual(Y_try, ctx)
            nrm_try = float(np.linalg.norm(r_try))
            max_try = float(np.max(np.abs(r_try))) if np.isfinite(nrm_try) else float("inf")
            if (np.isfinite(nrm_try) and nrm_try < (1.0 - 1e-4 * alpha) * nrm) or max_try <= tol:
                Y, r, internal, nrm = Y_try, r_try, int_try, nrm_try
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            reason = "linesearch_failed"
            break
    else:
        iters = max_iter

    max_r_final = float(np.max(np.abs(r))) if np.all(np.isfinite(r)) else float("inf")
    if max_r_final <= tol:
        converged = True
        reason = "converged"
    else:
        converged = False
    return dict(converged=converged, reason=reason, Y=Y, n_iter=iters,
                scaled_resid=max_r_final, internal=internal)


def node_quantities(x0, x1, v0, v1, w0, w1, z0, z1, c, p):
    """Energies and momenta of a state tuple (numpy arrays / floats)."""
    h = p["h"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    m = p["rho"] * vol
    I = 0.4 * m * h * h
    b0, b1 = c[0][0], c[1][0]
    ke_tr = 0.5 * m * (float(np.dot(v0, v0)) + float(np.dot(v1, v1)))
    ke_sp = 0.5 * I * (float(np.dot(w0, w0)) + float(np.dot(w1, w1)))
    w_pot = vol * (c[0][3] * z0 * z0 / 2.0 + c[1][3] * z1 * z1 / 2.0)
    d = float(np.linalg.norm(x1 - x0))
    u_pair = solver_u(d, z0, z1, b0, b1, p)
    e_tot = ke_tr + ke_sp + w_pot + u_pair
    P = m * (v0 + v1)
    L_orb = np.cross(x0, m * v0) + np.cross(x1, m * v1)
    L_sp = I * (w0 + w1)
    L_tot = L_orb + L_sp
    return dict(ke_tr=ke_tr, ke_sp=ke_sp, w_pot=w_pot, u_pair=u_pair, e_tot=e_tot,
                P=P, L_tot=L_tot)


def state_minus_dict(x0, x1, v0, v1, w0, w1, z0, z1):
    return dict(x=(x0, x1), v=(v0, v1), w=(w0, w1), z=(z0, z1))


def state_plus_arrays(Y, ctx):
    vb0, vb1, wb0, wb1, zb0, zb1 = unpack_Y(Y)
    k = ctx["k"]
    x0p = ctx["x0m"] + k * vb0
    x1p = ctx["x1m"] + k * vb1
    z0p = 2.0 * zb0 - ctx["z0m"]
    z1p = 2.0 * zb1 - ctx["z1m"]
    return x0p, x1p, 2.0 * vb0 - ctx["v0m"], 2.0 * vb1 - ctx["v1m"], 2.0 * wb0 - ctx["w0m"], 2.0 * wb1 - ctx["w1m"], z0p, z1p


def attempt_substep(state_m, t_start, k, case, p, settings):
    """Solve one candidate discrete step and compute full ledger and event booleans."""
    ctx = make_context(state_m, k, t_start, case, p, settings)
    ctx["settings"] = settings
    newton = solve_newton(ctx)
    q_pre = stage_q_from_state(state_m, p)
    if not newton["converged"]:
        return dict(accepted=False, kind="newton_failure", newton_reason=newton["reason"],
                    n_iter=newton["n_iter"], scaled_resid=newton["scaled_resid"],
                    k=k, t_start=t_start, q_pre=q_pre)
    intl = newton["internal"]
    x0p, x1p, v0p, v1p, w0p, w1p, z0p, z1p = state_plus_arrays(newton["Y"], ctx)
    x0m, x1m = ctx["x0m"], ctx["x1m"]
    v0m, v1m = ctx["v0m"], ctx["v1m"]
    w0m, w1m = ctx["w0m"], ctx["w1m"]
    z0m, z1m = ctx["z0m"], ctx["z1m"]
    x0b, x1b = intl["x0b"], intl["x1b"]
    vb0, vb1 = 0.5 * (v0m + v0p), 0.5 * (v1m + v1p)
    wb0, wb1 = 0.5 * (w0m + w0p), 0.5 * (w1m + w1p)
    zb0, zb1 = float(newton["Y"][12]), float(newton["Y"][13])
    d_mid = float(np.linalg.norm(x1b - x0b))
    core_d = 1.4 * p["h"]
    finite_ok = all(np.all(np.isfinite(a)) for a in (x0p, x1p, v0p, v1p, w0p, w1p)) and math.isfinite(z0p) and math.isfinite(z1p)
    z_abs_max = max(abs(z0p), abs(z1p), abs(zb0), abs(zb1))
    if (not finite_ok) or x1p is None:
        return dict(accepted=False, kind="nonfinite_state", k=k, t_start=t_start, q_pre=q_pre)
    if min(ctx["d_minus"], intl["d_plus"], d_mid) < core_d:
        return dict(accepted=False, kind="core_separation_fault", k=k, t_start=t_start,
                    q_pre=q_pre, d_plus=intl["d_plus"], d_mid=d_mid)
    if z_abs_max >= 1.0:
        return dict(accepted=False, kind="z_saturation_or_out_of_bounds", k=k, t_start=t_start,
                    q_pre=q_pre, z_abs_max=z_abs_max)

    c = case["c"]
    q_post = stage_q_from_arrays(x0p, x1p, z0p, z1p, p)
    q_stage = intl["sc"]["q"]
    cutoff = 1.0 + p["delta"]
    contact_flags = (q_pre < 1.0, q_stage < 1.0, q_post < 1.0)
    cutoff_flags = (q_pre >= cutoff, q_stage >= cutoff, q_post >= cutoff)
    reasons = []
    if not (contact_flags[0] == contact_flags[1] == contact_flags[2]):
        reasons.append("contact_switch")
    if not (cutoff_flags[0] == cutoff_flags[1] == cutoff_flags[2]):
        reasons.append("cutoff_switch")
    # command kink strictly inside substep interval (outside endpoints)
    for tk in case["u_kinks"]:
        if t_start + 1e-15 < tk < t_start + k - 1e-15:
            reasons.append("command_kink")
            break

    pre_q = node_quantities(x0m, x1m, v0m, v1m, w0m, w1m, z0m, z1m, c, p)
    post_q = node_quantities(x0p, x1p, v0p, v1p, w0p, w1p, z0p, z1p, c, p)
    sc = intl["sc"]
    dz0 = z0p - z0m
    dz1 = z1p - z1m
    w_drive_step = float(ctx["p_bar"][0] * dz0 + ctx["p_bar"][1] * dz1)
    d_resp_step = float(vol_v(p) * (c[0][2] * dz0 * dz0 + c[1][2] * dz1 * dz1) / k)
    d_cn_step = k * sc["dc_n_pow"]
    d_ct_step = k * sc["dc_t_pow"]
    delta_e = post_q["e_tot"] - pre_q["e_tot"]
    ledger_sum = w_drive_step - d_resp_step - d_cn_step - d_ct_step
    r_disc = delta_e - ledger_sum
    work_scale = abs(delta_e) + abs(w_drive_step) + d_resp_step + d_cn_step + d_ct_step

    # pairing cross-checks (independent algebraic relations at solved midpoint)
    dx0 = x0p - x0m
    dx1 = x1p - x1m
    mech_cons_work = float(np.dot(intl["fc0"], dx0) + np.dot(intl["fc1"], dx1))
    dg_z_work = float(-intl["dg"]["g"][1] * dz0 - intl["dg"]["g"][2] * dz1)
    dg_work_pair_resid = mech_cons_work + dg_z_work + (post_q["u_pair"] - pre_q["u_pair"])
    damp_mech_work = float(k * (np.dot(sc["f_d"], vb0) + np.dot(-sc["f_d"], vb1)
                               + np.dot(sc["tau0"], wb0) + np.dot(sc["tau1"], wb1)))
    damp_power_resid = damp_mech_work + (d_cn_step + d_ct_step)
    dW = post_q["w_pot"] - pre_q["w_pot"]
    dw_work_err = dW - float(vol_v(p) * (c[0][3] * zb0 * dz0 + c[1][3] * zb1 * dz1))

    scr = local_screens(x0b, x1b, zb0, zb1, v0m, v1m, k, c, p)
    rel_motion_actual = float(np.linalg.norm(dx1 - dx0))
    dp_vec = post_q["P"] - pre_q["P"]
    dl_vec = post_q["L_tot"] - pre_q["L_tot"]

    state_p = state_minus_dict(x0p, x1p, v0p, v1p, w0p, w1p, z0p, z1p)
    row = dict(t_start=t_start, t_end=t_start + k, k=k, dt_nom=case["dt_nom_current"],
               u_stage=ctx["u_stage"], p_bar0=float(ctx["p_bar"][0]), p_bar1=float(ctx["p_bar"][1]),
               d_pre=float(ctx["d_minus"]), d_stage=float(sc["d"]), d_post=float(intl["d_plus"]),
               q_pre=q_pre, q_stage=q_stage, q_post=q_post,
               wn_stage=sc["wn"], wt_norm_stage=sc["wt_norm"],
               ke_tr_pre=pre_q["ke_tr"], ke_tr_post=post_q["ke_tr"],
               ke_sp_pre=pre_q["ke_sp"], ke_sp_post=post_q["ke_sp"],
               W_pre=pre_q["w_pot"], W_post=post_q["w_pot"],
               Upair_pre=pre_q["u_pair"], Upair_post=post_q["u_pair"],
               E_pre=pre_q["e_tot"], E_post=post_q["e_tot"], delta_E=delta_e,
               W_drive=w_drive_step, D_resp=d_resp_step, D_contact_n=d_cn_step,
               D_contact_t=d_ct_step, D_contact_total=d_cn_step + d_ct_step, P_proj=0.0,
               R_disc=r_disc, work_scale=work_scale,
               dg_work_pair_resid=dg_work_pair_resid, damp_power_resid=damp_power_resid,
               dw_work_err=dw_work_err,
               newton_iters=newton["n_iter"], newton_scaled_resid=newton["scaled_resid"],
               omega_loc=scr["omega_loc"], lambda_loc=scr["lambda_loc"],
               k_omega=scr["omega_loc"] * k, k_lambda=scr["lambda_loc"] * k,
               pred_rel_motion=scr["pred_rel_motion"], actual_rel_motion=rel_motion_actual,
               dP_norm=float(np.linalg.norm(dp_vec)), dL_norm=float(np.linalg.norm(dl_vec)),
               Lx_pre=float(pre_q["L_tot"][0]), Ly_pre=float(pre_q["L_tot"][1]), Lz_pre=float(pre_q["L_tot"][2]),
               Lx_post=float(post_q["L_tot"][0]), Ly_post=float(post_q["L_tot"][1]), Lz_post=float(post_q["L_tot"][2]),
               Px_pre=float(pre_q["P"][0]), Py_pre=float(pre_q["P"][1]), Pz_pre=float(pre_q["P"][2]),
               Px_post=float(post_q["P"][0]), Py_post=float(post_q["P"][1]), Pz_post=float(post_q["P"][2]))
    return dict(accepted=True, state_p=state_p, row=row, k=k, t_start=t_start,
                reasons=reasons, contact_flags=contact_flags, cutoff_flags=cutoff_flags,
                q_pre=q_pre, q_stage=q_stage, q_post=q_post)


def vol_v(p):
    return 4.0 * math.pi * p["h"] ** 3 / 3.0


def stage_q_from_arrays(x0, x1, z0, z1, p):
    h = p["h"]
    lam = p["lambda"]
    s = h * math.exp(lam * z0) + h * math.exp(lam * z1)
    return float(np.linalg.norm(x1 - x0)) / s


def stage_q_from_state(st, p):
    return stage_q_from_arrays(st["x"][0], st["x"][1], st["z"][0], st["z"][1], p)


def _initial_node_row(t, st, c, p):
    x0, x1 = st["x"]
    v0, v1 = st["v"]
    w0, w1 = st["w"]
    z0, z1 = st["z"]
    nq = node_quantities(x0, x1, v0, v1, w0, w1, z0, z1, c, p)
    return dict(
        sub_index=0, t=repr(float(t)),
        x0_0=repr(float(x0[0])), x0_1=repr(float(x0[1])), x0_2=repr(float(x0[2])),
        x1_0=repr(float(x1[0])), x1_1=repr(float(x1[1])), x1_2=repr(float(x1[2])),
        v0_0=repr(float(v0[0])), v0_1=repr(float(v0[1])), v0_2=repr(float(v0[2])),
        v1_0=repr(float(v1[0])), v1_1=repr(float(v1[1])), v1_2=repr(float(v1[2])),
        w0_0=repr(float(w0[0])), w0_1=repr(float(w0[1])), w0_2=repr(float(w0[2])),
        w1_0=repr(float(w1[0])), w1_1=repr(float(w1[1])), w1_2=repr(float(w1[2])),
        z0=repr(float(z0)), z1=repr(float(z1)),
        ke_tr=repr(nq["ke_tr"]), ke_sp=repr(nq["ke_sp"]), W=repr(nq["w_pot"]),
        U_pair=repr(nq["u_pair"]), E_tot=repr(nq["e_tot"]),
        q=repr(stage_q_from_arrays(x0, x1, z0, z1, p)),
        d=repr(float(np.linalg.norm(x1 - x0))),
        Px=repr(float(nq["P"][0])), Py=repr(float(nq["P"][1])), Pz=repr(float(nq["P"][2])),
        Lx=repr(float(nq["L_tot"][0])), Ly=repr(float(nq["L_tot"][1])), Lz=repr(float(nq["L_tot"][2])),
    )



def integrate_case(case, dt_nom, p, settings, out_prefix):
    """Run one frozen trajectory on fixed nominal control clock with dyadic subdivision.

    Accepted substeps are true discrete steps from the previous accepted state.
    A contact (q=1) or cutoff (q=1+delta) straddling substep is bisected down to
    depth max_depth (width h_min = dt_nom / 2**max_depth) and then ACCEPTED and
    logged as the localized event bracket; it is never silently dropped or
    interpolated. Newton failure, core separation fault, non-finite state or
    |z| >= 1 aborts this run immediately as FAILED with partial CSVs preserved.
    """
    sub_path = f"{out_prefix}_substeps.csv"
    traj_path = f"{out_prefix}_trajectory.csv"
    nom_path = f"{out_prefix}_nominal_steps.csv"

    c = case["c"]
    t0 = float(case["t0"])
    T = float(case["T"])
    N_nom = int(round((T - t0) / dt_nom))
    if abs(N_nom * dt_nom - (T - t0)) > 1e-14 * max(1.0, T):
        raise ValueError(f"T not integer multiple of dt_nom: {T}, {dt_nom}")
    max_depth = int(settings["event_max_depth"])

    def clone_state(s):
        return state_minus_dict(np.array(s["x"][0], float).copy(), np.array(s["x"][1], float).copy(),
                                np.array(s["v"][0], float).copy(), np.array(s["v"][1], float).copy(),
                                np.array(s["w"][0], float).copy(), np.array(s["w"][1], float).copy(),
                                float(s["z"][0]), float(s["z"][1]))

    st_init = case["initial_state"]
    cur = clone_state(state_minus_dict(st_init["x"][0], st_init["x"][1], st_init["v"][0], st_init["v"][1],
                                       st_init["w"][0], st_init["w"][1], st_init["z"][0], st_init["z"][1]))
    q_init0 = stage_q_from_arrays(cur["x"][0], cur["x"][1], cur["z"][0], cur["z"][1], p)
    e_init_q = node_quantities(cur["x"][0], cur["x"][1], cur["v"][0], cur["v"][1],
                               cur["w"][0], cur["w"][1], cur["z"][0], cur["z"][1], c, p)

    sub_fields = ["sub_index", "nominal_index", "depth", "is_min_bracket", "t_start", "t_end", "k", "dt_nom",
                  "u_stage", "p_bar0", "p_bar1", "d_pre", "d_stage", "d_post", "q_pre", "q_stage", "q_post", "wn_stage", "wt_norm_stage",
                  "ke_tr_pre", "ke_tr_post", "ke_sp_pre", "ke_sp_post", "W_pre", "W_post",
                  "Upair_pre", "Upair_post", "E_pre", "E_post", "delta_E",
                  "W_drive", "D_resp", "D_contact_n", "D_contact_t", "D_contact_total", "P_proj",
                  "R_disc", "work_scale", "dg_work_pair_resid", "damp_power_resid", "dw_work_err",
                  "newton_iters", "newton_scaled_resid", "omega_loc", "lambda_loc", "k_omega", "k_lambda",
                  "pred_rel_motion", "actual_rel_motion", "dP_norm", "dL_norm",
                  "Px_pre", "Py_pre", "Pz_pre", "Px_post", "Py_post", "Pz_post",
                  "Lx_pre", "Ly_pre", "Lz_pre", "Lx_post", "Ly_post", "Lz_post"]
    init_tr_row = _initial_node_row(t0, cur, c, p)
    node_fields = list(init_tr_row.keys())
    nom_fields = ["nominal_index", "t_nom_start", "t_nom_end", "dt_nom", "q_pre_nom", "q_post_nom",
                  "q_min_sub", "q_max_sub", "contact_pre_nom", "contact_post_nom",
                  "n_substeps", "n_splits", "n_min_bracket_substeps", "min_k", "max_depth_used",
                  "newton_iters_sum", "max_newton_scaled_resid", "R_disc_sum", "W_drive_sum",
                  "D_resp_sum", "D_contact_n_sum", "D_contact_t_sum", "delta_E_sum", "status"]

    sub_count = 0
    split_records = []
    nom_end_states = [(t0, clone_state(cur))]
    max_newton_resid = 0.0
    max_iters_used = 0
    sum_newton_iters = 0
    max_r_disc_abs = 0.0
    max_dg_pair_resid = 0.0
    max_damp_power_resid = 0.0
    max_dw_work_err = 0.0
    max_dP = 0.0
    max_dL = 0.0
    max_k_omega = 0.0
    max_k_lambda = 0.0
    max_pred_rel_motion = 0.0
    max_actual_rel_motion = 0.0
    min_d_nodes = float(np.linalg.norm(cur["x"][1] - cur["x"][0]))
    q_min_nodes = q_init0
    q_max_nodes = q_init0
    z_abs_max = max(abs(cur["z"][0]), abs(cur["z"][1]))
    ledger_tot = dict(R_disc=0.0, W_drive=0.0, D_resp=0.0, D_contact_n=0.0, D_contact_t=0.0,
                      delta_E_sum=0.0, abs_work_terms=0.0)
    cross_q1_events = []
    cross_cutoff_events = []
    failure_reason = None
    failure_detail = None
    n_min_bracket_total = 0
    cur_t = float(t0)
    n_nom_completed = 0

    f_sub = open(sub_path, "x", newline="", encoding="ascii")
    f_traj = open(traj_path, "x", newline="", encoding="ascii")
    f_nom = open(nom_path, "x", newline="", encoding="ascii")
    w_sub = csv.DictWriter(f_sub, fieldnames=sub_fields, extrasaction="ignore")
    w_tr = csv.DictWriter(f_traj, fieldnames=node_fields, extrasaction="ignore")
    w_nom = csv.DictWriter(f_nom, fieldnames=nom_fields, extrasaction="ignore")
    w_sub.writeheader()
    w_tr.writeheader()
    w_nom.writeheader()
    w_tr.writerow(init_tr_row)
    f_traj.flush()

    for n_nom in range(N_nom):
        t_nom0 = t0 + n_nom * dt_nom
        t_nom1 = t0 + (n_nom + 1) * dt_nom
        q_pre_nom = stage_q_from_arrays(cur["x"][0], cur["x"][1], cur["z"][0], cur["z"][1], p)
        sub_count_before = sub_count
        splits_before = len(split_records)
        min_br_before = n_min_bracket_total
        acc_nom = dict(R_disc=0.0, W_drive=0.0, D_resp=0.0, D_contact_n=0.0,
                       D_contact_t=0.0, delta_E=0.0)
        accepted_rows_this_nom = []

        def accept_sub(res, state_start, t_start, duration, depth, is_min_bracket):
            nonlocal sub_count, sum_newton_iters, max_newton_resid, max_iters_used
            nonlocal max_r_disc_abs, max_dg_pair_resid, max_damp_power_resid, max_dw_work_err
            nonlocal max_dP, max_dL, max_k_omega, max_k_lambda
            nonlocal max_pred_rel_motion, max_actual_rel_motion
            nonlocal min_d_nodes, q_min_nodes, q_max_nodes, z_abs_max, n_min_bracket_total, cur_t
            sub_count += 1
            if is_min_bracket:
                n_min_bracket_total += 1
            st_p = res["state_p"]
            row = dict(res["row"])
            row["sub_index"] = sub_count
            row["nominal_index"] = n_nom
            row["depth"] = depth
            row["is_min_bracket"] = int(is_min_bracket)
            row["t_start"] = repr(float(t_start))
            row["t_end"] = repr(float(t_start + duration))
            row["k"] = repr(float(duration))
            row["dt_nom"] = repr(float(dt_nom))
            for key in list(row.keys()):
                if isinstance(row[key], float):
                    row[key] = repr(row[key])
            w_sub.writerow(row)
            t_end_val = t_start + duration
            tr_row = _initial_node_row(t_end_val, st_p, c, p)
            tr_row["sub_index"] = sub_count
            tr_row["t"] = repr(float(t_end_val))
            w_tr.writerow(tr_row)
            accepted_rows_this_nom.append(row)

            sum_newton_iters += int(row["newton_iters"])
            max_newton_resid = max(max_newton_resid, float(row["newton_scaled_resid"]))
            max_iters_used = max(max_iters_used, int(row["newton_iters"]))
            max_r_disc_abs = max(max_r_disc_abs, abs(float(row["R_disc"])))
            max_dg_pair_resid = max(max_dg_pair_resid, abs(float(row["dg_work_pair_resid"])))
            max_damp_power_resid = max(max_damp_power_resid, abs(float(row["damp_power_resid"])))
            max_dw_work_err = max(max_dw_work_err, abs(float(row["dw_work_err"])))
            max_dP = max(max_dP, float(row["dP_norm"]))
            max_dL = max(max_dL, float(row["dL_norm"]))
            max_k_omega = max(max_k_omega, float(row["k_omega"]))
            max_k_lambda = max(max_k_lambda, float(row["k_lambda"]))
            max_pred_rel_motion = max(max_pred_rel_motion, float(row["pred_rel_motion"]))
            max_actual_rel_motion = max(max_actual_rel_motion, float(row["actual_rel_motion"]))
            d_now = float(np.linalg.norm(st_p["x"][1] - st_p["x"][0]))
            min_d_nodes = min(min_d_nodes, d_now)
            q_post_f = float(row["q_post"])
            q_min_nodes = min(q_min_nodes, q_post_f, float(row["q_stage"]))
            q_max_nodes = max(q_max_nodes, q_post_f, float(row["q_stage"]))
            z_abs_max = max(z_abs_max, abs(st_p["z"][0]), abs(st_p["z"][1]))
            for k_acc, k_row in (("R_disc", "R_disc"), ("W_drive", "W_drive"), ("D_resp", "D_resp"),
                                 ("D_contact_n", "D_contact_n"), ("D_contact_t", "D_contact_t")):
                val = float(row[k_row])
                acc_nom[k_acc] += val
                ledger_tot[k_acc] += val
            acc_nom["delta_E"] += float(row["delta_E"])
            ledger_tot["delta_E_sum"] += float(row["delta_E"])
            ledger_tot["abs_work_terms"] += (abs(float(row["W_drive"])) + float(row["D_resp"])
                                             + float(row["D_contact_n"]) + float(row["D_contact_t"]))
            cur_t = t_start + duration
            return st_p

        def run_interval(state_start, t_start, duration, depth):
            nonlocal failure_reason, failure_detail
            if duration <= 0.0:
                return ("OK", state_start)
            case_local = dict(case)
            case_local["dt_nom_current"] = dt_nom
            res = attempt_substep(state_start, t_start, duration, case_local, p, settings)
            if not res.get("accepted"):
                failure_detail = dict(kind=res.get("kind", "unknown"), k=duration, t_start=t_start,
                                      newton_reason=res.get("newton_reason"),
                                      scaled_resid=res.get("scaled_resid"), q_pre=res.get("q_pre"),
                                      d_plus=res.get("d_plus"), z_abs_max=res.get("z_abs_max"))
                failure_reason = failure_detail["kind"]
                return ("FAULT", state_start)

            reasons = list(res["reasons"])
            # exact command kink split at interior kink time
            if "command_kink" in reasons:
                for tk in case["u_kinks"]:
                    if t_start + 1e-15 < tk < t_start + duration - 1e-15:
                        if depth >= max_depth + 20:
                            failure_reason = "command_kink_split_fault"
                            failure_detail = dict(kind=failure_reason, t_start=t_start, duration=duration)
                            return ("FAULT", state_start)
                        split_records.append(dict(nominal_index=n_nom, t_start=t_start, t_end=t_start + duration,
                                                  duration=duration, depth=depth, reasons="command_kink",
                                                  q_pre=res["q_pre"], q_stage=res["q_stage"], q_post=res["q_post"]))
                        t_kink = tk
                        left = run_interval(state_start, t_start, t_kink - t_start, depth + 1)
                        if left[0] == "FAULT":
                            return left
                        return run_interval(left[1], t_kink, (t_start + duration) - t_kink, depth + 1)

            switch_reasons = [r for r in reasons if r != "command_kink"]
            if switch_reasons and depth < max_depth:
                split_records.append(dict(nominal_index=n_nom, t_start=t_start, t_end=t_start + duration,
                                          duration=duration, depth=depth, reasons=";".join(switch_reasons),
                                          q_pre=res["q_pre"], q_stage=res["q_stage"], q_post=res["q_post"]))
                half = duration / 2.0
                left = run_interval(state_start, t_start, half, depth + 1)
                if left[0] == "FAULT":
                    return left
                return run_interval(left[1], t_start + half, half, depth + 1)
            if switch_reasons and depth >= max_depth:
                # localized to minimum substep bracket: accept true discrete substep and record event
                st_next = accept_sub(res, state_start, t_start, duration, depth, 1)
                return ("OK", st_next)
            st_next = accept_sub(res, state_start, t_start, duration, depth, 0)
            return ("OK", st_next)

        outcome = run_interval(cur, t_nom0, dt_nom, 0)
        cur = outcome[1]
        q_post_nom = stage_q_from_arrays(cur["x"][0], cur["x"][1], cur["z"][0], cur["z"][1], p)
        q_sub_vals = [float(r["q_post"]) for r in accepted_rows_this_nom] or [q_pre_nom]
        if accepted_rows_this_nom:
            q_sub_vals += [float(r["q_stage"]) for r in accepted_rows_this_nom]
        n_sub_nom = sub_count - sub_count_before
        n_split_nom = len(split_records) - splits_before
        n_minbr_nom = n_min_bracket_total - min_br_before
        min_k_nom = min([float(r["k"]) for r in accepted_rows_this_nom]) if accepted_rows_this_nom else 0.0
        max_dep_nom = max([int(r["depth"]) for r in accepted_rows_this_nom]) if accepted_rows_this_nom else 0
        nom_iters_nom = sum(int(r["newton_iters"]) for r in accepted_rows_this_nom)
        nom_maxres_nom = max([float(r["newton_scaled_resid"]) for r in accepted_rows_this_nom]) if accepted_rows_this_nom else 0.0
        nominal_status = "OK" if outcome[0] == "OK" else "FAILED"
        nom_row = dict(nominal_index=n_nom, t_nom_start=repr(float(t_nom0)), t_nom_end=repr(float(t_nom1)),
                       dt_nom=repr(float(dt_nom)), q_pre_nom=repr(float(q_pre_nom)), q_post_nom=repr(float(q_post_nom)),
                       q_min_sub=repr(float(min(q_sub_vals))), q_max_sub=repr(float(max(q_sub_vals))),
                       contact_pre_nom=(q_pre_nom < 1.0), contact_post_nom=(q_post_nom < 1.0),
                       n_substeps=n_sub_nom, n_splits=n_split_nom, n_min_bracket_substeps=n_minbr_nom,
                       min_k=repr(float(min_k_nom)), max_depth_used=max_dep_nom, newton_iters_sum=nom_iters_nom,
                       max_newton_scaled_resid=repr(float(nom_maxres_nom)),
                       R_disc_sum=repr(float(acc_nom["R_disc"])), W_drive_sum=repr(float(acc_nom["W_drive"])),
                       D_resp_sum=repr(float(acc_nom["D_resp"])), D_contact_n_sum=repr(float(acc_nom["D_contact_n"])),
                       D_contact_t_sum=repr(float(acc_nom["D_contact_t"])), delta_E_sum=repr(float(acc_nom["delta_E"])),
                       status=nominal_status)
        w_nom.writerow(nom_row)
        f_sub.flush()
        f_traj.flush()
        f_nom.flush()
        if outcome[0] == "OK":
            cur_t = t_nom1
            n_nom_completed = n_nom + 1
            nom_end_states.append((t_nom1, clone_state(cur)))

        # localized q=1 and cutoff events from min-bracket substeps plus nominal endpoint transitions
        if n_minbr_nom > 0:
            for r in accepted_rows_this_nom:
                if int(r["is_min_bracket"]) == 1:
                    tl, tr = float(r["t_start"]), float(r["t_end"])
                    for ev_list, thr in ((cross_q1_events, 1.0), (cross_cutoff_events, 1.0 + p["delta"])):
                        # include if this min-bracket substep was triggered by corresponding switch
                        qp, qs, qo = float(r["q_pre"]), float(r["q_stage"]), float(r["q_post"])
                        flags = (qp < thr, qs < thr, qo < thr)
                        is_cutoff = (thr > 1.1)
                        # for cutoff use (q >= thr) flags instead
                        if is_cutoff:
                            flags = (qp >= thr, qs >= thr, qo >= thr)
                        if not (flags[0] == flags[1] == flags[2]):
                            if (not qp < thr) and (qo < thr):
                                direc = "down"
                            elif (qp < thr) and (not qo < thr):
                                direc = "up"
                            else:
                                direc = "stage_excursion_endpoints_same_side"
                            ev_list.append(dict(nominal_index=n_nom, t_left=repr(tl), t_right=repr(tr),
                                                t_est=repr(0.5 * (tl + tr)), bracket_width=repr(tr - tl),
                                                q_pre=repr(qp), q_stage=repr(qs), q_post=repr(qo),
                                                direction=direc,
                                                n_substeps_in_nominal=n_sub_nom,
                                                n_splits_in_nominal=n_split_nom,
                                                termination_reason="bracketed_to_min_substep_accepted"))
        if outcome[0] != "OK":
            break

    f_sub.close()
    f_traj.close()
    f_nom.close()

    final_q = node_quantities(cur["x"][0], cur["x"][1], cur["v"][0], cur["v"][1],
                              cur["w"][0], cur["w"][1], cur["z"][0], cur["z"][1], c, p)
    status = "COMPLETED" if failure_reason is None else "FAILED"
    n_steps_completed = n_nom_completed
    t_reached = cur_t
    max_p_drift = 0.0
    max_l_drift = 0.0
    P0 = e_init_q["P"]
    L0 = e_init_q["L_tot"]
    for _, st_k in nom_end_states:
        nq = node_quantities(st_k["x"][0], st_k["x"][1], st_k["v"][0], st_k["v"][1],
                             st_k["w"][0], st_k["w"][1], st_k["z"][0], st_k["z"][1], c, p)
        max_p_drift = max(max_p_drift, float(np.linalg.norm(nq["P"] - P0)))
        max_l_drift = max(max_l_drift, float(np.linalg.norm(nq["L_tot"] - L0)))

    # replace last entry after final accepted partial nominal step with true final state
    final_state_clean = dict(x=[[float(v) for v in cur["x"][0]], [float(v) for v in cur["x"][1]]],
                             v=[[float(v) for v in cur["v"][0]], [float(v) for v in cur["v"][1]]],
                             w=[[float(v) for v in cur["w"][0]], [float(v) for v in cur["w"][1]]],
                             z=[float(cur["z"][0]), float(cur["z"][1])])

    summary = dict(
        case_id=case["id"], dt_nom=dt_nom, T_nom=T, t_reached=t_reached,
        n_nominal_planned=N_nom, n_nominal_completed=n_steps_completed,
        n_substeps=sub_count, n_splits=len(split_records), n_min_bracket_total=n_min_bracket_total,
        status=status, failure_reason=failure_reason, failure_detail=failure_detail,
        initial_E=e_init_q["e_tot"], final_E=final_q["e_tot"],
        delta_E_endpoints=final_q["e_tot"] - e_init_q["e_tot"],
        ledger_totals=ledger_tot,
        R_disc_sum_substeps=(ledger_tot["delta_E_sum"] - (ledger_tot["W_drive"] - ledger_tot["D_resp"]
                                                         - ledger_tot["D_contact_n"] - ledger_tot["D_contact_t"])),
        ledger_identity_gap=(final_q["e_tot"] - e_init_q["e_tot"]) - (ledger_tot["W_drive"] - ledger_tot["D_resp"]
                                                                      - ledger_tot["D_contact_n"] - ledger_tot["D_contact_t"]),
        total_abs_work=ledger_tot["abs_work_terms"],
        max_abs_R_disc_sub=max_r_disc_abs, max_newton_scaled_resid=max_newton_resid,
        max_newton_iters_used=max_iters_used, sum_newton_iters=sum_newton_iters,
        max_dg_work_pair_resid=max_dg_pair_resid, max_damp_power_resid=max_damp_power_resid,
        max_dw_work_err=max_dw_work_err, max_dP_per_sub=max_dP, max_dL_per_sub=max_dL,
        P_init=[float(v) for v in e_init_q["P"]], P_final=[float(v) for v in final_q["P"]],
        L_init=[float(v) for v in e_init_q["L_tot"]], L_final=[float(v) for v in final_q["L_tot"]],
        max_norm_P_drift_from_init=max_p_drift, max_norm_L_drift_from_init=max_l_drift,
        min_d_nodes=min_d_nodes, q_min_nodes=q_min_nodes, q_max_nodes=q_max_nodes,
        z_abs_max=z_abs_max, max_k_omega=max_k_omega, max_k_lambda=max_k_lambda,
        max_pred_rel_motion=max_pred_rel_motion, max_actual_rel_motion=max_actual_rel_motion,
        n_cross_q1=len(cross_q1_events), n_cross_cutoff=len(cross_cutoff_events),
        n_cross_q1_down=sum(1 for e in cross_q1_events if e["direction"] == "down"),
        n_cross_q1_up=sum(1 for e in cross_q1_events if e["direction"] == "up"),
        cross_q1_events=cross_q1_events, cross_cutoff_events=cross_cutoff_events,
        final_state=final_state_clean,
        nom_end_states=nom_end_states,
    )
    return summary


def make_runtime_case(case_j, dt_nom):
    """Attach callable u_fn and runtime fields to JSON-loaded case dictionary."""
    spec = case_j["u_spec"]
    if spec["type"] == "const":
        val = float(spec["value"])
        u_fn = lambda t, val=val: val
    elif spec["type"] == "sin":
        amp = float(spec["amp"])
        per = float(spec["period"])
        u_fn = lambda t, amp=amp, per=per: amp * math.sin(2.0 * math.pi * t / per)
    elif spec["type"] == "ramp_hold":
        um = float(spec["u_max"])
        sl = float(spec["slew"])
        u_fn = lambda t, um=um, sl=sl: min(um, sl * t)
    else:
        raise ValueError(f"unknown u_spec type {spec['type']}")
    out = dict(case_j)
    out["u_fn"] = u_fn
    out["dt_nom_current"] = dt_nom
    return out
