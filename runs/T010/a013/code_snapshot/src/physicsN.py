"""Generic N-particle (N<=4) law D joint implicit-midpoint / pairwise discrete-gradient core.

Direct generalization of the validated three-particle core physics3.py (T009 a010,
sha 3565b92a...) to arbitrary small N: every unordered pair is enumerated exactly
once; every particle accumulates all incident pair contributions; single joint
solve of 7N unknowns (N=4 -> 28). Physics, material parameters, pair formulas and
contact rules are unchanged from T006/T007/T008 and author atomlab/material.py.
Diagnostic solver, not a production solver. No z clipping, no rejected commit.
"""
import sys
sys.dont_write_bytecode = True

import math
import numpy as np


def pair_list(N):
    return tuple((i, j) for i in range(N) for j in range(i + 1, N))


def pair_ids(N):
    return tuple("%d%d" % (i, j) for (i, j) in pair_list(N))


def pair_id_map(N):
    return {(i, j): "%d%d" % (i, j) for (i, j) in pair_list(N)}


def particle_vol(p):
    return 4.0 * math.pi * p["h"] ** 3 / 3.0


def particle_mass(p):
    return p["rho"] * particle_vol(p)


def particle_inertia(p):
    return 0.4 * particle_mass(p) * p["h"] ** 2


def pair_scalars(d, zi, zj, bi, bj, p):
    h = p["h"]
    lam = p["lambda"]
    ri = h * math.exp(lam * zi)
    rj = h * math.exp(lam * zj)
    s = ri + rj
    q = d / s
    if q < 1.0:
        comp = (1.0 - q) / q
        a_p = -comp / (q * q)
        a_pp = 1.0 / (q ** 4) + 2.0 * comp / (q ** 3)
    else:
        a_p = 0.0
        a_pp = 0.0
    delta = p["delta"]
    if q <= 1.0 or q >= 1.0 + delta:
        b_p = 0.0
        b_pp = 0.0
    else:
        t = (q - 1.0) / delta
        b_p = -4.0 * t * (1.0 - t * t) / delta
        b_pp = 4.0 * (3.0 * t * t - 1.0) / (delta * delta)
    k_el = p["K"] * h ** 3
    coh = p["Gamma"] * h ** 2 * bi * bj
    u_q = k_el * a_p - coh * b_p
    u_qq = k_el * a_pp - coh * b_pp
    u_d = u_q / s
    u_dd = u_qq / (s * s)
    return dict(q=q, s=s, ri=ri, rj=rj, a_p=a_p, a_pp=a_pp, b_p=b_p, b_pp=b_pp,
                u_q=u_q, u_qq=u_qq, u_d=u_d, u_dd=u_dd, k_el=k_el, coh=coh)


def pair_potential(d, zi, zj, bi, bj, p):
    h = p["h"]
    lam = p["lambda"]
    ri = h * math.exp(lam * zi)
    rj = h * math.exp(lam * zj)
    s = ri + rj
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
    return p["K"] * h ** 3 * a - p["Gamma"] * h ** 2 * bi * bj * b


def pair_solver_grad(d, zi, zj, bi, bj, p):
    h = p["h"]
    lam = p["lambda"]
    ri = h * math.exp(lam * zi)
    rj = h * math.exp(lam * zj)
    s = ri + rj
    q = d / s
    if q < 1.0:
        comp = 1.0 / q - 1.0
        a_p = -comp / (q * q)
    else:
        a_p = 0.0
    if q <= 1.0 or q >= 1.0 + p["delta"]:
        b_p = 0.0
    else:
        t = (q - 1.0) / p["delta"]
        b_p = -4.0 * t * (1.0 - t * t) / p["delta"]
    hq = p["K"] * h ** 3 * a_p - p["Gamma"] * h ** 2 * bi * bj * b_p
    return (hq / s, -lam * (ri / s) * q * hq, -lam * (rj / s) * q * hq)


def discrete_grad_pair(d_minus, d_plus, zi_m, zi_p, zj_m, zj_p, bi, bj, p, settings):
    h = p["h"]
    y_bar = (0.5 * (d_minus + d_plus), 0.5 * (zi_m + zi_p), 0.5 * (zj_m + zj_p))
    y_minus = (d_minus, zi_m, zj_m)
    y_plus = (d_plus, zi_p, zj_p)
    delta = np.array([y_plus[k] - y_minus[k] for k in range(3)], dtype=float)
    gm = np.array(pair_solver_grad(y_bar[0], y_bar[1], y_bar[2], bi, bj, p), dtype=float)
    u_minus = pair_potential(*y_minus, bi, bj, p)
    u_plus = pair_potential(*y_plus, bi, bj, p)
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


def stage_contact_pair(xi, xj, zi, zj, vi, vj, wi, wj, p, dissipation_enabled=True):
    """Stage contact force on particle i, moments on i and j, and dissipative powers."""
    h = p["h"]
    lam = p["lambda"]
    ri = h * math.exp(lam * zi)
    rj = h * math.exp(lam * zj)
    s = ri + rj
    dx = np.asarray(xj, float) - np.asarray(xi, float)
    d = float(np.linalg.norm(dx))
    d_safe = max(d, 1e-12)
    n = dx / d_safe
    q = d / s
    c_pt = np.asarray(xi, float) + (ri / s) * dx
    abi = c_pt - np.asarray(xi, float)
    abj = c_pt - np.asarray(xj, float)
    slip = (np.asarray(vj, float) + np.cross(np.asarray(wj, float), abj)
            - np.asarray(vi, float) - np.cross(np.asarray(wi, float), abi))
    wn = float(np.dot(slip, n))
    wt = slip - wn * n
    wt2 = float(np.dot(wt, wt))
    ap = pair_scalars(d, zi, zj, 0.0, 0.0, p)["a_p"]
    k_load = p["K"] * h ** 3
    n_load = k_load * (-ap) / s
    cn = 0.5 * h * h * math.sqrt(p["rho"] * p["K"])
    mu = p["mu"]
    if dissipation_enabled:
        ind = 1.0 if q < 1.0 else 0.0
        f_d = (-cn * max(0.0, -wn) * ind) * n
        f_d = f_d + (mu * n_load / math.sqrt(wt2 + p["epsilon"] ** 2)) * wt
        tau_i = np.cross(abi, f_d)
        tau_j = np.cross(abj, (-f_d))
        dc_n_pow = cn * (max(0.0, -wn) ** 2) * ind
        dc_t_pow = mu * n_load * wt2 / math.sqrt(wt2 + p["epsilon"] ** 2)
    else:
        f_d = np.zeros(3)
        tau_i = np.zeros(3)
        tau_j = np.zeros(3)
        dc_n_pow = 0.0
        dc_t_pow = 0.0
    return dict(f_d=f_d, tau_i=tau_i, tau_j=tau_j, dc_n_pow=dc_n_pow, dc_t_pow=dc_t_pow,
                slip=slip, wn=wn, wt_norm=math.sqrt(wt2), q=q, n=n, c_pt=c_pt,
                abi=abi, abj=abj, s=s, n_load=n_load, d=d, wt2=wt2)


def stage_q_pair(xi, xj, zi, zj, p):
    h = p["h"]
    lam = p["lambda"]
    s = h * math.exp(lam * zi) + h * math.exp(lam * zj)
    return float(np.linalg.norm(np.asarray(xj, float) - np.asarray(xi, float))) / s


def stage_q_all(x, z, p):
    N = len(x)
    return {pid: stage_q_pair(x[i], x[j], z[i], z[j], p)
            for (i, j), pid in zip(pair_list(N), pair_ids(N))}


def make_context(state_m, k, t_start, case, p, settings):
    N = len(state_m["x"])
    h = p["h"]
    vol = particle_vol(p)
    m = particle_mass(p)
    I = particle_inertia(p)
    c = np.asarray(case["c"], float).reshape(N, 4)
    x_m = np.asarray(state_m["x"], float).reshape(N, 3)
    v_m = np.asarray(state_m["v"], float).reshape(N, 3)
    w_m = np.asarray(state_m["w"], float).reshape(N, 3)
    z_m = np.asarray(state_m["z"], float).reshape(N)
    t_mid = t_start + 0.5 * k
    u_stage = float(case["u_fn"](t_mid))
    gamma = np.asarray(case["gamma"], float).reshape(N)
    p_bar = vol * c[:, 1] * gamma * u_stage
    v_scale = max(settings["newton_v_floor"], max(float(np.linalg.norm(v_m[i])) for i in range(N)))
    w_scale = max(settings["newton_w_floor"], max(float(np.linalg.norm(w_m[i])) for i in range(N)))
    pair_order = tuple(case.get("pair_order", pair_list(N)))
    return dict(N=N, k=k, t_start=t_start, t_mid=t_mid, m=m, I=I, vol=vol, p=p, case=case,
                x_m=x_m, v_m=v_m, w_m=w_m, z_m=z_m, u_stage=u_stage, p_bar=p_bar,
                gamma=gamma, c=c, v_scale=v_scale, w_scale=w_scale,
                dissipation_enabled=bool(case["dissipation_enabled"]),
                pair_order=pair_order, pair_ids=pair_ids(N),
                pid_map=pair_id_map(N),
                settings=settings,
                b=np.array([c[i][0] for i in range(N)]),
                eta=np.array([c[i][2] for i in range(N)]),
                kappa=np.array([c[i][3] for i in range(N)]))


def unpack_YN(Y, N):
    n3 = 3 * N
    vb = np.asarray(Y[0:n3], float).reshape(N, 3)
    wb = np.asarray(Y[n3:2 * n3], float).reshape(N, 3)
    zb = np.asarray(Y[2 * n3:2 * n3 + N], float)
    return vb, wb, zb


def residual_rawN(Y, ctx):
    N = ctx["N"]
    n3 = 3 * N
    vb, wb, zb = unpack_YN(Y, N)
    k = ctx["k"]
    m, I, vol, p = ctx["m"], ctx["I"], ctx["vol"], ctx["p"]
    x_m, v_m, w_m, z_m = ctx["x_m"], ctx["v_m"], ctx["w_m"], ctx["z_m"]
    xp = x_m + k * vb
    xb = 0.5 * (x_m + xp)
    zp = 2.0 * zb - z_m
    F = np.zeros((N, 3))
    tau = np.zeros((N, 3))
    gz = vol * ctx["kappa"] * zb
    pair_data = {}
    pid_map = ctx["pid_map"]
    for (i, j) in ctx["pair_order"]:
        a_minus = x_m[j] - x_m[i]
        a_plus = xp[j] - xp[i]
        d_minus = float(np.linalg.norm(a_minus))
        d_plus = float(np.linalg.norm(a_plus))
        bi, bj = float(ctx["b"][i]), float(ctx["b"][j])
        dg = discrete_grad_pair(d_minus, d_plus, float(z_m[i]), float(zp[i]),
                                float(z_m[j]), float(zp[j]), bi, bj, p, ctx["settings"])
        g = dg["g"]
        n_bar = (a_plus + a_minus) / (d_plus + d_minus)
        fc_i = g[0] * n_bar
        fc_j = -fc_i
        F[i] += fc_i
        F[j] += fc_j
        sc = stage_contact_pair(xb[i], xb[j], float(zb[i]), float(zb[j]),
                                vb[i], vb[j], wb[i], wb[j], p, ctx["dissipation_enabled"])
        F[i] += sc["f_d"]
        F[j] -= sc["f_d"]
        tau[i] += sc["tau_i"]
        tau[j] += sc["tau_j"]
        gz[i] += g[1]
        gz[j] += g[2]
        pid = pid_map[(i, j)]
        pair_data[pid] = dict(dg=dg, sc=sc, fc_i=fc_i, fc_j=fc_j, n_bar=n_bar,
                              d_minus=d_minus, d_plus=d_plus, d_stage=sc["d"])
    rv = np.zeros((N, 3))
    rw = np.zeros((N, 3))
    for i in range(N):
        rv[i] = m * 2.0 * (vb[i] - v_m[i]) - k * F[i]
        rw[i] = I * 2.0 * (wb[i] - w_m[i]) - k * tau[i]
    rz = np.zeros(N)
    for i in range(N):
        rz[i] = (vol * ctx["eta"][i]) * 2.0 * (zb[i] - z_m[i]) / k + gz[i] - ctx["p_bar"][i]
    raw = np.concatenate([rv.reshape(n3), rw.reshape(n3), rz])
    internal = dict(vb=vb, wb=wb, zb=zb, xp=xp, xb=xb, zp=zp,
                    vp=2.0 * vb - v_m, wp=2.0 * wb - w_m,
                    F=F, tau=tau, gz=gz, pair_data=pair_data)
    return raw, internal


def scaled_residualN(Y, ctx):
    N = ctx["N"]
    n3 = 3 * N
    raw, internal = residual_rawN(Y, ctx)
    k, m, I, vol = ctx["k"], ctx["m"], ctx["I"], ctx["vol"]
    c = ctx["c"]
    r = np.empty(7 * N)
    r[0:n3] = raw[0:n3] / (m * ctx["v_scale"])
    r[n3:2 * n3] = raw[n3:2 * n3] / (I * ctx["w_scale"])
    for i in range(N):
        r[2 * n3 + i] = raw[2 * n3 + i] / (2.0 * vol * float(c[i][2]) / k)
    return r, internal


def solve_newtonN(ctx):
    N = ctx["N"]
    n3 = 3 * N
    dim = 7 * N
    settings = ctx["settings"]
    x_m, v_m, w_m, z_m = ctx["x_m"], ctx["v_m"], ctx["w_m"], ctx["z_m"]
    Y = np.concatenate([v_m.reshape(n3).copy(), w_m.reshape(n3).copy(), z_m.copy()]).astype(float)
    tol = settings["newton_tol"]
    max_iter = settings["newton_max_iter"]
    fd_rel = settings["newton_fd_rel"]
    fd_floor = settings["newton_fd_floor"]
    max_ls = settings["newton_max_linesearch"]
    r, internal = scaled_residualN(Y, ctx)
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
        J = np.zeros((dim, dim))
        for j in range(dim):
            h_j = fd_rel * max(abs(float(Y[j])), fd_floor)
            Yj = Y.copy()
            Yj[j] += h_j
            rj, _ = scaled_residualN(Yj, ctx)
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
            r_try, int_try = scaled_residualN(Y_try, ctx)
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
    converged = max_r_final <= tol
    if converged:
        reason = "converged"
    return dict(converged=converged, reason=reason, Y=Y, n_iter=iters,
                scaled_resid=max_r_final, internal=internal)


def local_screensN(xb, zb, vb, wb, k, c, p, dissipation_enabled=True):
    """N-particle analytic local bounds at stage state (pointwise, not interval supremum)."""
    N = len(xb)
    vol = particle_vol(p)
    m = particle_mass(p)
    xb = np.asarray(xb, float).reshape(N, 3)
    zb = np.asarray(zb, float).reshape(N)
    vb = np.asarray(vb, float).reshape(N, 3)
    c = np.asarray(c, float).reshape(N, 4)
    Hzz = np.zeros((N, N))
    for i in range(N):
        Hzz[i][i] += vol * float(c[i][3])
    inc = [0.0] * N
    pair_info = {}
    for (i, j) in pair_list(N):
        pid = "%d%d" % (i, j)
        d = float(np.linalg.norm(xb[j] - xb[i]))
        sc = pair_scalars(d, float(zb[i]), float(zb[j]), float(c[i][0]), float(c[j][0]), p)
        h_r_norm = max(abs(sc["u_dd"]), abs(sc["u_d"]) / max(d, 1e-300))
        inc[i] += h_r_norm
        inc[j] += h_r_norm
        lam = p["lambda"]
        u0 = lam * sc["ri"] / sc["s"]
        u1 = lam * sc["rj"] / sc["s"]
        q = sc["q"]
        qzi = -q * u0
        qzj = -q * u1
        qzzii = q * u0 * (u0 - u1)
        qzzjj = q * u1 * (u1 - u0)
        qzzij = 2.0 * q * u0 * u1
        hz_ii_p = sc["u_qq"] * qzi * qzi + sc["u_q"] * qzzii
        hz_jj_p = sc["u_qq"] * qzj * qzj + sc["u_q"] * qzzjj
        hz_ij_p = sc["u_qq"] * qzi * qzj + sc["u_q"] * qzzij
        Hzz[i][i] += hz_ii_p
        Hzz[j][j] += hz_jj_p
        Hzz[i][j] += hz_ij_p
        Hzz[j][i] += hz_ij_p
        pair_info[pid] = dict(i=i, j=j, d=d, q=q, h_r_norm=h_r_norm, u_d=sc["u_d"],
                              u_dd=sc["u_dd"], hz_ii_p=hz_ii_p, hz_jj_p=hz_jj_p,
                              hz_ij_p=hz_ij_p)
    omega_sq_bound = 2.0 * max(inc) / m
    omega_loc = math.sqrt(max(0.0, omega_sq_bound))
    lam_bounds = []
    for i in range(N):
        row_sum = abs(Hzz[i][i]) + sum(abs(Hzz[i][j]) for j in range(N) if j != i)
        lam_bounds.append(row_sum / (vol * float(c[i][2])))
    lambda_loc = max(lam_bounds)
    pred_pairs = {}
    for (i, j) in pair_list(N):
        pred_pairs["%d%d" % (i, j)] = k * float(np.linalg.norm(vb[j] - vb[i]))
    pred_rel = max(pred_pairs.values())
    return dict(omega_loc=omega_loc, omega_sq_bound=omega_sq_bound,
                lambda_loc=lambda_loc, lam_bounds=lam_bounds,
                Hzz=Hzz.tolist(), mech_incident=inc, pair_info=pair_info,
                pred_rel_motion=pred_rel, pred_rel_motion_pairs=pred_pairs)


def node_quantitiesN(x, v, w, z, c, p):
    N = len(x)
    vol = particle_vol(p)
    m = particle_mass(p)
    I = particle_inertia(p)
    x = np.asarray(x, float).reshape(N, 3)
    v = np.asarray(v, float).reshape(N, 3)
    w = np.asarray(w, float).reshape(N, 3)
    z = np.asarray(z, float).reshape(N)
    c = np.asarray(c, float).reshape(N, 4)
    ke_tr = 0.5 * m * sum(float(np.dot(v[i], v[i])) for i in range(N))
    ke_sp = 0.5 * I * sum(float(np.dot(w[i], w[i])) for i in range(N))
    w_pot = vol * sum(float(c[i][3]) * float(z[i]) * float(z[i]) / 2.0 for i in range(N))
    u_pair = 0.0
    for (i, j) in pair_list(N):
        d = float(np.linalg.norm(x[j] - x[i]))
        u_pair += pair_potential(d, float(z[i]), float(z[j]), float(c[i][0]), float(c[j][0]), p)
    e_tot = ke_tr + ke_sp + w_pot + u_pair
    P = m * sum(v[i] for i in range(N))
    L = np.zeros(3)
    for i in range(N):
        L += np.cross(x[i], m * v[i]) + I * w[i]
    return dict(ke_tr=ke_tr, ke_sp=ke_sp, w_pot=w_pot, u_pair=u_pair, e_tot=e_tot,
                P=P, L_tot=L)


def clone_stateN(s):
    return dict(x=np.array(s["x"], float).copy(), v=np.array(s["v"], float).copy(),
                w=np.array(s["w"], float).copy(), z=np.array(s["z"], float).copy())


def state_to_jsonableN(s):
    return dict(x=[[float(x) for x in row] for row in np.asarray(s["x"], float)],
                v=[[float(x) for x in row] for row in np.asarray(s["v"], float)],
                w=[[float(x) for x in row] for row in np.asarray(s["w"], float)],
                z=[float(x) for x in np.asarray(s["z"], float)])


def analytic_boundsN(x, z, c, p):
    """N-particle analytic conservative mechanical and response bounds at one state.

    Mechanical: (3N)x(3N) block Gershgorin row sum on the mass-normalized Hessian:
      omega_sq_bound = (2/m) * max_i sum_{j!=i} max(|U_dd,ij|, |U_d,ij|/d_ij),
    where the sum for particle i includes EVERY neighbor j (N-1 terms for N=4).
    Response: lambda_loc = max_i (|Hzz_ii| + sum_{j!=i}|Hzz_ij|)/(vol*eta_i).
    Pointwise at the evaluated state ONLY; not a rigorous interval supremum.
    """
    N = len(x)
    vol = particle_vol(p)
    m = particle_mass(p)
    x = np.asarray(x, float).reshape(N, 3)
    z = np.asarray(z, float).reshape(N)
    c = np.asarray(c, float).reshape(N, 4)
    inc = [0.0] * N
    Hzz = np.zeros((N, N))
    for i in range(N):
        Hzz[i][i] += vol * float(c[i][3])
    pairs = {}
    qs = []
    for (i, j) in pair_list(N):
        pid = "%d%d" % (i, j)
        d = float(np.linalg.norm(x[j] - x[i]))
        sc = pair_scalars(d, float(z[i]), float(z[j]), float(c[i][0]), float(c[j][0]), p)
        h_r_norm = max(abs(sc["u_dd"]), abs(sc["u_d"]) / max(d, 1e-300))
        inc[i] += h_r_norm
        inc[j] += h_r_norm
        lam = p["lambda"]
        u0 = lam * sc["ri"] / sc["s"]
        u1 = lam * sc["rj"] / sc["s"]
        q = sc["q"]
        qzi = -q * u0
        qzj = -q * u1
        qzzii = q * u0 * (u0 - u1)
        qzzjj = q * u1 * (u1 - u0)
        qzzij = 2.0 * q * u0 * u1
        hz_ii_p = sc["u_qq"] * qzi * qzi + sc["u_q"] * qzzii
        hz_jj_p = sc["u_qq"] * qzj * qzj + sc["u_q"] * qzzjj
        hz_ij_p = sc["u_qq"] * qzi * qzj + sc["u_q"] * qzzij
        Hzz[i][i] += hz_ii_p
        Hzz[j][j] += hz_jj_p
        Hzz[i][j] += hz_ij_p
        Hzz[j][i] += hz_ij_p
        pairs[pid] = dict(i=i, j=j, d=d, s=sc["s"], q=q, h_r_norm=h_r_norm,
                          u_q=sc["u_q"], u_qq=sc["u_qq"], u_d=sc["u_d"], u_dd=sc["u_dd"],
                          hz_ii_p=hz_ii_p, hz_jj_p=hz_jj_p, hz_ij_p=hz_ij_p)
        qs.append(q)
    omega_sq_bound = 2.0 * max(inc) / m
    omega_loc = math.sqrt(max(0.0, omega_sq_bound))
    lam_bounds = []
    for i in range(N):
        row_sum = abs(Hzz[i][i]) + sum(abs(Hzz[i][j]) for j in range(N) if j != i)
        lam_bounds.append(row_sum / (vol * float(c[i][2])))
    lambda_loc = max(lam_bounds)
    return dict(omega_loc=omega_loc, omega_sq_bound=omega_sq_bound,
                lambda_loc=lambda_loc, lam_bounds=lam_bounds,
                Hzz=Hzz.tolist(), mech_incident=inc, pairs=pairs, qs=qs)


def attempt_substepN(state_m, t_start, k, case, p, settings):
    N = len(state_m["x"])
    n3 = 3 * N
    ctx = make_context(state_m, k, t_start, case, p, settings)
    ctx["settings"] = settings
    newton = solve_newtonN(ctx)
    x_m, v_m, w_m, z_m = ctx["x_m"], ctx["v_m"], ctx["w_m"], ctx["z_m"]
    pairs = pair_list(N)
    pids = pair_ids(N)
    q_pre_pairs = stage_q_all(x_m, z_m, p)
    q_pre_min = min(q_pre_pairs.values())
    if not newton["converged"]:
        return dict(accepted=False, kind="newton_failure", newton_reason=newton["reason"],
                    n_iter=newton["n_iter"], scaled_resid=newton["scaled_resid"],
                    k=k, t_start=t_start, q_pre=q_pre_min, q_pre_pairs=dict(q_pre_pairs))
    intl = newton["internal"]
    xp, xb, zp = intl["xp"], intl["xb"], intl["zp"]
    vp, wp = intl["vp"], intl["wp"]
    vb, wb, zb = intl["vb"], intl["wb"], intl["zb"]
    core_d = 1.4 * p["h"]
    finite_ok = (np.all(np.isfinite(xp)) and np.all(np.isfinite(vp)) and np.all(np.isfinite(wp))
                 and np.all(np.isfinite(zp)))
    z_abs_max = max(float(np.max(np.abs(zp))), max(abs(float(z)) for z in zb),
                    max(abs(float(z)) for z in z_m))
    d_mid_min = min(float(np.linalg.norm(xb[j] - xb[i])) for (i, j) in pairs)
    d_pre_min = min(float(np.linalg.norm(x_m[j] - x_m[i])) for (i, j) in pairs)
    d_plus_min = min(float(np.linalg.norm(xp[j] - xp[i])) for (i, j) in pairs)
    if not finite_ok:
        return dict(accepted=False, kind="nonfinite_state", k=k, t_start=t_start, q_pre=q_pre_min)
    if min(d_pre_min, d_mid_min, d_plus_min) < core_d:
        return dict(accepted=False, kind="core_separation_fault", k=k, t_start=t_start,
                    q_pre=q_pre_min, d_plus=d_plus_min, d_mid=d_mid_min)
    if z_abs_max >= 1.0:
        return dict(accepted=False, kind="z_saturation_or_out_of_bounds", k=k, t_start=t_start,
                    q_pre=q_pre_min, z_abs_max=z_abs_max)

    q_stage_pairs = {pid: float(intl["pair_data"][pid]["sc"]["q"]) for pid in pids}
    q_post_pairs = stage_q_all(xp, zp, p)
    cutoff = 1.0 + p["delta"]
    contact_flags = {}
    cutoff_flags = {}
    reasons = []
    for pid in pids:
        qp, qs, qo = q_pre_pairs[pid], q_stage_pairs[pid], q_post_pairs[pid]
        cf = (qp < 1.0, qs < 1.0, qo < 1.0)
        kf = (qp >= cutoff, qs >= cutoff, qo >= cutoff)
        contact_flags[pid] = cf
        cutoff_flags[pid] = kf
        if not (cf[0] == cf[1] == cf[2]):
            reasons.append("contact_switch_" + pid)
        if not (kf[0] == kf[1] == kf[2]):
            reasons.append("cutoff_switch_" + pid)
    for tk in case.get("u_kinks", []):
        if t_start + 1e-15 < float(tk) < t_start + k - 1e-15:
            reasons.append("command_kink")
            break

    pre_q = node_quantitiesN(x_m, v_m, w_m, z_m, ctx["c"], p)
    post_q = node_quantitiesN(xp, vp, wp, zp, ctx["c"], p)
    dz = zp - z_m
    w_drive_per = ctx["p_bar"] * dz
    w_drive_step = float(np.sum(w_drive_per))
    d_resp_per = ctx["vol"] * ctx["eta"] * (dz * dz) / k
    d_resp_step = float(np.sum(d_resp_per))
    dc_n_pairs = {}
    dc_t_pairs = {}
    for pid in pids:
        sc = intl["pair_data"][pid]["sc"]
        dc_n_pairs[pid] = float(k * sc["dc_n_pow"])
        dc_t_pairs[pid] = float(k * sc["dc_t_pow"])
    d_cn_step = float(sum(dc_n_pairs.values()))
    d_ct_step = float(sum(dc_t_pairs.values()))
    delta_e = post_q["e_tot"] - pre_q["e_tot"]
    ledger_sum = w_drive_step - d_resp_step - d_cn_step - d_ct_step
    r_disc = delta_e - ledger_sum
    work_scale = abs(delta_e) + abs(w_drive_step) + d_resp_step + d_cn_step + d_ct_step

    dg_pair_resids = {}
    dg_pair_terms = {}
    mech_cons_work_total = 0.0
    dg_z_work_total = 0.0
    u_pair_diff_total = 0.0
    damp_mech_work_total = 0.0
    for (i, j), pid in zip(pairs, pids):
        pd = intl["pair_data"][pid]
        g = pd["dg"]["g"]
        dx_i = xp[i] - x_m[i]
        dx_j = xp[j] - x_m[j]
        mech_cons_work = float(np.dot(pd["fc_i"], dx_i) + np.dot(pd["fc_j"], dx_j))
        dg_z_work = float(-g[1] * (zp[i] - z_m[i]) - g[2] * (zp[j] - z_m[j]))
        u_diff = pd["dg"]["u_diff"]
        resid_pair = mech_cons_work + dg_z_work + u_diff
        dg_pair_resids[pid] = resid_pair
        dg_pair_terms[pid] = dict(mech_cons_work=mech_cons_work, dg_z_work=dg_z_work,
                                  u_diff=u_diff, resid=resid_pair)
        mech_cons_work_total += mech_cons_work
        dg_z_work_total += dg_z_work
        u_pair_diff_total += u_diff
        sc = pd["sc"]
        damp_mech_work_total += float(k * (np.dot(sc["f_d"], vb[i]) + np.dot(-sc["f_d"], vb[j])
                                          + np.dot(sc["tau_i"], wb[i]) + np.dot(sc["tau_j"], wb[j])))
    dg_work_pair_resid = mech_cons_work_total + dg_z_work_total + u_pair_diff_total
    damp_power_resid = damp_mech_work_total + d_cn_step + d_ct_step
    dW = post_q["w_pot"] - pre_q["w_pot"]
    dw_work_err = dW - float(ctx["vol"] * np.sum(ctx["kappa"] * zb * dz))

    F_tot = np.sum(intl["F"], axis=0)
    torque_tot = np.zeros(3)
    for i in range(N):
        torque_tot += np.cross(xb[i], intl["F"][i]) + intl["tau"][i]
    net_force_norm = float(np.linalg.norm(F_tot))
    net_torque_norm = float(np.linalg.norm(torque_tot))

    scr = local_screensN(xb, zb, vb, wb, k, ctx["c"], p, ctx["dissipation_enabled"])
    b_stage = analytic_boundsN(xb, zb, ctx["c"], p)
    b_post = analytic_boundsN(xp, zp, ctx["c"], p)
    actual_rel_by_pair = {}
    pred_rel_by_pair = {}
    for (i, j), pid in zip(pairs, pids):
        actual_rel_by_pair[pid] = float(np.linalg.norm((xp[j] - xp[i]) - (x_m[j] - x_m[i])))
        pred_rel_by_pair[pid] = k * float(np.linalg.norm(v_m[j] - v_m[i]))
    actual_rel = max(actual_rel_by_pair.values())
    pred_rel = max(pred_rel_by_pair.values())
    dp_vec = post_q["P"] - pre_q["P"]
    dl_vec = post_q["L_tot"] - pre_q["L_tot"]

    row = dict(t_start=t_start, t_end=t_start + k, k=k, dt_nom=case.get("dt_nom_current"),
               u_stage=ctx["u_stage"])
    for i in range(N):
        row["p_bar%d" % i] = float(ctx["p_bar"][i])
    row.update(dict(
        q_pre_min=q_pre_min, q_stage_min=min(q_stage_pairs.values()),
        q_post_min=min(q_post_pairs.values()),
        d_pre_min=d_pre_min, d_stage_min=d_mid_min, d_post_min=d_plus_min,
        ke_tr_pre=pre_q["ke_tr"], ke_tr_post=post_q["ke_tr"],
        ke_sp_pre=pre_q["ke_sp"], ke_sp_post=post_q["ke_sp"],
        W_pre=pre_q["w_pot"], W_post=post_q["w_pot"],
        Upair_pre=pre_q["u_pair"], Upair_post=post_q["u_pair"],
        E_pre=pre_q["e_tot"], E_post=post_q["e_tot"], delta_E=delta_e,
        W_drive=w_drive_step,
        D_resp=d_resp_step,
        D_contact_n=d_cn_step, D_contact_t=d_ct_step,
        D_contact_total=d_cn_step + d_ct_step, P_proj=0.0,
        R_disc=r_disc, work_scale=work_scale,
        dg_work_pair_resid=dg_work_pair_resid,
        damp_power_resid=damp_power_resid, dw_work_err=dw_work_err,
        net_stage_force_norm=net_force_norm,
        net_stage_torque_norm=net_torque_norm,
        newton_iters=newton["n_iter"], newton_scaled_resid=newton["scaled_resid"],
        omega_loc=b_stage["omega_loc"], lambda_loc=b_stage["lambda_loc"],
        k_omega=k * b_stage["omega_loc"], k_lambda=k * b_stage["lambda_loc"],
        omega_loc_post=b_post["omega_loc"], lambda_loc_post=b_post["lambda_loc"],
        k_omega_post=k * b_post["omega_loc"], k_lambda_post=k * b_post["lambda_loc"],
        omega_loc_screen_stage=scr["omega_loc"],
        pred_rel_motion=pred_rel, actual_rel_motion=actual_rel,
        dP_norm=float(np.linalg.norm(dp_vec)), dL_norm=float(np.linalg.norm(dl_vec)),
        Px_pre=float(pre_q["P"][0]), Py_pre=float(pre_q["P"][1]), Pz_pre=float(pre_q["P"][2]),
        Px_post=float(post_q["P"][0]), Py_post=float(post_q["P"][1]),
        Pz_post=float(post_q["P"][2]),
        Lx_pre=float(pre_q["L_tot"][0]), Ly_pre=float(pre_q["L_tot"][1]),
        Lz_pre=float(pre_q["L_tot"][2]),
        Lx_post=float(post_q["L_tot"][0]), Ly_post=float(post_q["L_tot"][1]),
        Lz_post=float(post_q["L_tot"][2])))
    for i in range(N):
        row["W_drive_%d" % i] = float(w_drive_per[i])
        row["D_resp_%d" % i] = float(d_resp_per[i])
    for pid in pids:
        sc = intl["pair_data"][pid]["sc"]
        row["d_pre_" + pid] = float(intl["pair_data"][pid]["d_minus"])
        row["d_stage_" + pid] = float(intl["pair_data"][pid]["d_stage"])
        row["d_post_" + pid] = float(intl["pair_data"][pid]["d_plus"])
        row["q_pre_" + pid] = q_pre_pairs[pid]
        row["q_stage_" + pid] = q_stage_pairs[pid]
        row["q_post_" + pid] = q_post_pairs[pid]
        row["wn_stage_" + pid] = float(sc["wn"])
        row["wt_norm_stage_" + pid] = float(sc["wt_norm"])
        row["D_cn_" + pid] = dc_n_pairs[pid]
        row["D_ct_" + pid] = dc_t_pairs[pid]
        row["pred_rel_" + pid] = pred_rel_by_pair[pid]
        row["actual_rel_" + pid] = actual_rel_by_pair[pid]
    state_p = dict(x=xp.copy(), v=vp.copy(), w=wp.copy(), z=zp.copy())
    diag = dict(xp=xp.copy(), xb=xb.copy(), xp_v=vp.copy(), wp=wp.copy(), zp=zp.copy(),
                vb=vb.copy(), wb=wb.copy(), zb=zb.copy(),
                F=intl["F"].copy(), tau=intl["tau"].copy(), gz=intl["gz"].copy(),
                q_pre_pairs=q_pre_pairs, q_stage_pairs=q_stage_pairs,
                q_post_pairs=q_post_pairs,
                dc_n_pairs=dc_n_pairs, dc_t_pairs=dc_t_pairs,
                dg_pair_resids=dg_pair_resids, dg_pair_terms=dg_pair_terms,
                pair_data={pid: dict(dg_g=intl["pair_data"][pid]["dg"]["g"].copy(),
                                     fc_i=intl["pair_data"][pid]["fc_i"].copy(),
                                     fc_j=intl["pair_data"][pid]["fc_j"].copy(),
                                     sc_f_d=intl["pair_data"][pid]["sc"]["f_d"].copy(),
                                     sc_tau_i=intl["pair_data"][pid]["sc"]["tau_i"].copy(),
                                     sc_tau_j=intl["pair_data"][pid]["sc"]["tau_j"].copy(),
                                     slip=intl["pair_data"][pid]["sc"]["slip"].copy(),
                                     wn=float(intl["pair_data"][pid]["sc"]["wn"]),
                                     wt_norm=float(intl["pair_data"][pid]["sc"]["wt_norm"]),
                                     abi=intl["pair_data"][pid]["sc"]["abi"].copy(),
                                     abj=intl["pair_data"][pid]["sc"]["abj"].copy(),
                                     f_d_pow=float(intl["pair_data"][pid]["sc"]["dc_t_pow"]
                                                   - intl["pair_data"][pid]["sc"]["dc_n_pow"]))
                           for pid in pids},
                net_stage_force_norm=net_force_norm,
                net_stage_torque_norm=net_torque_norm,
                b_stage=b_stage, b_post=b_post, screen=scr,
                pre_q=pre_q, post_q=post_q, dz=dz,
                w_drive_per=w_drive_per, d_resp_per=d_resp_per)
    return dict(accepted=True, state_p=state_p, row=row, k=k, t_start=t_start,
                reasons=reasons, contact_flags=contact_flags, cutoff_flags=cutoff_flags,
                q_pre_pairs=q_pre_pairs, q_stage_pairs=q_stage_pairs,
                q_post_pairs=q_post_pairs,
                q_pre=q_pre_min, q_stage=min(q_stage_pairs.values()),
                q_post=min(q_post_pairs.values()), diag=diag)
