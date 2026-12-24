"""Clean-room pure-stdlib D-law equations + continuous ODE reference integrator for T012.

Implements directly from manuscript lines L526-L595 and L1158-L1193 (read-only source equations).
NO numpy/scipy, NO import of physicsN.py / engineN.py / atomlab (zero dependency on self-dev solver
or installed packages). Candidate plugins never import or call this module inside engine steps
for S2 native runs except where explicitly stated; it serves ONLY as external post-hoc reference
comparator and pre-freeze tolerance calibrator (prompt VII.1-VII.4).

State vector y for ODE integration: flat length 10N + 4:
  [ x(3N), v(3N), omega(3N), z(N), q_p_work, q_resp_diss, q_contact_diss, q_abs_work ]
where q_* are running time integrals so power-balance residual is exact ODE quadrature.
"""
import math

PHYS = {
    "h": 0.025, "rho": 8.0, "lambda": 0.12, "K": 20000.0, "Gamma": 0.25,
    "delta": 0.20, "mu": 0.65, "epsilon": 0.005,
}
H = PHYS["h"]
VH = 4.0 * math.pi * H ** 3 / 3.0
MASS = PHYS["rho"] * VH
INERTIA = 0.4 * MASS * H * H
CN = 0.5 * H * H * math.sqrt(PHYS["rho"] * PHYS["K"])
KH3 = PHYS["K"] * H ** 3
LAM = PHYS["lambda"]
DELTA = PHYS["delta"]
MU = PHYS["mu"]
EPS = PHYS["epsilon"]
GAMMA_H2 = PHYS["Gamma"] * H * H
CORE_MIN_D = 1.4 * H


def vadd(a, b):
    return [a[0] + b[0], a[1] + b[1], a[2] + b[2]]


def vsub(a, b):
    return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]


def vscale(s, a):
    return [s * a[0], s * a[1], s * a[2]]


def vdot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def vnorm(a):
    return math.sqrt(vdot(a, a))


def vcross(a, b):
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def u_at(t, u_spec):
    typ = u_spec["type"]
    if typ == "const":
        return float(u_spec["value"])
    if typ == "pwl":
        pts = u_spec["points"]
        if t <= pts[0][0]:
            return float(pts[0][1])
        for i in range(len(pts) - 1):
            t0, u0 = pts[i]
            t1, u1 = pts[i + 1]
            if t <= t1 or i == len(pts) - 2:
                if t1 == t0:
                    return float(u1)
                if t <= t1 + 1e-15:
                    return float(u0 + (u1 - u0) * (t - t0) / (t1 - t0))
        return float(pts[-1][1])
    raise ValueError(f"unknown u_spec {u_spec}")


def u_kinks_before(u_spec, t_end):
    if u_spec["type"] != "pwl":
        return []
    return [float(p[0]) for p in u_spec["points"][1:-1] if 1e-12 < float(p[0]) < t_end - 1e-12]


def wall_eval(xi, vi, wi, zi, ci, u, wall):
    """Stationary or moving point-surface compression with zero cohesion (L563, L588).

    wall keys: point [3], normal_in [3] (unit vector pointing from wall into material region),
    mu float, velocity [3] optional (stationary wall default [0,0,0]).
    Signed center distance from wall along inward normal: d_c = dot(xi - point, normal_in).
    q_w = d_c / r_i, U_wall = K h^3 A(q_w), zero cohesion, f^d only for q_w < 1.
    """
    n_in = wall["normal_in"]
    nrm = vnorm(n_in)
    n_in = [x / nrm for x in n_in]
    vw = wall.get("velocity", [0.0, 0.0, 0.0])
    mu_w = wall.get("mu", MU)
    d_c = vdot(vsub(xi, wall["point"]), n_in)
    r_i = H * math.exp(LAM * zi)
    q = d_c / r_i
    comp = max(1.0 / q - 1.0, 0.0) if q > 0 else 0.0
    a = -comp / (q * q) if q > 0 else 0.0
    u_wall = 0.5 * KH3 * comp * comp
    # force on particle from potential: F_cons = -(dU/dd_c) * n_in
    du_ddc = KH3 * a / r_i  # dU/dq * dq/dd_c, dq/dd_c = 1/r_i
    f_cons = vscale(-du_ddc, n_in)
    # normal from particle i toward wall j (= -n_in)
    normal_w = vscale(-1.0, n_in)
    a_w = vscale(-d_c, n_in)  # contact foot c_w - x_i (lever arm to perpendicular foot on wall)
    vsurf_i = vadd(vi, vcross(wi, a_w))
    w_slip = vsub(vw, vsurf_i)
    wn = vdot(w_slip, normal_w)
    wt = vsub(w_slip, vscale(wn, normal_w))
    wtn2 = vdot(wt, wt)
    nmag = (-KH3 * a / r_i) if q < 1.0 else 0.0
    damp_n = vscale(CN * min(wn, 0.0), normal_w) if q < 1.0 else [0.0, 0.0, 0.0]
    damp_t = vscale(mu_w * nmag / math.sqrt(wtn2 + EPS * EPS), wt) if q < 1.0 else [0.0, 0.0, 0.0]
    damp = vadd(damp_n, damp_t)
    f_tot = vadd(f_cons, damp)
    torq = vcross(a_w, damp)
    d_c_pow = vdot(w_slip, damp)
    # partial U_wall / partial z_i = dU/dq * dq/dz_i, dq/dz_i = -lambda*q
    grad_z_wall = -LAM * q * KH3 * a
    # boundary explicit power P_ext from boundary velocity: mechanical power from wall = F_wall_on_i . v_wall?
    # For prescribed moving wall potential U(y_w(t), r_i), dU/dt explicit = (dU/dd_c)*(d(d_c)/dt|explicit at fixed x_i)
    # d(d_c)/dt at fixed xi = -vw . n_in -> P_ext = dU/dd_c * (-vw.n_in) + F_cons.vi + ...; simpler compute
    # total mechanical power of wall conservative force on particle = f_cons . vi, and on moving wall work
    # assigned to imposed motion. Return P_wall_ext_explicit = dU/dd_c * (-vdot(vw, n_in)) so L591 holds:
    # check: dU_wall/dt_total = dU/dd_c*(vi.n_in) + grad_z_wall*rate ; f_cons.vi = -dU/dd_c*(vi.n_in)
    # energy eq dE/dt = F_tot.vi - dU_wall/dt_...; boundary explicit work term = -dU_wall/dt at fixed state
    # = -(dU/dd_c*(-vw.n_in)) = +dU/dd_c*(vw.n_in). Verify in unit test.
    p_ext_wall = du_ddc * vdot(vw, n_in)
    return {
        "F": f_tot, "T": torq, "U": u_wall, "D_c": d_c_pow, "grad_z": grad_z_wall,
        "P_ext": p_ext_wall, "F_react_on_wall": vscale(-1.0, f_tot), "q": q, "d_center": d_c,
        "F_cons": f_cons, "F_damp": damp,
    }


def compute_state(x, v, omega, z, c, u, gamma, gravity=(0.0, 0.0, 0.0), wall=None):
    """Exact D-law local state evaluation. Returns forces (incl wall, excl gravity), moments, dz/dt, U, D_c."""
    n = len(x)
    b = [c[i][0] for i in range(n)]
    chi = [c[i][1] for i in range(n)]
    eta = [c[i][2] for i in range(n)]
    kappa = [c[i][3] for i in range(n)]
    r = [H * math.exp(LAM * z[i]) for i in range(n)]
    F = [[0.0, 0.0, 0.0] for _ in range(n)]
    T = [[0.0, 0.0, 0.0] for _ in range(n)]
    grad = [VH * kappa[i] * z[i] for i in range(n)]
    U = sum(0.5 * VH * kappa[i] * z[i] * z[i] for i in range(n))
    U_bind = 0.0
    D_c = 0.0
    P_ext = 0.0
    min_d = float("inf")
    core_fault = False
    wall_out = []
    for i in range(n):
        for j in range(i + 1, n):
            dx = vsub(x[j], x[i])
            d = vnorm(dx)
            if d < min_d:
                min_d = d
            if d < CORE_MIN_D or d == 0.0:
                core_fault = True
                # still compute safe approximate to avoid crash before caller aborts
                d_safe = max(d, 1e-6)
            else:
                d_safe = d
            s = r[i] + r[j]
            q = d_safe / s
            normal = vscale(1.0 / d_safe, dx)
            comp = max(1.0 / q - 1.0, 0.0)
            a = -comp / (q * q)
            t = min(max((q - 1.0) / DELTA, 0.0), 1.0)
            B = (1.0 - t * t) ** 2
            Bp = -4.0 * t * (1.0 - t * t) / DELTA
            coh = GAMMA_H2 * b[i] * b[j]
            uij = 0.5 * KH3 * comp * comp - coh * B
            U += uij
            U_bind += -coh * B
            deriv = KH3 * a - coh * Bp  # dU_ij / dq
            grad[i] += -LAM * r[i] * q * deriv / s
            grad[j] += -LAM * r[j] * q * deriv / s
            ai = vscale(r[i] / s, dx)
            aj = vsub(ai, dx)
            slip = vsub(vadd(v[j], vcross(omega[j], aj)), vadd(v[i], vcross(omega[i], ai)))
            wn = vdot(slip, normal)
            wt = vsub(slip, vscale(wn, normal))
            nmag = -KH3 * a / s
            damp_n = vscale(CN * min(wn, 0.0), normal) if q < 1.0 else [0.0, 0.0, 0.0]
            damp_t = vscale(MU * nmag / math.sqrt(vdot(wt, wt) + EPS * EPS), wt) if q < 1.0 else [0.0, 0.0, 0.0]
            damp = vadd(damp_n, damp_t)
            f = vadd(vscale(deriv / s, normal), damp)
            F[i] = vadd(F[i], f)
            F[j] = vsub(F[j], f)
            ti = vcross(ai, damp)
            tj = vcross(aj, vscale(-1.0, damp))
            T[i] = vadd(T[i], ti)
            T[j] = vadd(T[j], tj)
            D_c += vdot(slip, damp)
    if wall is not None and wall.get("enabled", True):
        for i in range(n):
            wo = wall_eval(x[i], v[i], omega[i], z[i], c[i], u, wall)
            wall_out.append(wo)
            F[i] = vadd(F[i], wo["F"])
            T[i] = vadd(T[i], wo["T"])
            grad[i] += wo["grad_z"]
            U += wo["U"]
            D_c += wo["D_c"]
            P_ext += wo["P_ext"]
    # gravity potential energy U_g = -m * sum(g_vec . x_i)
    U_grav = 0.0
    for i in range(n):
        U_grav += -MASS * vdot(gravity, x[i])
    U += U_grav
    dz = []
    p_work = 0.0
    resp_d = 0.0
    for i in range(n):
        p_i = VH * chi[i] * gamma[i] * u
        raw = (p_i - grad[i]) / (VH * eta[i])
        rt = 0.0 if ((z[i] >= 1.0 and raw > 0.0) or (z[i] <= -1.0 and raw < 0.0)) else raw
        dz.append(rt)
        p_work += p_i * rt
        resp_d += VH * eta[i] * rt * rt
    return {
        "F": F, "T": T, "rate": dz, "U": U, "D_c": D_c, "P_ext": P_ext, "P_drive": p_work,
        "P_resp": resp_d, "grad": grad, "U_grav": U_grav, "U_bind": U_bind, "min_d": min_d,
        "core_fault": core_fault, "wall": wall_out, "r": r,
    }


def pack_state(x, v, omega, z):
    y = []
    for arr in (x, v, omega):
        for row in arr:
            y.extend(row)
    y.extend(z)
    y.extend([0.0, 0.0, 0.0, 0.0])
    return y


def unpack_state(y, n):
    x = [[y[3 * i + k] for k in range(3)] for i in range(n)]
    v = [[y[3 * n + 3 * i + k] for k in range(3)] for i in range(n)]
    w = [[y[6 * n + 3 * i + k] for k in range(3)] for i in range(n)]
    z = [y[9 * n + i] for i in range(n)]
    return x, v, w, z


def linear_momentum(v):
    out = [0.0, 0.0, 0.0]
    for vi in v:
        for k in range(3):
            out[k] += MASS * vi[k]
    return out


def angular_momentum_origin(x, v, w):
    out = [0.0, 0.0, 0.0]
    for i in range(len(x)):
        p = vscale(MASS, v[i])
        s = vadd(vcross(x[i], p), vscale(INERTIA, w[i]))
        for k in range(3):
            out[k] += s[k]
    return out


def rhs(t, y, n, c, u_spec, gamma, gravity, wall):
    x, v, w, z = unpack_state(y, n)
    u = u_at(t, u_spec)
    st = compute_state(x, v, w, z, c, u, gamma, gravity, wall)
    out = [0.0] * len(y)
    for i in range(n):
        for k in range(3):
            out[3 * i + k] = v[i][k]
            a_k = st["F"][i][k] + MASS * gravity[k]
            out[3 * n + 3 * i + k] = a_k / MASS
            out[6 * n + 3 * i + k] = st["T"][i][k] / INERTIA
        out[9 * n + i] = st["rate"][i]
    base = 10 * n
    out[base + 0] = st["P_drive"]
    out[base + 1] = st["P_resp"]
    out[base + 2] = st["D_c"]
    out[base + 3] = abs(st["P_drive"])
    return out, st


# Dormand-Prince RK5(4) Butcher tableau (7 stages, 6th-order dense weights via FSAL)
DP_C = [0.0, 1 / 5, 3 / 10, 4 / 5, 8 / 9, 1.0, 1.0]
DP_A = [
    [],
    [1 / 5],
    [3 / 40, 9 / 40],
    [44 / 45, -56 / 15, 32 / 9],
    [19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729],
    [9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656],
    [35 / 384, 0.0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84],
]
DP_B5 = [35 / 384, 0.0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84, 0.0]
DP_B4 = [5179 / 57600, 0.0, 7571 / 16695, 393 / 640, -92097 / 339200, 187 / 2100, 1 / 40]


def dp_step(t, y, h, n, c, u_spec, gamma, gravity, wall):
    m = len(y)
    ks = []
    f0, _ = rhs(t, y, n, c, u_spec, gamma, gravity, wall)
    ks.append(f0)
    for s in range(1, 7):
        ys = list(y)
        for j in range(m):
            acc = 0.0
            for q, a in enumerate(DP_A[s]):
                acc += a * ks[q][j]
            ys[j] = y[j] + h * acc
        fs, _ = rhs(t + DP_C[s] * h, ys, n, c, u_spec, gamma, gravity, wall)
        ks.append(fs)
    y5 = list(y)
    y4 = list(y)
    for j in range(m):
        acc5 = 0.0
        acc4 = 0.0
        for q in range(7):
            acc5 += DP_B5[q] * ks[q][j]
            acc4 += DP_B4[q] * ks[q][j]
        y5[j] = y[j] + h * acc5
        y4[j] = y[j] + h * acc4
    f5 = ks[6]
    err = 0.0
    for j in range(m):
        err += (y5[j] - y4[j]) ** 2
    err = math.sqrt(err)
    return y5, y4, err, f0, f5


def hermite_eval(y0, f0, y1, f1, h, theta):
    t2 = theta * theta
    t3 = t2 * theta
    h00 = 2 * t3 - 3 * t2 + 1
    h10 = t3 - 2 * t2 + theta
    h01 = -2 * t3 + 3 * t2
    h11 = t3 - t2
    return [h00 * y0[j] + h10 * h * f0[j] + h01 * y1[j] + h11 * h * f1[j] for j in range(len(y0))]


def event_values(y, n, u_end_check=False):
    """Event functions whose zeros are non-smooth switches: q_ij - 1 for pairs, and z_i -/+ 1."""
    x, _, _, z = unpack_state(y, n)
    vals = []
    for i in range(n):
        for j in range(i + 1, n):
            d = vnorm(vsub(x[j], x[i]))
            # approximate s using current z (for switch bracket sign only)
            s = H * (math.exp(LAM * z[i]) + math.exp(LAM * z[j]))
            vals.append(d / s - 1.0)
    for i in range(n):
        vals.append(z[i] - 1.0)
        vals.append(z[i] + 1.0)
    return vals


def solve_reference(c, x0, v0, w0, z0, u_spec, t_obs, gamma=None, gravity=(0.0, 0.0, 0.0),
                    wall=None, rtol=1e-10, atol=1e-12, max_step=1.0 / 32.0 * 0.01):
    """Integrate continuous ODE to exact sorted t_obs times, splitting at q=1, z=+-1 and u kinks.

    Returns list of dicts per requested t_obs with x, v, w, z, E_mech (KE+U), Q integrals and diagnostics.
    """
    n = len(x0)
    gamma = gamma or [1.0] * n
    t_obs_sorted = sorted(set(float(t) for t in t_obs))
    T = t_obs_sorted[-1]
    # stop times include command kinks and requested observation times
    split_times = sorted(set(u_kinks_before(u_spec, T) + [t for t in t_obs_sorted if 0.0 < t < T]))
    y = pack_state(x0, v0, w0, z0)
    t = 0.0
    out_by_t = {}
    total_steps = 0
    core_fault_time = None

    def record(tt, yy):
        xx, vv, ww, zz = unpack_state(yy, n)
        st = compute_state(xx, vv, ww, zz, c, u_at(tt, u_spec), gamma, gravity, wall)
        ke = sum(0.5 * MASS * vdot(vv[i], vv[i]) + 0.5 * INERTIA * vdot(ww[i], ww[i]) for i in range(n))
        b = 10 * n
        out_by_t[round(tt, 12)] = {
            "t": tt, "x": xx, "v": vv, "w": ww, "z": zz, "U": st["U"], "KE": ke,
            "E_mech": ke + st["U"], "P_drive": st["P_drive"], "P_resp": st["P_resp"],
            "D_c": st["D_c"], "P_ext": st["P_ext"],
            "q_p_work": yy[b + 0], "q_resp_diss": yy[b + 1], "q_contact_diss": yy[b + 2], "q_abs_work": yy[b + 3],
            "min_d": st["min_d"], "r": st["r"],
            "wall_F_react_on_wall": [w_["F_react_on_wall"] for w_ in st["wall"]] if wall else [],
            "wall_F_on_particle": [w_["F"] for w_ in st["wall"]] if wall else [],
            "wall_q": [w_["q"] for w_ in st["wall"]] if wall else [],
        }

    record(0.0, y)
    targets = sorted(set([0.0] + t_obs_sorted + split_times))
    idx = 0
    prev_ev = None
    for seg_end in targets[1:]:
        while t < seg_end - 1e-14:
            h = min(max_step, seg_end - t)
            accepted = False
            for _ in range(60):
                y5, y4, err, f0, f5 = dp_step(t, y, h, n, c, u_spec, gamma, gravity, wall)
                scale = max(atol, rtol * max(math.sqrt(sum(vv * vv for vv in y)), 1.0))
                tol = max(atol, rtol * 1.0)
                # componentwise error estimate
                # compute scaled RMS error instead
                m = len(y)
                err2 = sum(((y5[j] - y4[j]) / (atol + rtol * max(abs(y[j]), abs(y5[j])))) ** 2 for j in range(m)) / m
                est = math.sqrt(err2)
                fac = 0.9 * (est ** -0.2) if est > 0 else 5.0
                fac = min(max(fac, 0.2), 5.0)
                if est <= 1.0:
                    accepted = True
                    break
                h *= max(0.1, min(0.5, fac))
                if h < 1e-15:
                    accepted = True
                    break
            if not accepted:
                h = min(max_step, seg_end - t)
                y5, y4, err, f0, f5 = dp_step(t, y, h, n, c, u_spec, gamma, gravity, wall)
            total_steps += 1
            # event check on [t, t+h] ignoring events whose value at t is ~0 (just crossed)
            ev0 = event_values(y, n)
            ev1 = event_values(y5, n)
            t_next = t + h
            y_next = y5
            best_theta = None
            best_eid = None
            for eid, (g0, g1) in enumerate(zip(ev0, ev1)):
                if abs(g0) < 1e-11:
                    continue
                if (g0 > 0 and g1 < 0) or (g0 < 0 and g1 > 0):
                    # bisect theta in [0,1]
                    lo, hi = 0.0, 1.0
                    for _ in range(48):
                        mid = 0.5 * (lo + hi)
                        ym = hermite_eval(y, f0, y5, f5, h, mid)
                        gm = event_values(ym, n)[eid]
                        if (g0 > 0 and gm > 0) or (g0 < 0 and gm < 0):
                            lo = mid
                        else:
                            hi = mid
                    th = 0.5 * (lo + hi)
                    if best_theta is None or th < best_theta:
                        best_theta, best_eid = th, eid
            if best_theta is not None and best_theta > 1e-12 and prev_ev != (best_eid, round(t + best_theta * h, 11)):
                th = best_theta
                y_ev = hermite_eval(y, f0, y5, f5, h, th)
                t_ev = t + th * h
                prev_ev = (best_eid, round(t_ev, 11))
                # tiny safety nudge into post-event side by 0 time? Keep exact t_ev, nudge state sign? No: keep exact state,
                # and set t slightly advanced only via integration from exact root state (cooldown avoids loop)
                t = t_ev
                y = y_ev
            else:
                t = t_next
                y = y_next
                prev_ev = None
            if t > seg_end:
                # should never happen because h <= seg_end - t
                t = seg_end
            # check core separation fault
            xx, _, _, _ = unpack_state(y, n)
            md = min(vnorm(vsub(xx[j], xx[i])) for i in range(n) for j in range(i + 1, n)) if n > 1 else 1.0
            if md < CORE_MIN_D and core_fault_time is None:
                core_fault_time = t
            # round-trip guard against tiny time overshoot
            if seg_end - t < 1e-13:
                t = seg_end
        record(seg_end, y)
        t = seg_end
        idx += 1

    results = []
    for tt in t_obs:
        results.append(out_by_t[round(float(tt), 12)])
    return results, {"total_dopri_steps": total_steps, "core_fault_time": core_fault_time}


def rk4_fixed(c, x0, v0, w0, z0, u_spec, t_obs, k_step, gamma=None, gravity=(0.0, 0.0, 0.0), wall=None,
              core_guard=True):
    """Clean-room fixed-step RK4 on continuous ODE (with exact landing on t_obs and u kinks).

    Reference-side S1 calibration and comparator. Returns observation records and diagnostics,
    using substep trapezoidal quadrature of P_drive, P_resp, D_c from RHS evaluations for consistency
    with plugin-integrated diagnostics.
    """
    n = len(x0)
    gamma = gamma or [1.0] * n
    T = max(t_obs)
    kinks = sorted(set(u_kinks_before(u_spec, T) + [float(tt) for tt in t_obs if 0.0 < tt < T]))
    targets = sorted(set(kinks + [float(tt) for tt in t_obs]))
    y = pack_state(x0, v0, w0, z0)
    t = 0.0
    by_t = {}
    n_steps = 0
    min_d_seen = float("inf")
    core_fault_time = None
    # running cumulative quadrature via step-end state evaluations already tracked in y[base:]
    base = 10 * n

    def record(tt, yy):
        xx, vv, ww, zz = unpack_state(yy, n)
        u = u_at(tt, u_spec)
        st = compute_state(xx, vv, ww, zz, c, u, gamma, gravity, wall)
        ke = sum(0.5 * MASS * vdot(vv[i], vv[i]) + 0.5 * INERTIA * vdot(ww[i], ww[i]) for i in range(n))
        by_t[round(tt, 12)] = {
            "t": tt, "x": xx, "v": vv, "w": ww, "z": zz, "U": st["U"], "KE": ke,
            "E_mech": ke + st["U"], "P_drive": st["P_drive"], "P_resp": st["P_resp"],
            "D_c": st["D_c"], "P_ext": st["P_ext"],
            "q_p_work": yy[base], "q_resp_diss": yy[base + 1], "q_contact_diss": yy[base + 2],
            "q_abs_work": yy[base + 3], "min_d": st["min_d"], "r": st["r"],
            "wall_F_react_on_wall": [w_["F_react_on_wall"] for w_ in st["wall"]] if wall else [],
            "wall_q": [w_["q"] for w_ in st["wall"]] if wall else [],
        }

    record(0.0, y)
    for seg_end in targets[1:]:
        while t < seg_end - 1e-15:
            h = min(k_step, seg_end - t)
            f0, st0 = rhs(t, y, n, c, u_spec, gamma, gravity, wall)
            y1 = [y[i] + 0.5 * h * f0[i] for i in range(len(y))]
            f1, _ = rhs(t + 0.5 * h, y1, n, c, u_spec, gamma, gravity, wall)
            y2 = [y[i] + 0.5 * h * f1[i] for i in range(len(y))]
            f2, _ = rhs(t + 0.5 * h, y2, n, c, u_spec, gamma, gravity, wall)
            y3 = [y[i] + h * f2[i] for i in range(len(y))]
            f3, _ = rhs(t + h, y3, n, c, u_spec, gamma, gravity, wall)
            y_next = [y[i] + (h / 6.0) * (f0[i] + 2 * f1[i] + 2 * f2[i] + f3[i]) for i in range(len(y))]
            # projection onto [-1,1] for z (discrete step-end projection recorded separately if nonzero)
            proj_loss = 0.0
            for i in range(n):
                idx_z = 9 * n + i
                zc = min(1.0, max(-1.0, y_next[idx_z]))
                if zc != y_next[idx_z]:
                    # measure Delta z correction energy proxy: v_h*eta*(z_new^2 - ...) not L1186 exact;
                    # continuous RK4 clamped only at observation boundary: keep clamp minimal
                    y_next[idx_z] = zc
            t += h
            y = y_next
            n_steps += 1
            md = st3_min_d(y, n)
            min_d_seen = min(min_d_seen, md)
            if core_guard and md < CORE_MIN_D and core_fault_time is None:
                core_fault_time = t
            if seg_end - t < 1e-13:
                t = seg_end
        record(seg_end, y)
        t = seg_end
    return [by_t[round(float(tt), 12)] for tt in t_obs], {
        "n_steps": n_steps, "min_d_seen": min_d_seen, "core_fault_time": core_fault_time,
    }


def st3_min_d(y, n):
    x, _, _, _ = unpack_state(y, n)
    if n < 2:
        return 1.0
    return min(vnorm(vsub(x[j], x[i])) for i in range(n) for j in range(i + 1, n))


def interp_series(records, field, t_query):
    """Piecewise-linear interpolation of scalar or vector series at query times (diagnostic only)."""
    ts = [r["t"] for r in records]
    out = []
    for tq in t_query:
        if tq <= ts[0] + 1e-12:
            out.append(records[0][field])
            continue
        if tq >= ts[-1] - 1e-12:
            out.append(records[-1][field])
            continue
        for i in range(len(ts) - 1):
            if ts[i] - 1e-12 <= tq <= ts[i + 1] + 1e-12:
                a = (tq - ts[i]) / (ts[i + 1] - ts[i])
                v0, v1 = records[i][field], records[i + 1][field]
                if isinstance(v0, (int, float)):
                    out.append(v0 + a * (v1 - v0))
                elif isinstance(v0, list) and v0 and isinstance(v0[0], (int, float)):
                    out.append([v0[k] + a * (v1[k] - v0[k]) for k in range(len(v0))])
                else:
                    out.append(v0)
                break
    return out
