"""Independent pure-Python three-particle reference for law D (no numpy, no physics3 import).

Written directly from manuscript lines 526-588 and 1167-1174 using scalar vector algebra.
Used as the expected-value source for Layer 1 checks and as an independent comparator for
author atomlab.material.internal (author function only as cross-check, not sole oracle).
"""
import math


def _sub(a, b):
    return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]


def _add(a, b):
    return [a[0] + b[0], a[1] + b[1], a[2] + b[2]]


def _scale(a, s):
    return [a[0] * s, a[1] * s, a[2] * s]


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def _norm(a):
    return math.sqrt(_dot(a, a))


def _ab_derivs(q, delta):
    if q < 1.0:
        comp = 1.0 / q - 1.0
        ap = -comp / (q * q)
        app = 1.0 / (q ** 4) + 2.0 * comp / (q ** 3)
    else:
        ap = 0.0
        app = 0.0
    if q <= 1.0:
        b = 1.0
        bp = 0.0
        bpp = 0.0
    elif q >= 1.0 + delta:
        b = 0.0
        bp = 0.0
        bpp = 0.0
    else:
        t = (q - 1.0) / delta
        b = (1.0 - t * t) ** 2
        bp = -4.0 * t * (1.0 - t * t) / delta
        bpp = 4.0 * (3.0 * t * t - 1.0) / (delta * delta)
    return ap, app, b, bp, bpp


def pair_potential(d, zi, zj, bi, bj, p):
    h = p["h"]
    s = h * math.exp(p["lambda"] * zi) + h * math.exp(p["lambda"] * zj)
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


def pair_curvature_blocks(d, zi, zj, bi, bj, p):
    """Independent analytic U_d, U_dd and pair response-Hessian scalar contributions."""
    h = p["h"]
    lam = p["lambda"]
    ri = h * math.exp(lam * zi)
    rj = h * math.exp(lam * zj)
    s = ri + rj
    q = d / s
    ap, app, b, bp, bpp = _ab_derivs(q, p["delta"])
    uq = p["K"] * h ** 3 * ap - p["Gamma"] * h ** 2 * bi * bj * bp
    uqq = p["K"] * h ** 3 * app - p["Gamma"] * h ** 2 * bi * bj * bpp
    ud = uq / s
    udd = uqq / (s * s)
    u0 = lam * ri / s
    u1 = lam * rj / s
    qzi = -q * u0
    qzj = -q * u1
    qzzii = q * u0 * (u0 - u1)
    qzzjj = q * u1 * (u1 - u0)
    qzzij = 2.0 * q * u0 * u1
    hz_ii = uqq * qzi * qzi + uq * qzzii
    hz_jj = uqq * qzj * qzj + uq * qzzjj
    hz_ij = uqq * qzi * qzj + uq * qzzij
    return dict(u_d=ud, u_dd=udd, hz_ii=hz_ii, hz_jj=hz_jj, hz_ij=hz_ij,
                q=q, s=s, ri=ri, rj=rj)


def total_potential(state, c, p):
    h = p["h"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    z = state["z"]
    x = state["x"]
    u = 0.5 * vol * sum(c[i][3] * z[i] * z[i] for i in range(3))
    for i in range(3):
        for j in range(i + 1, 3):
            d = _norm(_sub(x[j], x[i]))
            u += pair_potential(d, z[i], z[j], c[i][0], c[j][0], p)
    return u


def evaluate(state, c, gamma, u_cmd, p):
    """Return dict with potential, per-particle force/torque/internal gradient/rate,
    drive, per-pair contact loss, total contact loss and mechanical dissipative power."""
    h = p["h"]
    lam = p["lambda"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    x = [[float(v) for v in state["x"][i]] for i in range(3)]
    v = [[float(v) for v in state["v"][i]] for i in range(3)]
    w = [[float(v) for v in state["w"][i]] for i in range(3)]
    z = [float(v) for v in state["z"]]
    r = [h * math.exp(lam * z[i]) for i in range(3)]
    F = [[0.0, 0.0, 0.0] for _ in range(3)]
    Fc = [[0.0, 0.0, 0.0] for _ in range(3)]
    T = [[0.0, 0.0, 0.0] for _ in range(3)]
    grad = [vol * c[i][3] * z[i] for i in range(3)]
    potential = 0.5 * vol * sum(c[i][3] * z[i] * z[i] for i in range(3))
    pair_loss = {}
    pair_loss_n = {}
    pair_loss_t = {}
    pair_q = {}
    pair_wn = {}
    pair_wt = {}
    pair_force = {}
    pair_torque = {}
    cn = 0.5 * h * h * math.sqrt(p["rho"] * p["K"])
    mu = p["mu"]
    eps = p["epsilon"]
    delta = p["delta"]
    K = p["K"]
    Gamma = p["Gamma"]
    for i in range(3):
        for j in range(i + 1, 3):
            dx = _sub(x[j], x[i])
            d = _norm(dx)
            n = _scale(dx, 1.0 / d)
            s = r[i] + r[j]
            q = d / s
            ap, app, b, bp, bpp = _ab_derivs(q, delta)
            U = K * h ** 3 * (0.5 * ((1.0 / q - 1.0) ** 2) if q < 1.0 else 0.0) \
                - Gamma * h ** 2 * c[i][0] * c[j][0] * b
            potential += U
            Uq = K * h ** 3 * ap - Gamma * h ** 2 * c[i][0] * c[j][0] * bp
            Ud = Uq / s
            fc = _scale(n, Ud)
            Fc[i] = _add(Fc[i], fc)
            Fc[j] = _sub(Fc[j], fc)
            F[i] = _add(F[i], fc)
            F[j] = _sub(F[j], fc)
            # internal state gradients from this pair (manuscript line 585)
            g_i = -lam * (r[i] / s) * q * Uq
            g_j = -lam * (r[j] / s) * q * Uq
            grad[i] += g_i
            grad[j] += g_j
            # contact quantities
            cp = _add(x[i], _scale(dx, r[i] / s))
            ai = _sub(cp, x[i])
            aj = _sub(cp, x[j])
            slip = _sub(_add(v[j], _cross(w[j], aj)), _add(v[i], _cross(w[i], ai)))
            wn = _dot(slip, n)
            wt = _sub(slip, _scale(n, wn))
            wt2 = _dot(wt, wt)
            N = K * h ** 3 * (-ap) / s
            if q < 1.0:
                fd = _add(_scale(n, cn * max(0.0, -wn) * (-1.0)),
                          _scale(wt, mu * N / math.sqrt(wt2 + eps * eps)))
                dcn = cn * max(0.0, -wn) ** 2
                dct = mu * N * wt2 / math.sqrt(wt2 + eps * eps)
            else:
                fd = [0.0, 0.0, 0.0]
                dcn = 0.0
                dct = 0.0
            F[i] = _add(F[i], fd)
            F[j] = _sub(F[j], fd)
            ti = _cross(ai, fd)
            tj = _cross(aj, _scale(fd, -1.0))
            T[i] = _add(T[i], ti)
            T[j] = _add(T[j], tj)
            pid = f"{i}{j}"
            pair_loss_n[pid] = dcn
            pair_loss_t[pid] = dct
            pair_loss[pid] = dcn + dct
            pair_q[pid] = q
            pair_wn[pid] = wn
            pair_wt[pid] = _norm(wt)
            pair_force[pid] = fd
            pair_torque[pid] = ti
    drive = [vol * c[i][1] * gamma[i] * u_cmd for i in range(3)]
    rate = []
    for i in range(3):
        ri = (drive[i] - grad[i]) / (vol * c[i][2])
        if (z[i] >= 1.0 and ri > 0.0) or (z[i] <= -1.0 and ri < 0.0):
            ri = 0.0
        rate.append(ri)
    loss = sum(pair_loss.values())
    power = sum(drive[i] * rate[i] for i in range(3))
    # mechanical power of the dissipative forces and moments only (pairwise, once per pair)
    mech_diss_power = 0.0
    for i in range(3):
        for j in range(i + 1, 3):
            pid = f"{i}{j}"
            fd = pair_force[pid]
            cp = _add(x[i], _scale(_sub(x[j], x[i]), r[i] / (r[i] + r[j])))
            ti = _cross(_sub(cp, x[i]), fd)
            tj = _cross(_sub(cp, x[j]), _scale(fd, -1.0))
            mech_diss_power += _dot(fd, v[i]) + _dot(_scale(fd, -1.0), v[j]) + _dot(ti, w[i]) + _dot(tj, w[j])
    return dict(potential=potential, force=F, conservative_force=Fc, torque=T, grad=grad, rate=rate,
                drive=drive, power=power, loss=loss, pair_loss=pair_loss,
                pair_loss_n=pair_loss_n, pair_loss_t=pair_loss_t,
                pair_q=pair_q, pair_wn=pair_wn, pair_wt=pair_wt,
                pair_force=pair_force, mech_diss_power=mech_diss_power)
