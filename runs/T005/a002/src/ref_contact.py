"""Independent two-particle reference from manuscript formulas (T005).

Implementation rules:
- Standard library math and plain 3-tuples only. No numpy, no atomlab import.
- Formulas come directly from manuscript lines 526-566, not from copying the
  vectorized expressions in atomlab/material.py.
- Particle index 0 corresponds to manuscript particle i; index 1 to manuscript j.
"""
import math


def vadd(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def vsub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def vscale(s, a):
    return (s * a[0], s * a[1], s * a[2])


def vdot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def vcross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def vnorm(a):
    return math.sqrt(vdot(a, a))


def neg(a):
    return (-a[0], -a[1], -a[2])


def potential_q(q, p, b0, b1):
    """Manuscript eq. potential (lines 528-535): U_ij as a scalar function of q."""
    h = p["h"]
    comp = max(1.0 / q - 1.0, 0.0)
    t = min(max((q - 1.0) / p["delta"], 0.0), 1.0)
    B = (1.0 - t * t) ** 2
    return p["K"] * h ** 3 * 0.5 * comp * comp - p["Gamma"] * h * h * b0 * b1 * B


def evaluate_state(state, p):
    """Compute reference conservative+dissipative pair outputs for one frozen state.

    state keys: x, v, spin, z, b, u (u unused by contact/conservative mechanics).
    Only a single two-point pair is modeled here; on-site W does not affect
    contact forces, spin moments, or loss.
    """
    h = p["h"]
    lam = p["lambda"]
    delta = p["delta"]
    K = p["K"]
    G = p["Gamma"]
    mu = p["mu"]
    eps = p["epsilon"]
    rho = p["rho"]

    x0 = tuple(state["x"][0])
    x1 = tuple(state["x"][1])
    v0 = tuple(state["v"][0])
    v1 = tuple(state["v"][1])
    om0 = tuple(state["spin"][0])
    om1 = tuple(state["spin"][1])
    z0 = float(state["z"][0])
    z1 = float(state["z"][1])
    b0 = float(state["b"][0])
    b1 = float(state["b"][1])

    # Line 526: radii and dimensionless separation.
    r0 = h * math.exp(lam * z0)
    r1 = h * math.exp(lam * z1)
    dx = vsub(x1, x0)
    d = vnorm(dx)
    s = r0 + r1
    q = d / s
    n = vscale(1.0 / d, dx)

    # Line 543: shared contact point and lever arms from each center.
    c = vadd(x0, vscale(r0 / s, dx))
    arm0 = vsub(c, x0)
    arm1 = vsub(c, x1)

    # Lines 545-546: surface velocities and relative slip w.
    surf0 = vadd(v0, vcross(om0, arm0))
    surf1 = vadd(v1, vcross(om1, arm1))
    w = vsub(surf1, surf0)
    wn = vdot(n, w)
    wt = vsub(w, vscale(wn, n))
    wt_norm2 = vdot(wt, wt)

    # Lines 528 and 547: normal load from -A'(q).
    if q < 1.0:
        comp = 1.0 / q - 1.0
        minus_Aprime = comp / (q * q)
        Aprime = -minus_Aprime
    else:
        comp = 0.0
        minus_Aprime = 0.0
        Aprime = 0.0
    Nij = K * h ** 3 * minus_Aprime / s

    # B'(q) from line 530-532 for conservative radial derivative.
    if 1.0 < q < 1.0 + delta:
        t = (q - 1.0) / delta
        Bprime = -4.0 * t * (1.0 - t * t) / delta
    else:
        Bprime = 0.0

    # Line 538: conservative force on i is (dU_ij/dd) n; on j its negative.
    dU_dd = (K * h ** 3 * Aprime - G * h * h * b0 * b1 * Bprime) / s
    f_c_on_i = vscale(dU_dd, n)

    # Lines 549-555: dissipative force on i for q<1, zero outside compression.
    c_n = 0.5 * h * h * math.sqrt(rho * K)
    if q < 1.0:
        wn_compress = max(-wn, 0.0)  # [-w_n]_+
        f_normal_i = vscale(c_n * wn_compress, neg(n))
        slip_norm_factor = math.sqrt(wt_norm2 + eps * eps)
        f_tang_i = vscale(mu * Nij / slip_norm_factor, wt)
        f_d_on_i = vadd(f_normal_i, f_tang_i)
        loss_ref = c_n * (wn_compress ** 2) + mu * Nij * wt_norm2 / slip_norm_factor
        loss_normal = c_n * (wn_compress ** 2)
        loss_tang = mu * Nij * wt_norm2 / slip_norm_factor
    else:
        f_normal_i = (0.0, 0.0, 0.0)
        f_tang_i = (0.0, 0.0, 0.0)
        f_d_on_i = (0.0, 0.0, 0.0)
        loss_ref = 0.0
        loss_normal = 0.0
        loss_tang = 0.0

    # Scatter to pair indices 0 and 1 (line 549, 558, 560).
    dF0 = f_d_on_i
    dF1 = neg(f_d_on_i)
    dT0 = vcross(arm0, dF0)
    dT1 = vcross(arm1, dF1)

    F0 = vadd(f_c_on_i, dF0)
    F1 = neg(F0)
    T0 = dT0  # Central D-law pair force gives zero conservative spin moment.
    T1 = dT1

    # Power delivered TO the particles by dissipative forces and moments (line 562).
    power_on_particles = (
        vdot(dF0, v0) + vdot(dT0, om0) + vdot(dF1, v1) + vdot(dT1, om1)
    )
    u_pair = potential_q(q, p, b0, b1)
    vol = 4.0 * math.pi * h ** 3 / 3.0
    kappa0 = float(state["kappa"][0]) if "kappa" in state else 1.0
    kappa1 = float(state["kappa"][1]) if "kappa" in state else 1.0
    W = 0.5 * vol * (kappa0 * z0 * z0 + kappa1 * z1 * z1)

    return {
        "r0": r0, "r1": r1, "s": s, "d": d, "q": q,
        "n": list(n), "contact_point": list(c),
        "arm0": list(arm0), "arm1": list(arm1),
        "w": list(w), "wn": wn, "wt": list(wt),
        "wt_norm": math.sqrt(wt_norm2),
        "Nij": Nij, "c_n": c_n,
        "dU_dd": dU_dd, "U_pair": u_pair, "W": W, "energy_ref": W + u_pair,
        "f_c_on_i": list(f_c_on_i),
        "f_normal_i": list(f_normal_i), "f_tang_i": list(f_tang_i),
        "dF0": list(dF0), "dF1": list(dF1),
        "dT0": list(dT0), "dT1": list(dT1),
        "F0": list(F0), "F1": list(F1), "T0": list(T0), "T1": list(T1),
        "loss_ref": loss_ref, "loss_normal": loss_normal, "loss_tang": loss_tang,
        "power_on_particles_ref": power_on_particles,
        "power_plus_loss_ref": power_on_particles + loss_ref,
    }


def run_self_checks(p, cases):
    """Validate the reference arithmetic without calling any author code."""
    failures = []
    max_power_resid = 0.0

    # Hand-computed exact case 1: pure normal approach at q=0.8 along x.
    s = 2.0 * p["h"]
    d = 0.8 * s
    st1 = {
        "x": [[0.0, 0.0, 0.0], [d, 0.0, 0.0]],
        "v": [[0.2, 0.0, 0.0], [-0.5, 0.0, 0.0]],
        "spin": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
        "z": [0.0, 0.0], "b": [1.0, 1.0], "kappa": [1.0, 1.0],
    }
    r1 = evaluate_state(st1, p)
    exp_dF0_1 = [-0.125 * 0.7, 0.0, 0.0]
    for a, b in zip(r1["dF0"], exp_dF0_1):
        if abs(a - b) > 1e-13:
            failures.append("selfcheck normal dF0 mismatch")
    if abs(r1["loss_ref"] - 0.125 * 0.49) > 1e-13:
        failures.append("selfcheck normal loss mismatch")
    if max(abs(x) for x in r1["dT0"]) > 1e-14:
        failures.append("selfcheck normal torque should vanish")

    # Hand-computed exact case 3: pure spin about z with normal along x.
    d3 = 0.9 * s
    st3 = {
        "x": [[0.0, 0.0, 0.0], [d3, 0.0, 0.0]],
        "v": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
        "spin": [[0.0, 0.0, 1.0], [0.0, 0.0, 0.0]],
        "z": [0.0, 0.0], "b": [1.0, 1.0], "kappa": [1.0, 1.0],
    }
    r3 = evaluate_state(st3, p)
    # arm0 = (0.0225,0,0), spin0 x arm0 = (0,0.0225,0), so w = (0,-0.0225,0).
    if abs(r3["wn"]) > 1e-15 or abs(r3["w"][1] - (-0.0225)) > 1e-15:
        failures.append("selfcheck spin w mismatch")
    if not (r3["dF0"][1] < 0.0 and abs(r3["dF0"][0]) < 1e-15 and r3["loss_ref"] > 0.0):
        failures.append("selfcheck spin friction direction/sign mismatch")
    if not (r3["dT0"][2] < 0.0 and r3["power_on_particles_ref"] < 0.0):
        failures.append("selfcheck spin torque power sign mismatch")

    # Check all frozen cases: reference nonnegative loss and power balance.
    for c in cases:
        r = evaluate_state(c["state"], p)
        res = abs(r["power_plus_loss_ref"])
        # Full term scale including moments and angular velocity:
        terms = [r["dF0"][k] * c["state"]["v"][0][k] for k in range(3)]
        terms += [r["dT0"][k] * c["state"]["spin"][0][k] for k in range(3)]
        terms += [r["dF1"][k] * c["state"]["v"][1][k] for k in range(3)]
        terms += [r["dT1"][k] * c["state"]["spin"][1][k] for k in range(3)]
        scale_full = abs(r["loss_ref"]) + sum(abs(t) for t in terms)
        max_power_resid = max(max_power_resid, res)
        if res > 1e-12 + 1e-12 * scale_full:
            failures.append("selfcheck reference power identity failed: " + c["id"])
        if r["loss_ref"] < -1e-15:
            failures.append("selfcheck reference negative loss: " + c["id"])
        if r["d"] < 1.4 * p["h"] and not c.get("expect_core_fault", False):
            failures.append("selfcheck core separation below 1.4h: " + c["id"])

    return {
        "pass": len(failures) == 0,
        "failures": failures,
        "max_ref_power_residual_over_cases": max_power_resid,
        "case_count": len(cases),
    }
