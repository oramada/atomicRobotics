"""Independent pure-stdlib implementation of manuscript Appendix B.1 pair interaction.

Derived from the paper equations (B.1)-(B.2) and the stated force definition:
    n = (x_j - x_i)/d,   r_i = h exp(lambda z_i),   s = r_i + r_j,   q = d/s
    U_ij = K h^3 A(q) - Gamma h^2 b_i b_j B(q)
    A(q) = 0.5 * max(1/q - 1, 0)^2
    B(q) = 1                              (q <= 1)
           (1 - ((q-1)/delta)^2)^2        (1 < q < 1+delta)
           0                              (q >= 1+delta)
    f_i = (dU_ij/dd) n,   f_j = -f_i

No function here is copied from atomlab; only the paper's scalar formulas are used.
"""

import math


def A_and_derivative(q):
    if q < 1.0:
        comp = 1.0 / q - 1.0
        return 0.5 * comp * comp, -comp / (q * q)
    return 0.0, 0.0


def B_and_derivative(q, delta):
    if q <= 1.0:
        return 1.0, 0.0
    if q < 1.0 + delta:
        t = (q - 1.0) / delta
        value = (1.0 - t * t) ** 2
        derivative = -4.0 * t * (1.0 - t * t) / delta
        return value, derivative
    return 0.0, 0.0


def radii(z, h, lam):
    return h * math.exp(lam * z[0]), h * math.exp(lam * z[1])


def energy_at_q(q, bi, bj, p):
    h = p["h"]
    delta = p["delta"]
    A, _ = A_and_derivative(q)
    B, _ = B_and_derivative(q, delta)
    return p["K"] * h ** 3 * A - p["Gamma"] * h ** 2 * bi * bj * B


def slope_at_q(q, bi, bj, s, p):
    """dU/dd at given q with radii sum s, i.e. (1/s) dU/dq."""
    h = p["h"]
    delta = p["delta"]
    _, dA = A_and_derivative(q)
    _, dB = B_and_derivative(q, delta)
    return (p["K"] * h ** 3 * dA - p["Gamma"] * h ** 2 * bi * bj * dB) / s


def potential_from_coords(xi, xj, bi, bj, zi, zj, p):
    """Evaluate U_ij(x_i, x_j) from coordinates and fixed internal state."""
    h = p["h"]
    dx = [xj[k] - xi[k] for k in range(3)]
    d = math.sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2])
    ri, rj = radii((zi, zj), h, p["lambda"])
    s = ri + rj
    q = d / s
    return energy_at_q(q, bi, bj, p)


def analytic_pair(xi, xj, bi, bj, zi, zj, p):
    """Return U, force on i, force on j, d, q, radii sum."""
    h = p["h"]
    dx = [xj[k] - xi[k] for k in range(3)]
    d = math.sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2])
    n = [dx[k] / d for k in range(3)]
    ri, rj = radii((zi, zj), h, p["lambda"])
    s = ri + rj
    q = d / s
    A, dA = A_and_derivative(q)
    B, dB = B_and_derivative(q, p["delta"])
    U = p["K"] * h ** 3 * A - p["Gamma"] * h ** 2 * bi * bj * B
    dU_dd = (p["K"] * h ** 3 * dA - p["Gamma"] * h ** 2 * bi * bj * dB) / s
    fi = [dU_dd * n[k] for k in range(3)]
    fj = [-fi[k] for k in range(3)]
    return {
        "U": U,
        "force_i": fi,
        "force_j": fj,
        "d": d,
        "q": q,
        "s": s,
        "n": n,
    }


def boundary_side_limits(q0, bi, bj, p):
    """Exact one-sided analytic limits of U and dU/dd at q0 in {1, 1+delta}."""
    h = p["h"]
    delta = p["delta"]
    s = 2.0 * h
    k = p["K"] * h ** 3
    coh = p["Gamma"] * h ** 2 * bi * bj
    if q0 == 1.0:
        # left: q<=1 branch, A=0, B=1, A'=0, B'=0
        U_left, slope_left = -coh, 0.0
        # right: middle branch at t=0, B=1, B'=0, A=0
        U_right, slope_right = -coh, 0.0
    elif abs(q0 - (1.0 + delta)) < 1e-15:
        # left: middle branch at t=1, B=0, B'=0
        U_left, slope_left = 0.0, 0.0
        U_right, slope_right = 0.0, 0.0
    else:
        raise ValueError("q0 is not an Appendix B.1 cutoff")
    # record k as a sanity anchor (not used in limits)
    _ = k / s
    return {
        "left": {"U": U_left, "dU_dd": slope_left},
        "right": {"U": U_right, "dU_dd": slope_right},
    }
