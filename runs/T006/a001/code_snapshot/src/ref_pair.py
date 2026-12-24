"""Independent stdlib-only pair potential and analytic gradient for law D (no numpy, no atomlab)."""
import math


def a_and_ap(q):
    if q < 1.0:
        comp = 1.0 / q - 1.0
        return 0.5 * comp * comp, -comp / (q * q)
    return 0.0, 0.0


def b_and_bp(q, delta):
    if q <= 1.0:
        return 1.0, 0.0
    if q >= 1.0 + delta:
        return 0.0, 0.0
    t = (q - 1.0) / delta
    return (1.0 - t * t) ** 2, -4.0 * t * (1.0 - t * t) / delta


def u_pair(d, z0, z1, b0, b1, p):
    """Scalar pair potential U_pair(d, z0, z1) from manuscript eq (potential)."""
    h = p["h"]
    r0 = h * math.exp(p["lambda"] * z0)
    r1 = h * math.exp(p["lambda"] * z1)
    s = r0 + r1
    q = d / s
    a, _ = a_and_ap(q)
    b, _ = b_and_bp(q, p["delta"])
    return p["K"] * h ** 3 * a - p["Gamma"] * h ** 2 * b0 * b1 * b


def grad_u(d, z0, z1, b0, b1, p):
    """Analytic partial derivatives (dU/dd, dU/dz0, dU/dz1)."""
    h = p["h"]
    lam = p["lambda"]
    r0 = h * math.exp(lam * z0)
    r1 = h * math.exp(lam * z1)
    s = r0 + r1
    q = d / s
    _, ap = a_and_ap(q)
    _, bp = b_and_bp(q, p["delta"])
    hq = p["K"] * h ** 3 * ap - p["Gamma"] * h ** 2 * b0 * b1 * bp
    gd = hq / s
    gz0 = -lam * (r0 / s) * q * hq
    gz1 = -lam * (r1 / s) * q * hq
    return gd, gz0, gz1


def w_site(z, kappa, p):
    vol = 4.0 * math.pi * p["h"] ** 3 / 3.0
    return vol * kappa * z * z / 2.0


def w_pair_total(z0, z1, kappa0, kappa1, p):
    return w_site(z0, kappa0, p) + w_site(z1, kappa1, p)
