"""Analytic closed-form local time-grid bounds (NO finite-difference Hessian).

Mechanical conservative tangent:
  Pair potential U(d, z0, z1), q = d/s, s = r0 + r1, r_i = h*exp(lambda*z_i).
  U_q  = K h^3 A'(q) - coh B'(q),  U_qq = K h^3 A''(q) - coh B''(q),  coh = Gamma h^2 b0 b1.
  U_d  = dU/dd = U_q/s,  U_dd = d2U/dd2 = U_qq/s^2.
  Radial 3x3 Hessian H_r = U_dd n n^T + (U_d/d)(I - n n^T) has exact eigenvalues U_dd and U_d/d.
  Full 6x6 block Hessian on (x0, x1) is [[H_r, -H_r], [-H_r, H_r]], so by triangle inequality and
  block row-sum structure the mass-scaled spectral norm satisfies
      || M^{-1/2} H_full M^{-1/2} ||_2 <= omega_sq_bound = 2*max(|U_dd|, |U_d/d|)/m.

Response relaxation Jacobian J_resp = D_z^{-1} H_zz with D_z = diag(v_h*eta_i):
  Exact q second derivatives verified by complex-step:
    u0 = lambda*r0/s, u1 = lambda*r1/s  (du0/dz0 = u0*u1, du0/dz1 = -u0*u1)
    q_z0 = -q*u0, q_z1 = -q*u1
    q_zz00 = q*u0*(u0-u1), q_zz11 = q*u1*(u1-u0), q_zz01 = 2*q*u0*u1
    Hzz_ij(pair) = U_qq * q_zi * q_zj + U_q * q_zzij  (plus vol*kappa_i on diagonal).
  Gershgorin bound: lambda_loc_bound = max_i (|Hzz_ii| + sum_{j!=i}|Hzz_ij|)/(v_h*eta_i).
"""
import math

import numpy as np


def pair_scalars(d, z0, z1, b0, b1, p):
    h = p["h"]
    lam = p["lambda"]
    r0 = h * math.exp(lam * z0)
    r1 = h * math.exp(lam * z1)
    s = r0 + r1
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
    coh = p["Gamma"] * h ** 2 * b0 * b1
    u_q = k_el * a_p - coh * b_p
    u_qq = k_el * a_pp - coh * b_pp
    return dict(q=q, s=s, r0=r0, r1=r1, u_q=u_q, u_qq=u_qq)


def analytic_bounds(x0, x1, z0, z1, c, p, b0, b1):
    h = p["h"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    m = p["rho"] * vol
    x0_arr = np.asarray(x0, dtype=float)
    x1_arr = np.asarray(x1, dtype=float)
    dx = x1_arr - x0_arr
    d = float(np.linalg.norm(dx))
    sc = pair_scalars(d, z0, z1, b0, b1, p)
    q = sc["q"]
    s = sc["s"]
    u_q = sc["u_q"]
    u_qq = sc["u_qq"]
    u_d = u_q / s
    u_dd = u_qq / (s * s)
    abs_u_d_over_d = abs(u_d) / max(d, 1e-300)
    h_r_norm = max(abs(u_dd), abs_u_d_over_d)
    omega_sq_bound = 2.0 * h_r_norm / m
    omega_loc_bound = math.sqrt(max(0.0, omega_sq_bound))

    lam = p["lambda"]
    u0 = lam * sc["r0"] / s
    u1 = lam * sc["r1"] / s
    qz0 = -q * u0
    qz1 = -q * u1
    qzz00 = q * u0 * (u0 - u1)
    qzz11 = q * u1 * (u1 - u0)
    qzz01 = 2.0 * q * u0 * u1
    hz00_p = u_qq * (qz0 * qz0) + u_q * qzz00
    hz11_p = u_qq * (qz1 * qz1) + u_q * qzz11
    hz01_p = u_qq * (qz0 * qz1) + u_q * qzz01
    hz00 = vol * c[0][3] + hz00_p
    hz11 = vol * c[1][3] + hz11_p
    hz01 = hz01_p
    eta0 = c[0][2]
    eta1 = c[1][2]
    lam0 = (abs(hz00) + abs(hz01)) / (vol * eta0)
    lam1 = (abs(hz01) + abs(hz11)) / (vol * eta1)
    lambda_loc_bound = max(lam0, lam1)
    return dict(omega_loc=omega_loc_bound, omega_loc_sq=omega_sq_bound, lambda_loc=lambda_loc_bound,
                lam0=lam0, lam1=lam1, d=d, s=s, q=q, u_q=u_q, u_qq=u_qq, u_d=u_d, u_dd=u_dd,
                h_r_norm=h_r_norm, hz00=hz00, hz01=hz01, hz11=hz11)
