"""Static potential and energy-sublevel analysis ONLY (no time integration, no atomlab import)."""
import json
import math
import os

H = 0.025
RHO = 8.0
K = 20000.0
GAMMA = 0.25
DELTA = 0.2
LAM = 0.12
MU = 0.65
EPS = 0.005
VOL = 4.0 * math.pi * H ** 3 / 3.0
M = RHO * VOL
INERTIA = 0.4 * M * H * H
CN = 0.5 * H * H * math.sqrt(RHO * K)
CORE_D = 1.4 * H


def a_fun(q):
    c = max(0.0, 1.0 / q - 1.0)
    return 0.5 * c * c


def b_fun(q):
    if q <= 1.0:
        return 1.0
    if q >= 1.0 + DELTA:
        return 0.0
    t = (q - 1.0) / DELTA
    return (1.0 - t * t) ** 2


def u_pair_q(q, b0=1.0, b1=1.0):
    return K * H ** 3 * a_fun(q) - GAMMA * H ** 2 * b0 * b1 * b_fun(q)


def v_sym(q, z, kappa):
    s = 2.0 * H * math.exp(LAM * z)
    d = q * (2.0 * H)
    return VOL * kappa * z * z + u_pair_q(d / s)


def sublevel_bounds(q_lo_grid, q_hi_grid, nq, zmax_grid, nz, kappa, e0):
    qmin_reached = None
    qmax_reached = None
    zabs_max = 0.0
    min_dist_s0 = None
    # coarse grid then local refine not needed at 6000 x 801 resolution (~0.0001 in q)
    for iq in range(nq + 1):
        q = q_lo_grid + (q_hi_grid - q_lo_grid) * iq / nq
        ok_any = False
        for iz in range(nz + 1):
            z = -zmax_grid + 2.0 * zmax_grid * iz / nz
            if v_sym(q, z, kappa) <= e0:
                ok_any = True
                if abs(z) > zabs_max:
                    zabs_max = abs(z)
        if ok_any:
            if qmin_reached is None:
                qmin_reached = q
            qmax_reached = q
    return dict(q_min_bound=qmin_reached, q_max_bound=qmax_reached,
                abs_z_max_bound=zabs_max,
                d_min_bound_over_s0=(qmin_reached / 2.0 if qmin_reached is not None else None),
                core_ratio_min_d=(qmin_reached * 2.0 * H / CORE_D if qmin_reached is not None else None))


def eq_z_at_fixed_d_over_s0(q, kappa, chi, gamma, u, b0=1.0, b1=1.0):
    # solve v_h*kappa*z + grad_z_pair = drive for symmetric z, where
    # grad_z_pair = -lam*(r/s)*q*dU/dq; dU/dq computed by analytic A', B'
    def gz(z):
        r = H * math.exp(LAM * z)
        s = 2.0 * r
        qq = (q * 2.0 * H) / s
        if qq < 1.0:
            comp = 1.0 / qq - 1.0
            ap = -comp / (qq * qq)
        else:
            ap = 0.0
        t = min(max((qq - 1.0) / DELTA, 0.0), 1.0)
        bp = -4.0 * t * (1.0 - t * t) / DELTA if (0.0 < t < 1.0) else 0.0
        hq = K * H ** 3 * ap - GAMMA * H ** 2 * b0 * b1 * bp
        return -LAM * (r / s) * qq * hq

    def f(z):
        return VOL * kappa * z + gz(z) - VOL * chi * gamma * u

    roots = []
    n = 2000
    prev_z = -0.999
    prev_f = f(prev_z)
    for i in range(1, n + 1):
        z1 = -0.999 + 1.998 * i / n
        f1 = f(z1)
        if prev_f == 0.0:
            roots.append(prev_z)
        elif prev_f * f1 < 0.0:
            lo, hi = prev_z, z1
            flo = prev_f
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                fm = f(mid)
                if flo * fm <= 0.0:
                    hi = mid
                else:
                    lo = mid
                    flo = fm
            roots.append(0.5 * (lo + hi))
        prev_z, prev_f = z1, f1
    return roots


def mech_scenario(name, q0, kappa, v_rel_n, v_rel_t, spin0_mag, spin1_mag, eta=1.0, b=1.0):
    # symmetric positions, COM at origin; equal masses so KE = 0.25*m*(v1-v0)^2 + ...
    # for symmetric velocities v0=-vrel/2, v1=+vrel/2 -> KE_trans_total = 0.25*m*|vrel|^2
    v2 = v_rel_n ** 2 + v_rel_t ** 2
    ke_tr = 0.25 * M * v2
    ke_sp = 0.5 * INERTIA * (spin0_mag ** 2 + spin1_mag ** 2)
    e0 = v_sym(q0, 0.0, kappa) + ke_tr + ke_sp
    bounds = sublevel_bounds(0.71, 1.6, 9000, 0.98, 400, kappa, e0)
    # local normal contact omega estimate at q=0.95 and cohesive omega at 1.08
    return dict(name=name, q0=q0, kappa=kappa, eta=eta, b=b,
                v_rel_n=v_rel_n, v_rel_t=v_rel_t, v_rel_mag=math.sqrt(v2),
                ke_tr0=ke_tr, ke_sp0=ke_sp, e0=e0,
                well_depth_at_q1=-u_pair_q(1.0, b, b),
                **bounds)


def main():
    out = dict(constants=dict(vol=VOL, mass=M, inertia=INERTIA, cn=CN, core_d=CORE_D,
                             m_reduced=0.5 * M, u_at_q1=u_pair_q(1.0)),
               mech=[], driven_eq=[], u_profile=[])
    for q in [0.9, 0.93, 0.95, 0.97, 0.98, 1.0, 1.02, 1.05, 1.08, 1.1, 1.15, 1.2, 1.21, 1.25]:
        out["u_profile"].append(dict(q=q, u_pair=u_pair_q(q), v_z0=v_sym(q, 0.0, 1.0)))
    candidates = [
        ("cons_candidateA", 1.08, 2.0, -0.6, 0.15, 0.0, 0.0),
        ("cons_candidateB", 1.1, 2.0, -0.5, 0.1, 0.0, 0.0),
        ("cons_candidateC", 1.1, 2.0, -0.35, 0.05, 0.0, 0.0),
        ("norm_app_A", 0.98, 2.0, -0.4, 0.0, 0.0, 0.0),
        ("norm_app_B", 0.98, 2.0, -0.6, 0.0, 0.0, 0.0),
        ("norm_app_C", 0.97, 2.0, -0.8, 0.0, 0.0, 0.0),
        ("tan_spin_A", 0.98, 2.0, -0.2, 0.5, 20.0, -15.0),
        ("tan_spin_B", 0.97, 2.0, -0.15, 0.4, 15.0, 10.0),
        ("enter_A", 1.25, 2.0, -0.6, 0.05, 0.0, 0.0),
        ("enter_B", 1.25, 2.0, -0.8, 0.05, 0.0, 0.0),
        ("enter_C", 1.3, 2.0, -0.7, 0.05, 0.0, 0.0),
        ("exit_A", 0.97, 2.0, 0.6, 0.05, 0.0, 0.0),
        ("exit_B", 0.97, 2.0, 0.8, 0.05, 0.0, 0.0),
        ("exit_C", 0.98, 2.0, 0.5, 0.0, 0.0, 0.0),
    ]
    for c in candidates:
        out["mech"].append(mech_scenario(*c))

    # driven static equilibria over u grid for near pair at fixed d/s0 ratios
    for q in [1.02, 1.05, 1.08, 1.1, 1.12, 1.5]:
        for kappa in [2.0]:
            for u in [0.1, 0.2, 0.25, 0.3]:
                roots = eq_z_at_fixed_d_over_s0(q, kappa, 1.0, 1.0, u)
                out["driven_eq"].append(dict(q=q, kappa=kappa, u=u, z_eq_roots=roots))

    os.makedirs("data", exist_ok=True)
    with open("data/static_budget.json", "w", encoding="ascii", newline="\n") as fh:
        json.dump(out, fh, indent=2)
    print("constants:", json.dumps(out["constants"]))
    print("u_profile:")
    for r in out["u_profile"]:
        print(" ", r["q"], repr(r["u_pair"]))
    print("mech candidates:")
    for m in out["mech"]:
        print(f"  {m['name']:18s} q0={m['q0']} vn={m['v_rel_n']} vt={m['v_rel_t']} -> "
              f"qmin<={m['q_min_bound']} qmax<={m['q_max_bound']} |z|max<={m['abs_z_max_bound']:.4f} "
              f"dmin/core={m['core_ratio_min_d']}")
    print("driven equilibria (kappa=2):")
    for r in out["driven_eq"]:
        print(f"  q={r['q']} u={r['u']} roots={[round(x, 5) for x in r['z_eq_roots']]}")


if __name__ == "__main__":
    main()
