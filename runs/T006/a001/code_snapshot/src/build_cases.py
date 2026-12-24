"""Deterministic builder for frozen T006 case definitions (no trajectory runs)."""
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


def unit(v):
    n = math.sqrt(sum(x * x for x in v))
    return [x / n for x in v]


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def frame(axis):
    n = unit(axis)
    ref = [0.0, 0.0, 1.0] if abs(n[2]) < 0.9 else [1.0, 0.0, 0.0]
    e1 = unit(cross(ref, n))
    e2 = unit(cross(n, e1))
    return n, e1, e2


def pair_u(d, z0, z1, b0, b1):
    s = H * math.exp(LAM * z0) + H * math.exp(LAM * z1)
    q = d / s
    comp = max(0.0, 1.0 / q - 1.0)
    a = 0.5 * comp * comp
    if q <= 1.0:
        b = 1.0
    elif q >= 1.0 + DELTA:
        b = 0.0
    else:
        t = (q - 1.0) / DELTA
        b = (1.0 - t * t) ** 2
    return K * H ** 3 * a - GAMMA * H ** 2 * b0 * b1 * b


def check_c(c, gamma):
    for row in c:
        assert len(row) == 4
        b, chi, eta, kappa = row
        assert 0.0 <= b <= 1.0 and 0.0 <= chi <= 1.0
        assert 0.25 <= eta <= 4.0 and 0.5 <= kappa <= 2.0
    for g in gamma:
        assert 0.92 <= g <= 1.02


def u_bounds(u_spec):
    if u_spec["type"] == "const":
        return abs(u_spec["value"]), 0.0
    if u_spec["type"] == "sin":
        return abs(u_spec["amp"]), abs(u_spec["amp"]) * 2.0 * math.pi / u_spec["period"]
    if u_spec["type"] == "ramp_hold":
        return abs(u_spec["u_max"]), abs(u_spec["slew"])
    raise ValueError(u_spec)


def make_state(q0, axis, z0_pair, v_com, vrn, vrt, spin_spec, x_c0):
    """spin_spec = [s_n0, s_e2_0, s_n1, s_e2_1] components along n and e2."""
    n, e1, e2 = frame(axis)
    r0 = H * math.exp(LAM * z0_pair[0])
    r1 = H * math.exp(LAM * z0_pair[1])
    s0 = r0 + r1
    d0 = q0 * s0
    x0 = [x_c0[i] - 0.5 * d0 * n[i] for i in range(3)]
    x1 = [x_c0[i] + 0.5 * d0 * n[i] for i in range(3)]
    vr = [vrn * n[i] + vrt * e1[i] for i in range(3)]
    v0 = [v_com[i] - 0.5 * vr[i] for i in range(3)]
    v1 = [v_com[i] + 0.5 * vr[i] for i in range(3)]
    sp0 = [spin_spec[0] * n[i] + spin_spec[1] * e2[i] for i in range(3)]
    sp1 = [spin_spec[2] * n[i] + spin_spec[3] * e2[i] for i in range(3)]
    return dict(x=[x0, x1], v=[v0, v1], w=[sp0, sp1], z=list(z0_pair))


def static_undriven_enclosure(case, n_grid=4000, n_z=300):
    """Energy-sublevel invariant bounds assuming symmetric z (valid for undriven symmetric-z cases)."""
    st = case["initial_state"]
    kappa = case["c"][0][3]
    b0 = case["c"][0][0]
    b1 = case["c"][1][0]
    assert abs(b0 - b1) < 1e-15 and abs(case["c"][0][3] - case["c"][1][3]) < 1e-15
    assert abs(st["z"][0]) < 1e-15 and abs(st["z"][1]) < 1e-15

    def V(d, z):
        return VOL * kappa * z * z + pair_u(d, z, z, b0, b1)

    x0, x1 = st["x"]
    v0, v1 = st["v"]
    d0 = math.sqrt(sum((a - b) ** 2 for a, b in zip(x1, x0)))
    ke_tr0 = 0.5 * M * (dot(v0, v0) + dot(v1, v1))
    ke_sp0 = 0.5 * INERTIA * (dot(st["w"][0], st["w"][0]) + dot(st["w"][1], st["w"][1]))
    e0 = V(d0, 0.0) + ke_tr0 + ke_sp0
    zmax_g = 0.85
    q_lo, q_hi, d_lo, d_hi, zabs = 1e9, -1.0, 1e9, 0.0, 0.0
    s0 = 2.0 * H
    for iq in range(n_grid + 1):
        qg = 0.55 + (3.0 - 0.55) * iq / n_grid
        d = qg * s0
        for iz in range(n_z + 1):
            z = -zmax_g + 2.0 * zmax_g * iz / n_z
            if V(d, z) <= e0:
                s = s0 * math.exp(LAM * z)
                q = d / s
                if q < q_lo:
                    q_lo = q
                if q > q_hi:
                    q_hi = q
                if d < d_lo:
                    d_lo = d
                if d > d_hi:
                    d_hi = d
                if abs(z) > zabs:
                    zabs = abs(z)
    return dict(assumption="symmetric z and undriven u=0; energy sublevel set E <= E0 (KE>=0)",
                E0=e0, d_min_grid_bound=d_lo, d_max_grid_bound=d_hi, q_min_grid_enclosure=q_lo,
                q_max_grid_enclosure=q_hi, abs_z_grid_bound=zabs, min_d_over_core_fault=d_lo / (1.4 * H))


def static_driven_enclosure(case):
    """Rigorous energy-sublevel envelope with Cauchy-Schwarz bound on total drive work.

    From E(t) - E(0) = W_drive - D_resp - D_contact (continuous) with D_contact >= 0:
      E(t) <= E(0) + W_drive_total and D_resp <= W_drive_total + E_drop_max, where
      E_drop_max = E(0) - E_min_bound with E_min_bound = -coh (W, KE, A >= 0).
    Cauchy-Schwarz on W_drive = int p^T z_dot dt gives W_drive <= sqrt(C * D_resp) with
      C = int sum_i (p_i^2 / (v_h eta_i)) dt = sum_i v_h chi_i^2 gamma_i^2 / eta_i * int u(t)^2 dt.
    Solving X - sqrt(C X) - E_drop_max <= 0 for X = D_resp and setting W_drive_bound = sqrt(C X_max)
    bounds E_pot(d,z0,z1) <= E(0) + W_drive_bound along ANY trajectory (no integration performed).
    Potential energy is then scanned on a dense 3D grid to report worst-case |z| and min d inside
    that potential sublevel set (grid-sampled enclosure, not interval-arithmetic proof).
    """
    st = case["initial_state"]
    c = case["c"]
    b0, b1 = c[0][0], c[1][0]
    k0, k1 = c[0][3], c[1][3]
    h, lam = H, LAM
    us = case["u_spec"]
    T = case["T"]
    if us["type"] == "sin":
        iu2 = us["amp"] ** 2 * (T / 2.0 - (us["period"] / (8.0 * math.pi)) * math.sin(4.0 * math.pi * T / us["period"]))
    elif us["type"] == "ramp_hold":
        t_r = us["u_max"] / us["slew"]
        t_hold = max(0.0, T - t_r)
        iu2 = us["u_max"] ** 2 * (t_hold + t_r / 3.0)
    else:
        raise ValueError(us)

    def V(d, z0, z1):
        s = h * math.exp(lam * z0) + h * math.exp(lam * z1)
        q = d / s
        comp = max(0.0, 1.0 / q - 1.0)
        a = 0.5 * comp * comp
        if q <= 1.0:
            b = 1.0
        elif q >= 1.0 + DELTA:
            b = 0.0
        else:
            t = (q - 1.0) / DELTA
            b = (1.0 - t * t) ** 2
        return K * H ** 3 * a - GAMMA * H ** 2 * b0 * b1 * b + VOL * (k0 * z0 * z0 + k1 * z1 * z1) / 2.0

    x0, x1 = st["x"]
    v0, v1 = st["v"]
    d0 = math.sqrt(sum((a - b) ** 2 for a, b in zip(x1, x0)))
    ke_tr0 = 0.5 * M * (dot(v0, v0) + dot(v1, v1))
    ke_sp0 = 0.5 * INERTIA * (dot(st["w"][0], st["w"][0]) + dot(st["w"][1], st["w"][1]))
    e_pot0 = V(d0, st["z"][0], st["z"][1])
    e_tot0 = e_pot0 + ke_tr0 + ke_sp0
    coh = GAMMA * H ** 2 * b0 * b1
    e_min_bound = -coh
    edrop_max = max(0.0, e_tot0 - e_min_bound)
    C_bound = sum(VOL * (c[i][1] ** 2) * (case["gamma"][i] ** 2) / c[i][2] * iu2 for i in range(2))
    sx = (math.sqrt(C_bound) + math.sqrt(C_bound + 4.0 * edrop_max)) / 2.0
    x_max = sx * sx
    wdrive_max = math.sqrt(C_bound * x_max)
    allow = e_tot0 + wdrive_max

    max_z_abs = 0.0
    min_d = 1e9
    max_d = 0.0
    for di in range(150, 451):
        d = di * 0.0002
        for z0i in range(-50, 51):
            z0 = z0i * 0.02
            for z1i in range(-50, 51):
                z1 = z1i * 0.02
                if V(d, z0, z1) <= allow:
                    max_z_abs = max(max_z_abs, abs(z0), abs(z1))
                    min_d = min(min_d, d)
                    max_d = max(max_d, d)
    return dict(method="Cauchy-Schwarz drive-work bound + 3D potential sublevel grid scan (no time integration)",
                C_bound=C_bound, E_tot0=e_tot0, E_drop_max=edrop_max, W_drive_total_bound=wdrive_max,
                E_pot_allow=allow, grid_d_step=0.0002, grid_z_step=0.02,
                abs_z_grid_bound=max_z_abs, d_min_grid_bound=min_d, d_max_grid_bound=max_d,
                min_d_over_core_fault=min_d / (1.4 * H))


def build():
    p = dict(h=H, rho=RHO, K=K, Gamma=GAMMA, delta=DELTA, **{"lambda": LAM}, mu=MU, epsilon=EPS)
    x_c0 = [0.01, -0.02, 0.015]
    cases = []

    def add(cid, category, purpose, axis, q0, c, gamma, z0_pair, v_com, vrn, vrt, spin_spec,
            u_spec, u_kinks, dissipation_enabled, T, dt_list, diss_off_note=""):
        c_rows = [list(r) for r in c]
        check_c(c_rows, gamma)
        umax, udmax = u_bounds(u_spec)
        assert umax <= 1.0 and udmax <= 8.0, (cid, umax, udmax)
        st = make_state(q0, axis, z0_pair, v_com, vrn, vrt, spin_spec, x_c0)
        n_nom = [int(round(T / dt)) for dt in dt_list]
        for dt, nn in zip(dt_list, n_nom):
            assert abs(nn * dt - T) <= 1e-14 * max(1.0, T)
        dts_ratio = [dt_list[0] / dt for dt in dt_list]
        assert all(abs(r - round(r)) < 1e-12 and round(r) in (1, 2, 4) for r in dts_ratio)
        # legality: every initial pair distance >= 1.4h by large margin and |z|<=1
        d_init = math.sqrt(sum((a - b) ** 2 for a, b in zip(st["x"][1], st["x"][0])))
        assert d_init >= 1.4 * H and all(abs(z) < 1.0 for z in st["z"])
        case = dict(id=cid, category=category, purpose=purpose, law="dilation",
                    axis=axis, q0=q0, c=c_rows, gamma=list(gamma), t0=0.0, T=T,
                    dt_nom_list=dt_list, dt_factors=[int(round(r)) for r in dts_ratio],
                    u_spec=u_spec, u_kinks=u_kinks, u_max_abs_bound=umax, udot_max_abs_bound=udmax,
                    dissipation_enabled=dissipation_enabled, diss_off_note=diss_off_note,
                    initial_state=st, initial_d=d_init, initial_q=q0)
        if u_spec["type"] == "const" and u_spec["value"] == 0.0 and all(abs(z) < 1e-15 for z in z0_pair):
            case["static_enclosure"] = static_undriven_enclosure(case)
        if cid == "free":
            case["static_enclosure"] = dict(
                assumption="exact free motion: u=0 and pair q stays near 8 so U_pair=0; z(t)=z0*exp(-(kappa/eta)*t)",
                abs_z_max_exact=max(abs(z) for z in z0_pair), initial_d_exact=d_init)
        if u_spec["type"] != "const" or u_spec["value"] != 0.0:
            case["static_enclosure"] = static_driven_enclosure(case)
        cases.append(case)

    add("free", "1_no_contact_no_interaction", "Free translation, spin and independent z relaxation; exact analytic solution check",
        [0.6, 0.8, 0.0], 8.0,
        [[0.7, 0.8, 1.5, 1.2], [0.6, 0.7, 2.0, 1.5]], [1.0, 1.0], [0.15, -0.1],
        [0.03, -0.02, 0.01], 0.05, 0.04, [0.0, 0.0, 0.0, 0.0], {"type": "const", "value": 0.0}, [],
        True, 1.0, [0.01, 0.005, 0.0025])
    # give free nonzero spins explicitly (after build replace to keep spin_spec simple)
    cases[-1]["initial_state"]["w"] = [[0.4, -0.3, 0.2], [-0.2, 0.5, 0.3]]

    add("cons_ctrl", "2_interaction_on_contact_dissipation_off_control",
        "Conservative pair force and internal state energy accounting with contact dissipation disabled",
        [1.0, 0.4, 0.2], 1.03,
        [[0.6, 0.5, 2.0, 2.0], [0.6, 0.5, 2.0, 2.0]], [1.0, 1.0], [0.0, 0.0],
        [0.02, 0.01, -0.01], -0.22, 0.08, [0.0, 3.0, 0.0, -2.0], {"type": "const", "value": 0.0}, [],
        False, 0.08, [0.000125, 0.0000625, 0.00003125],
        diss_off_note="NUMERICAL DIAGNOSTIC ONLY: solver flag dissipation_enabled=False sets contact f_d=0 and D_c=0 in step equations; protocol.json and material.py unchanged, internal mu=.65 untouched, and internal response damping v_h*eta*dz^2 REMAINS ACTIVE and ledgered (Delta E = -D_resp). Never mixed into protocol physical results.")

    add("norm_app", "3_initial_contact_normal_approach", "Normal compression damping and post-contact energy loss",
        [1.0, 0.3, -0.2], 0.99,
        [[1.0, 0.5, 2.0, 2.0], [1.0, 0.5, 2.0, 2.0]], [1.0, 1.0], [0.0, 0.0],
        [0.01, 0.0, 0.005], -0.25, 0.0, [0.0, 0.0, 0.0, 0.0], {"type": "const", "value": 0.0}, [],
        True, 0.06, [0.000125, 0.0000625, 0.00003125])

    add("tan_spin", "4_initial_contact_tangential_and_spin", "Tangential regularized friction, spin torque, surface slip from spin and angular momentum",
        [1.0, -0.3, 0.25], 0.99,
        [[0.4, 0.5, 2.0, 2.0], [0.4, 0.5, 2.0, 2.0]], [1.0, 1.0], [0.0, 0.0],
        [0.015, -0.01, 0.01], -0.10, 0.25, [4.0, 20.0, -2.0, -15.0], {"type": "const", "value": 0.0}, [],
        True, 0.05, [0.000125, 0.0000625, 0.00003125])

    add("enter", "5_cross_q_gt_1_to_q_lt_1", "From outside cohesive cutoff q=1.25 into q<1: cutoff crossing and contact onset localization",
        [1.0, 0.5, 0.3], 1.25,
        [[0.4, 0.5, 2.0, 2.0], [0.4, 0.5, 2.0, 2.0]], [1.0, 1.0], [0.0, 0.0],
        [0.0, 0.01, 0.0], -0.40, 0.05, [0.0, 0.0, 0.0, 0.0], {"type": "const", "value": 0.0}, [],
        True, 0.06, [0.000125, 0.0000625, 0.00003125])

    add("exit", "6_exit_from_contact", "From initial compression q=0.99 outward across q=1 into cohesive zone 1<q<1.2 (dissipation switch off, cohesion follows)",
        [1.0, -0.4, 0.2], 0.99,
        [[0.4, 0.5, 2.0, 2.0], [0.4, 0.5, 2.0, 2.0]], [1.0, 1.0], [0.0, 0.0],
        [-0.01, 0.0, 0.01], 0.35, 0.05, [0.0, 0.0, 0.0, 0.0], {"type": "const", "value": 0.0}, [],
        True, 0.05, [0.000125, 0.0000625, 0.00003125])

    add("drive_far", "7a_legal_broadcast_far_pair", "Sinusoidal legal broadcast on initially far pair (q0=1.5 outside cutoff); positive and negative signed drive work, W exchange and internal damping with kappa=2 stiff envelope",
        [0.5, 0.8, 0.3], 1.5,
        [[0.4, 0.8, 2.0, 2.0], [0.3, 0.6, 2.5, 2.0]], [1.0, 1.0], [0.05, -0.03],
        [0.02, 0.01, 0.0], 0.05, 0.02, [0.0, 0.0, 0.0, 0.0], {"type": "sin", "amp": 0.2, "period": 0.8}, [],
        True, 0.8, [0.004, 0.002, 0.001])
    cases[-1]["initial_state"]["w"] = [[0.3, 0.2, 0.1], [-0.1, 0.4, 0.2]]

    add("drive_near", "7b_legal_broadcast_near_pair", "Legal ramp-and-hold broadcast (|u|<=0.2, |u_dot|<=4<=8, kink at t=0.05 on control clock) on near cohesive pair exchanging drive work, W, U_pair and mechanical energy",
        [1.0, 0.25, -0.15], 1.06,
        [[0.5, 0.8, 1.5, 2.0], [0.5, 0.8, 1.5, 2.0]], [1.0, 1.0], [0.0, 0.0],
        [0.01, 0.0, 0.005], -0.06, 0.02, [0.0, 0.0, 0.0, 0.0], {"type": "ramp_hold", "u_max": 0.2, "slew": 4.0, "t_kink": 0.05}, [0.05],
        True, 0.4, [0.001, 0.0005, 0.00025])

    os.makedirs("params", exist_ok=True)
    os.makedirs("data", exist_ok=True)
    with open("params/cases.json", "w", encoding="ascii", newline="\n") as fh:
        json.dump(dict(task="T006", law="dilation", n_cases=len(cases), cases=cases), fh, indent=2)
    enc = {c["id"]: c.get("static_enclosure") for c in cases if "static_enclosure" in c}
    with open("data/static_case_enclosures.json", "w", encoding="ascii", newline="\n") as fh:
        json.dump(enc, fh, indent=2)
    print("wrote cases:", len(cases))
    for c in cases:
        line = f"{c['id']:12s} q0={c['q0']} dt={c['dt_nom_list']} T={c['T']}"
        if "static_enclosure" in c:
            e = c["static_enclosure"]
            if "d_min_grid_bound" in e:
                line += (f" | static bound: d_min>={e['d_min_grid_bound']:.5f} (core ratio {e['min_d_over_core_fault']:.3f}),"
                         f" |z|<={e['abs_z_grid_bound']:.4f}")
            else:
                line += f" | exact static: |z|<={e['abs_z_max_exact']}, d={e['initial_d_exact']:.5f}"
        print(line)


if __name__ == "__main__":
    build()
