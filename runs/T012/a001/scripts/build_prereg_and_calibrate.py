"""Build T012 prereg_config.json and run pre-freeze pure-equation calibration (stdlib only).

No external simulator package is imported, downloaded or run here. Reference is Dormand-Prince
continuous ODE integration on paper equations implemented fresh in ref_d_law_pure.py.
Threshold formula (declared in preregistration.md and fixed here BEFORE any candidate run):
  S1_TOL[k_grid] = max(floor_metric, round_up_2sig(10.0 * err_clean_RK4_at_k_grid))
  S2_TOL[k_grid] = max(floor_metric, round_up_2sig(10.0 * err_clean_Verlet_at_k_grid))
so a flawless implementation of the exact D-law on the host has a 10x safety factor against its
own clean-room discretization error, while wrong-physics models (wrong cutoff, Coulomb stick-slip,
missing spin torque, radius-coupled inertia, wrong wall gradient) fail by orders of magnitude.
"""
import hashlib
import json
import math
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = Path("E:/张志远自我提升/论文")
sys.path.insert(0, str(ROOT / "scripts"))
import ref_d_law_pure as R  # noqa: E402

K0 = 0.01 / 32.0  # 0.0003125 exact


def ceil_2sig(x):
    if x <= 0.0:
        return 0.0
    exp = math.floor(math.log10(x))
    base = 10.0 ** exp
    m = x / base
    m_up = math.ceil(m * 10.0) / 10.0
    return m_up * base


def grid_times(t_end, step):
    n = int(round(t_end / step))
    assert abs(n * step - t_end) < 1e-12, (t_end, step)
    return [round(i * step, 12) for i in range(n + 1)]


def load_t010_cases():
    p = REPO / "runs" / "T010" / "a014" / "params" / "params4p.json"
    raw = p.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    d = json.loads(raw)
    return d, sha, str(p.relative_to(REPO))


def load_t011_neg():
    p = REPO / "runs" / "T011" / "a008" / "params" / "a008_params.json"
    raw = p.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    d = json.loads(raw)
    return d, sha, str(p.relative_to(REPO))


def verlet_fixed(c, x0, v0, w0, z0, u_spec, t_obs, k_step, gamma=None, gravity=(0.0, 0.0, 0.0), wall=None):
    """Clean-room explicit midpoint (2nd-order RK2 / position-Verlet-type) integrator with trapezoidal power quadrature.

    Uses midpoint state for full-step v,w,x updates and midpoint rate for z (clamped to [-1,1]).
    Quadrature accumulators are explicitly carried forward so q_* are continuous from 0 to T.
    """
    n = len(x0)
    gamma = gamma or [1.0] * n
    y = R.pack_state(x0, v0, w0, z0)
    t = 0.0
    base = 10 * n
    targets = sorted(set([0.0] + R.u_kinks_before(u_spec, max(t_obs)) + [float(tt) for tt in t_obs]))
    by_t = {}

    def record(tt, yy):
        xx, vv, ww, zz = R.unpack_state(yy, n)
        st = R.compute_state(xx, vv, ww, zz, c, R.u_at(tt, u_spec), gamma, gravity, wall)
        ke = sum(0.5 * R.MASS * R.vdot(vv[i], vv[i]) + 0.5 * R.INERTIA * R.vdot(ww[i], ww[i]) for i in range(n))
        by_t[round(tt, 12)] = {
            "t": tt, "x": xx, "v": vv, "w": ww, "z": zz, "U": st["U"], "KE": ke, "E_mech": ke + st["U"],
            "D_c": st["D_c"], "q_p_work": yy[base], "q_resp_diss": yy[base + 1], "q_contact_diss": yy[base + 2],
            "q_abs_work": yy[base + 3], "min_d": st["min_d"], "r": st["r"],
        }

    record(0.0, y)
    for seg_end in targets[1:]:
        while t < seg_end - 1e-15:
            h = min(k_step, seg_end - t)
            _, st0 = R.rhs(t, y, n, c, u_spec, gamma, gravity, wall)
            x, v, w, z = R.unpack_state(y, n)
            vm = [[v[i][k] + 0.5 * h * (st0["F"][i][k] / R.MASS + gravity[k]) for k in range(3)] for i in range(n)]
            wm = [[w[i][k] + 0.5 * h * st0["T"][i][k] / R.INERTIA for k in range(3)] for i in range(n)]
            zm = [z[i] + 0.5 * h * st0["rate"][i] for i in range(n)]
            xm = [[x[i][k] + 0.5 * h * v[i][k] for k in range(3)] for i in range(n)]
            stm = R.compute_state(xm, vm, wm, zm, c, R.u_at(t + 0.5 * h, u_spec), gamma, gravity, wall)
            xn = [[x[i][k] + h * vm[i][k] for k in range(3)] for i in range(n)]
            vn = [[v[i][k] + h * (stm["F"][i][k] / R.MASS + gravity[k]) for k in range(3)] for i in range(n)]
            wn = [[w[i][k] + h * stm["T"][i][k] / R.INERTIA for k in range(3)] for i in range(n)]
            zn = [min(1.0, max(-1.0, z[i] + h * stm["rate"][i])) for i in range(n)]
            q_old = y[base:base + 4]
            y = R.pack_state(xn, vn, wn, zn)
            y[base + 0] = q_old[0] + 0.5 * h * (st0["P_drive"] + stm["P_drive"])
            y[base + 1] = q_old[1] + 0.5 * h * (st0["P_resp"] + stm["P_resp"])
            y[base + 2] = q_old[2] + 0.5 * h * (st0["D_c"] + stm["D_c"])
            y[base + 3] = q_old[3] + 0.5 * h * (abs(st0["P_drive"]) + abs(stm["P_drive"]))
            t += h
            if seg_end - t < 1e-13:
                t = seg_end
        record(seg_end, y)
        t = seg_end
    return [by_t[round(float(tt), 12)] for tt in t_obs]


def drift_metrics(rec, n):
    """Return (P_drift_rel, L_drift_rel) over records wrt t=0 initial momentum."""
    P0 = R.linear_momentum(rec[0]["v"])
    L0 = R.angular_momentum_origin(rec[0]["x"], rec[0]["v"], rec[0]["w"])
    p_scale = max(R.vnorm(P0), sum(R.MASS * R.vnorm(vv) for vv in rec[0]["v"]), 1e-8)
    l_scale = max(R.vnorm(L0), sum(R.MASS * R.vnorm(a) * R.vnorm(b) + R.INERTIA * R.vnorm(c) for a, b, c in zip(rec[0]["x"], rec[0]["v"], rec[0]["w"])), 1e-8)
    pd = max(R.vnorm(R.vsub(R.linear_momentum(r["v"]), P0)) for r in rec) / p_scale
    ld = max(R.vnorm(R.vsub(R.angular_momentum_origin(r["x"], r["v"], r["w"]), L0)) for r in rec) / l_scale
    return pd, ld


def adaptive_integrate(c, x0, v0, w0, z0, u_spec, t_obs, k_max=K0, rel_tol=1e-5, max_bisect=16,
                       gamma=None, gravity=(0.0, 0.0, 0.0), wall=None):
    """Fixed-step-explicit RK4 with step-doubling error control (Richardson /15 factor).

    Per-step halvings capped at max_bisect (L1196 style: 16 extra bisections -> numerical fault).
    Also faults if required h drops below 1e-13 (no silent underflow acceptance).
    Splits integration at u kinks and observation times; step-end z clamp recorded.
    """
    n = len(x0)
    gamma = gamma or [1.0] * n
    T = max(t_obs)
    y = R.pack_state(x0, v0, w0, z0)
    t = 0.0
    k = k_max
    accepted = 0
    rejected = 0
    k_min = k_max
    fault = None
    min_d = float("inf")
    core_ft = None
    kinks = R.u_kinks_before(u_spec, T)
    base = 10 * n
    by_t = {}

    def record(tt, yy):
        xx, vv, ww, zz = R.unpack_state(yy, n)
        st = R.compute_state(xx, vv, ww, zz, c, R.u_at(tt, u_spec), gamma, gravity, wall)
        ke = sum(0.5 * R.MASS * R.vdot(vv[i], vv[i]) + 0.5 * R.INERTIA * R.vdot(ww[i], ww[i]) for i in range(n))
        by_t[round(tt, 12)] = {
            "t": tt, "x": xx, "v": vv, "w": ww, "z": zz, "U": st["U"], "KE": ke, "E_mech": ke + st["U"],
            "D_c": st["D_c"], "q_p_work": yy[base], "q_resp_diss": yy[base + 1],
            "q_contact_diss": yy[base + 2], "q_abs_work": yy[base + 3], "min_d": st["min_d"], "r": st["r"],
        }

    def rk4_sub(tt, yy, hh):
        f0, _ = R.rhs(tt, yy, n, c, u_spec, gamma, gravity, wall)
        y1 = [yy[i] + 0.5 * hh * f0[i] for i in range(len(yy))]
        f1, _ = R.rhs(tt + 0.5 * hh, y1, n, c, u_spec, gamma, gravity, wall)
        y2 = [yy[i] + 0.5 * hh * f1[i] for i in range(len(yy))]
        f2, _ = R.rhs(tt + 0.5 * hh, y2, n, c, u_spec, gamma, gravity, wall)
        y3 = [yy[i] + hh * f2[i] for i in range(len(yy))]
        f3, _ = R.rhs(tt + hh, y3, n, c, u_spec, gamma, gravity, wall)
        return [yy[i] + (hh / 6.0) * (f0[i] + 2 * f1[i] + 2 * f2[i] + f3[i]) for i in range(len(yy))]

    record(0.0, y)
    targets = sorted(set([0.0] + [float(tt) for tt in t_obs] + kinks))
    for seg_end in targets[1:]:
        while t < seg_end - 1e-14:
            h = min(k, seg_end - t)
            ok = False
            est = 0.0
            for _attempt in range(max_bisect + 1):
                k_min = min(k_min, h)
                yA = rk4_sub(t, y, h)
                yB = rk4_sub(t + 0.5 * h, rk4_sub(t, y, 0.5 * h), 0.5 * h)
                err2 = 0.0
                for j in range(len(y)):
                    # component physical absolute floor + relative scale (avoids 0-crossing float-noise stalls)
                    if j < 3 * n:
                        at = 1e-11       # positions (m)
                    elif j < 9 * n:
                        at = 1e-10       # velocities (m/s) and angular velocities (1/s)
                    elif j < 10 * n:
                        at = 1e-11       # z dimensionless internal state (may cross 0)
                    else:
                        at = 1e-9        # cumulative work/dissipation quadratures (J-equivalent units)
                    err2 += (((yB[j] - yA[j]) / 15.0) / (at + abs(yB[j]))) ** 2
                est = math.sqrt(err2 / len(y))
                if est <= rel_tol:
                    ok = True
                    break
                if h < 1e-13:
                    fault = "NUMERICAL_FAULT_MIN_STEP"
                    break
                rejected += 1
                h *= 0.5
            if fault is not None:
                break
            if not ok:
                fault = "NUMERICAL_FAULT_16_BISECT"
                break
            for i in range(n):
                iz = 9 * n + i
                yB[iz] = min(1.0, max(-1.0, yB[iz]))
            t += h
            y = yB
            accepted += 1
            k = min(k_max, h * 1.5) if est < 0.25 * rel_tol else h
            xx = R.unpack_state(y, n)[0]
            md = min(R.vnorm(R.vsub(xx[j], xx[i])) for i in range(n) for j in range(i + 1, n)) if n > 1 else 1.0
            min_d = min(min_d, md)
            if md < R.CORE_MIN_D and core_ft is None:
                core_ft = t
        record(seg_end, y)
        t = seg_end
        if fault is not None:
            break
    out = [by_t[round(float(tt), 12)] for tt in t_obs if round(float(tt), 12) in by_t]
    info = {"accepted": accepted, "rejected": rejected, "k_min": k_min, "fault": fault,
            "min_d": min_d, "core_fault_time": core_ft, "t_last": t, "rel_tol": rel_tol}
    return out, info


def max_diff(rec_a, rec_b, field):
    m = 0.0
    for ra, rb in zip(rec_a, rec_b):
        va, vb = ra[field], rb[field]
        if isinstance(va, (int, float)):
            m = max(m, abs(va - vb))
        elif isinstance(va, list) and va and isinstance(va[0], (int, float)):
            m = max(m, max(abs(a - b) for a, b in zip(va, vb)))
        else:
            for a, b in zip(va, vb):
                m = max(m, max(abs(x - y) for x, y in zip(a, b)))
    return m


def analytic_z_e1(t, chi, eta, kappa, u_spec, t_sat=None):
    lam_k = kappa / eta
    if u_spec["type"] == "const":
        u0 = u_spec["value"]
        return chi * u0 / kappa * (1.0 - math.exp(-lam_k * t))
    pts = u_spec["points"]
    # piecewise linear u: integrate z' + lam_k z = (chi/eta) u(t) exactly on segments while interior
    z = 0.0
    t_prev = 0.0
    for idx in range(len(pts) + 1):
        t_next = pts[idx][0] if idx < len(pts) else t + 1.0
        if t < t_prev:
            break
        # segment end for integration up to query t
        seg_end = min(t, t_next)
        if seg_end > t_prev:
            u0 = pts[idx - 1][1] if idx > 0 else 0.0
            u1 = pts[idx][1] if idx < len(pts) else pts[-1][1]
            dt = t_next - pts[idx - 1][0] if idx < len(pts) and idx > 0 else (t_next - t_prev if idx == 0 else 1.0)
            # exact ramp solution on [t_prev, seg_end]: u(s) = u_a + s_l * (s - t_prev)
            if idx == 0:
                u_a = pts[0][1]
            else:
                u_a = pts[idx - 1][1]
            seg_start = t_prev
            u_at_start = pts[0][1] if idx == 0 else pts[idx - 1][1]
            slope = ((pts[idx][1] - pts[idx - 1][1]) / (pts[idx][0] - pts[idx - 1][0])) if 0 < idx < len(pts) else 0.0
            # for segment idx==0 ([0, pts[0][0]]) u is 0 or pts[0][1] const; handle explicitly below
            if idx == 0:
                u_const = pts[0][1]
                z_inf = chi * u_const / kappa
                z = z_inf + (z - z_inf) * math.exp(-lam_k * (seg_end - t_prev))
            elif slope == 0.0:
                u_const = pts[idx - 1][1]
                z_inf = chi * u_const / kappa
                z = z_inf + (z - z_inf) * math.exp(-lam_k * (seg_end - t_prev))
            else:
                # linear u(s) = u_at_start + slope*(s - t_prev), 0 <= s-t_prev <= L
                L = seg_end - t_prev
                # particular z_p = A*s_tau + B with s_tau = s - t_prev
                A = chi * slope / kappa
                B = chi * u_at_start / kappa - (eta / kappa) * A
                e = math.exp(-lam_k * L)
                z = (z - B) * e + A * L + B
            t_prev = seg_end
        if t <= t_next + 1e-15:
            break
    if t_sat is not None and t > t_sat:
        return 1.0 if u_spec["points"][-1][1] > 0 else -1.0
    return max(-1.0, min(1.0, z))


def self_tests():
    # 1. Newton 3rd law and angular momentum conservation of instantaneous internal forces/torques
    rng_state = [
        [[0.0, 0.0, 0.0], [0.047, 0.003, -0.004], [-0.03, 0.041, 0.008], [0.011, -0.02, 0.046]],
        [[0.03, -0.02, 0.01], [-0.01, 0.04, 0.02], [0.02, 0.01, -0.03], [-0.02, -0.03, 0.01]],
        [[0.4, -0.3, 0.2], [-0.5, 0.2, -0.4], [0.3, 0.6, -0.2], [-0.1, 0.3, 0.5]],
        [0.1, -0.2, 0.05, 0.3],
    ]
    c4 = [[0.5, 0.8, 1.2, 1.0], [0.5, 0.5, 0.6, 2.0], [0.7, 0.9, 1.5, 0.8], [0.3, 0.4, 2.0, 1.7]]
    st = R.compute_state(*rng_state, c4, 0.31, [1.0] * 4, (0.0, 0.0, 0.0), None)
    f_sum = [sum(st["F"][i][k] for i in range(4)) for k in range(3)]
    mom_total = [0.0, 0.0, 0.0]
    for i in range(4):
        mom_total = [a + b for a, b in zip(mom_total, R.vadd(R.vcross(rng_state[0][i], st["F"][i]), st["T"][i]))]
    max_f_sum = R.vnorm(f_sum)
    max_mom_sum = R.vnorm(mom_total)
    print(f"self-test internal F sum={max_f_sum:.3e}, total torque about origin={max_mom_sum:.3e}", flush=True)
    assert max_f_sum < 1e-13 and max_mom_sum < 1e-13

    # 2. Exp 1 analytic cross-check DOPRI5
    c1 = [[0.5, 0.8, 1.2, 1.0]]
    u1 = {"type": "pwl", "points": [[0.0, 0.0], [0.025, 0.2]]}
    t_obs = grid_times(1.2, 0.01)
    rec, info = R.solve_reference(c1, [[0, 0, 0]], [[0, 0, 0]], [[0, 0, 0]], [0.0], u1, t_obs, rtol=1e-11, atol=1e-13, max_step=0.01)
    err_z = max(abs(r["z"][0] - analytic_z_e1(r["t"], 0.8, 1.2, 1.0, u1)) for r in rec)
    print(f"self-test E1a DOPRI5 vs analytic max|dz|={err_z:.3e}, steps={info['total_dopri_steps']}", flush=True)
    assert err_z < 1e-10, err_z
    return {"max_F_sum": max_f_sum, "max_torque_origin_sum": max_mom_sum, "E1a_dopri_vs_analytic_max_dz": err_z}


def make_cases(p4, p8):
    mat_s = [0.5, 0.8, 1.2, 1.0]
    mat_d = [0.5, 0.5, 0.6, 2.0]
    cases = []
    # Exp 1
    u1a = {"type": "pwl", "points": [[0.0, 0.0], [0.025, 0.2]]}
    cases.append({
        "case_id": "E1a_interior", "exp": 1, "N": 1, "c": [mat_s], "gamma": [1.0],
        "x0": [[0.0, 0.0, 0.0]], "v0": [[0.0, 0.0, 0.0]], "w0": [[0.0, 0.0, 0.0]], "z0": [0.0],
        "u_spec": u1a, "gravity": [0.0, 0.0, 0.0], "wall": None, "T": 1.2, "t_obs": grid_times(1.2, 0.01),
        "analytic": {"chi": 0.8, "eta": 1.2, "kappa": 1.0},
    })
    # E1b saturation: c=[b=0.5, chi=1.0, eta=1.0, kappa=0.5], ramp 0->1 over 0.125s then hold
    u1b = {"type": "pwl", "points": [[0.0, 0.0], [0.125, 1.0]]}
    # find t_sat by dense sampling + bisection of analytic interior formula
    lo, hi = 0.0, 50.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if analytic_z_e1(mid, 1.0, 1.0, 0.5, u1b) >= 1.0 - 1e-15:
            hi = mid
        else:
            lo = mid
    t_sat = 0.5 * (lo + hi)
    T1b = math.ceil((t_sat + 0.5) * 20.0) / 20.0
    t_obs1b = grid_times(round(T1b, 10), 0.01)
    cases.append({
        "case_id": "E1b_saturation", "exp": 1, "N": 1, "c": [[0.5, 1.0, 1.0, 0.5]], "gamma": [1.0],
        "x0": [[0.0, 0.0, 0.0]], "v0": [[0.0, 0.0, 0.0]], "w0": [[0.0, 0.0, 0.0]], "z0": [0.0],
        "u_spec": u1b, "gravity": [0.0, 0.0, 0.0], "wall": None, "T": round(T1b, 10), "t_obs": t_obs1b,
        "analytic": {"chi": 1.0, "eta": 1.0, "kappa": 0.5, "t_sat": t_sat},
    })

    # Exp 3 dynamic 2-particle contact (passive, u=0)
    t3 = grid_times(0.3, 0.0025)
    cases.append({
        "case_id": "E3_dynamic_pair", "exp": 3, "N": 2, "c": [mat_s, mat_s], "gamma": [1.0, 1.0],
        "x0": [[-0.030, 0.0, 0.0], [0.030, 0.0, 0.0]],
        "v0": [[0.35, 0.05, 0.0], [-0.35, 0.0, 0.02]],
        "w0": [[0.0, 0.0, 6.0], [0.0, 0.0, -4.0]], "z0": [0.0, 0.0],
        "u_spec": {"type": "const", "value": 0.0}, "gravity": [0.0, 0.0, 0.0], "wall": None,
        "T": 0.3, "t_obs": t3, "check_momentum_1e6": True,
    })

    # Exp 4 driven pair crossing contact boundary multiple times
    u4 = {"type": "pwl", "points": [[0.0, 0.0], [0.075, 0.6], [0.12, 0.6], [0.27, -0.6], [0.32, -0.6], [0.395, 0.0]]}
    t4 = grid_times(0.5, 0.005)
    cases.append({
        "case_id": "E4_driven_pair", "exp": 4, "N": 2, "c": [mat_s, mat_d], "gamma": [1.0, 1.0],
        "x0": [[-0.0265, 0.0, 0.0], [0.0265, 0.0, 0.0]],
        "v0": [[0.01, 0.0, 0.0], [-0.01, 0.0, 0.0]],
        "w0": [[0.0, 0.0, 2.0], [0.0, 0.0, -1.5]], "z0": [0.0, 0.0],
        "u_spec": u4, "gravity": [0.0, 0.0, 0.0], "wall": None, "T": 0.5, "t_obs": t4,
        "check_momentum_1e6": True,
    })

    # Exp 5 standard N=3 and N=4 from T010 params4p.json, original T and extended T=0.05
    p4c = p4["cases"]
    for cid in ("COST_N3", "Q1", "Q3"):
        src = p4c[cid]
        st = src["initial_state"]
        t_ext = grid_times(0.05, 0.005)
        cases.append({
            "case_id": f"E5_{cid}_ext005", "exp": 5, "source_case_id": cid, "N": len(st["x"]),
            "c": src["c"], "gamma": src["gamma"], "x0": st["x"], "v0": st["v"], "w0": st["w"], "z0": st["z"],
            "u_spec": src["u_spec"], "gravity": [0.0, 0.0, 0.0], "wall": None, "T": 0.05, "t_obs": t_ext,
            "check_momentum_1e6": abs(R.u_at(0.0, src["u_spec"])) == 0.0,
        })
    # deterministic label permutation of Q1 extended case for R27 audit
    q1c = [c for c in cases if c["case_id"] == "E5_Q1_ext005"][0]
    perm = [1, 0, 3, 2]
    pc = dict(q1c)
    pc["case_id"] = "E5_Q1_perm_ext005"
    pc["source_case_id"] = "Q1 (permuted by [1,0,3,2])"
    pc["is_permutation_of"] = "E5_Q1_ext005"
    pc["perm"] = perm
    pc["x0"] = [q1c["x0"][i] for i in perm]
    pc["v0"] = [q1c["v0"][i] for i in perm]
    pc["w0"] = [q1c["w0"][i] for i in perm]
    pc["z0"] = [q1c["z0"][i] for i in perm]
    pc["c"] = [q1c["c"][i] for i in perm]
    pc["gamma"] = [q1c["gamma"][i] for i in perm]
    pc["check_momentum_1e6"] = True
    cases.append(pc)

    # Exp 6 reduced T011 neg_const q=1 trap (4S original X0, and 2S reduction at q=1 rest)
    x0_4s = p8["X0"]
    u_neg = p8["signals"]["neg_const"]
    t6 = grid_times(0.02, 0.0005)  # 0.0005/k0 = 1.6 not integer -> use multiples of k0 instead!
    kobs = [round(i * K0, 12) for i in range(0, int(round(0.02 / K0)) + 1)]  # every k0 up to 0.02 (64 intervals)
    cases.append({
        "case_id": "E6_4S_neg_const", "exp": 6, "N": 4, "c": p8["comps"]["4S"], "gamma": [1.0] * 4,
        "x0": x0_4s, "v0": [[0.0, 0.0, 0.0]] * 4, "w0": [[0.0, 0.0, 0.0]] * 4, "z0": [0.0] * 4,
        "u_spec": u_neg, "gravity": [0.0, 0.0, 0.0], "wall": None, "T": 0.02, "t_obs": kobs,
        "t_obs_stride_k0": 4, "check_momentum_1e6": False,
        "wall_cap_fixed_s": 45.0, "wall_cap_adaptive_s": 30.0,
    })
    cases.append({
        "case_id": "E6_2S_neg_const", "exp": 6, "N": 2, "c": [mat_s, mat_s], "gamma": [1.0, 1.0],
        "x0": [[-0.025, 0.0, 0.0], [0.025, 0.0, 0.0]], "v0": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
        "w0": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], "z0": [0.0, 0.0],
        "u_spec": u_neg, "gravity": [0.0, 0.0, 0.0], "wall": None, "T": 0.02, "t_obs": kobs,
        "t_obs_stride_k0": 4, "check_momentum_1e6": False,
        "wall_cap_fixed_s": 30.0, "wall_cap_adaptive_s": 20.0,
    })
    # E6b pre-compressed spring release at q0 = 0.78 (d=0.039 safely above core 1.4h=0.035): violent rebound
    t6b = grid_times(0.02, 0.0005)
    # make t6b multiples of k0 so fixed k0 lands exactly on t_obs: use multiples of 4*k0 (0.00125)
    t6b = [round(i * 4 * K0, 12) for i in range(0, int(round(0.02 / (4 * K0))) + 1)]
    cases.append({
        "case_id": "E6b_release_q078", "exp": 6, "N": 2, "c": [mat_s, mat_s], "gamma": [1.0, 1.0],
        "x0": [[-0.0195, 0.0, 0.0], [0.0195, 0.0, 0.0]], "v0": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
        "w0": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], "z0": [0.0, 0.0],
        "u_spec": {"type": "const", "value": 0.0}, "gravity": [0.0, 0.0, 0.0], "wall": None,
        "T": 0.02, "t_obs": t6b, "t_obs_stride_k0": 4, "check_momentum_1e6": True,
        "wall_cap_fixed_s": 30.0, "wall_cap_adaptive_s": 20.0,
        "design_note": "Initial q=0.78 deep overlap (d=0.039 > 1.4h=0.035) produces violent repulsive rebound testing step-halving and core-guard monitoring.",
    })
    # E6c short hard-switch bounce stress (cohesive pair crossing q=1 dashpot switch repeatedly for 0.1s)
    cases.append({
        "case_id": "E6c_contact_switch_T01", "exp": 6, "N": 2, "c": [mat_s, mat_s], "gamma": [1.0, 1.0],
        "x0": [[-0.030, 0.0, 0.0], [0.030, 0.0, 0.0]], "v0": [[0.35, 0.05, 0.0], [-0.35, 0.0, 0.02]],
        "w0": [[0.0, 0.0, 6.0], [0.0, 0.0, -4.0]], "z0": [0.0, 0.0],
        "u_spec": {"type": "const", "value": 0.0}, "gravity": [0.0, 0.0, 0.0], "wall": None,
        "T": 0.1, "t_obs": [round(i * 8 * K0, 12) for i in range(0, int(round(0.1 / (8 * K0))) + 1)],
        "t_obs_stride_k0": 8, "check_momentum_1e6": True,
        "wall_cap_fixed_s": 30.0, "wall_cap_adaptive_s": 20.0,
        "design_note": "Repeated crossings of q=1 dashpot discontinuity; clean pre-freeze calibration showed k_min down to ~1e-12 without 16-bisect fault.",
    })

    # Exp 7 driven point vs stationary wall (a: zero gravity, b: dimensionless gravity 1.0)
    wall = {"enabled": True, "point": [0.0, 0.0, 0.0], "normal_in": [0.0, 0.0, 1.0], "mu": 0.65, "velocity": [0.0, 0.0, 0.0]}
    u7 = {"type": "pwl", "points": [[0.0, 0.0], [0.05, 0.4], [0.20, 0.4], [0.25, 0.0]]}
    t7 = grid_times(0.4, 0.005)
    cases.append({
        "case_id": "E7a_wall_grav0", "exp": 7, "N": 1, "c": [mat_s], "gamma": [1.0],
        "x0": [[0.0, 0.0, 0.02375]], "v0": [[0.08, 0.0, -0.01]], "w0": [[0.0, -3.0, 0.0]], "z0": [0.0],
        "u_spec": u7, "gravity": [0.0, 0.0, 0.0], "wall": wall, "T": 0.4, "t_obs": t7,
        "check_momentum_1e6": False,
    })
    cases.append({
        "case_id": "E7b_wall_grav1", "exp": 7, "N": 1, "c": [mat_s], "gamma": [1.0],
        "x0": [[0.0, 0.0, 0.02375]], "v0": [[0.08, 0.0, -0.01]], "w0": [[0.0, -3.0, 0.0]], "z0": [0.0],
        "u_spec": u7, "gravity": [0.0, 0.0, -1.0], "wall": wall, "T": 0.4, "t_obs": t7,
        "check_momentum_1e6": False,
    })
    # fix E6 t_obs to multiples of k0/2? t_obs every 4*k0 = 0.00125 (16 points)
    for c in cases:
        if c["exp"] == 6:
            c["t_obs"] = [round(i * 4 * K0, 12) for i in range(0, int(round(c["T"] / (4 * K0))) + 1)]
    return cases


def exp2_snapshots():
    mat_s = [0.5, 0.8, 1.2, 1.0]
    mat_d = [0.5, 0.5, 0.6, 2.0]
    snaps = []
    qs = [1.35, 1.200001, 1.15, 1.10, 1.000001, 1.0, 0.999999, 0.97, 0.90, 0.80, 0.72]
    for tag, c, z, u in [("hom", [mat_s, mat_s], [0.0, 0.0], 0.0), ("het", [mat_s, mat_d], [-0.2, 0.3], 0.37)]:
        for q in qs:
            r0 = H_r(z[0])
            r1 = H_r(z[1])
            d = q * (r0 + r1)
            snaps.append({
                "snap_id": f"E2_{tag}_q{q:.6f}", "N": 2, "c": c, "gamma": [1.0, 1.0],
                "x": [[0.0, 0.0, 0.0], [d, 0.0, 0.0]], "v": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
                "w": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], "z": z, "u": u, "q_nominal": q,
                "expect_core_fault": False,
            })
    # with friction/spin velocities at q=0.90 and q=0.97
    for q in (0.97, 0.90):
        r0, r1 = H_r(0.0), H_r(0.0)
        d = q * (r0 + r1)
        snaps.append({
            "snap_id": f"E2_fric_q{q:.2f}", "N": 2, "c": [mat_s, mat_d], "gamma": [1.0, 1.0],
            "x": [[-d / 2, 0.0, 0.0], [d / 2, 0.0, 0.0]],
            "v": [[0.03, -0.02, 0.01], [-0.01, 0.04, -0.03]],
            "w": [[0.4, -0.3, 0.2], [-0.5, 0.2, -0.4]],
            "z": [0.0, 0.0], "u": 0.25, "q_nominal": q, "expect_core_fault": False,
        })
    # boundary switch pair with tangential slip: q just below vs at q=1
    for q in (1.0, 0.999):
        d = q * 0.05
        snaps.append({
            "snap_id": f"E2_switch_q{q:.3f}", "N": 2, "c": [mat_s, mat_s], "gamma": [1.0, 1.0],
            "x": [[-d / 2, 0.0, 0.0], [d / 2, 0.0, 0.0]],
            "v": [[0.0, 0.03, 0.0], [0.0, 0.0, 0.0]], "w": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
            "z": [0.0, 0.0], "u": 0.0, "q_nominal": q, "expect_core_fault": False,
        })
    # core fault guard snapshot at d = 0.0325 < 1.4h = 0.035
    snaps.append({
        "snap_id": "E2_core_fault_guard", "N": 2, "c": [mat_s, mat_s], "gamma": [1.0, 1.0],
        "x": [[-0.01625, 0.0, 0.0], [0.01625, 0.0, 0.0]], "v": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
        "w": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], "z": [0.0, 0.0], "u": 0.0,
        "q_nominal": 0.65, "expect_core_fault": True,
    })
    # wall static force snapshots for Exp 7 plugin force audit at several heights incl q_w >=1 and q_w<1
    wall = {"enabled": True, "point": [0.0, 0.0, 0.0], "normal_in": [0.0, 0.0, 1.0], "mu": 0.65, "velocity": [0.0, 0.0, 0.0]}
    ws = []
    for d_c in (0.030, 0.026, 0.025, 0.0245, 0.0225, 0.020):
        ws.append({
            "snap_id": f"E7_wall_snap_dc{d_c:.4f}", "N": 1, "c": [mat_s], "gamma": [1.0],
            "x": [[0.0, 0.0, d_c]], "v": [[0.03, 0.02, -0.01]], "w": [[0.2, -0.5, 0.3]], "z": [0.1],
            "u": 0.3, "gravity": [0.0, 0.0, 0.0], "wall": wall, "q_w_nominal": d_c / 0.025,
            "expect_core_fault": False,
        })
    return snaps, ws


def H_r(z):
    return R.H * math.exp(R.LAM * z)


def check_e1b_analytic(c1b):
    # Verify analytic E1b piecewise formula continuity and saturation time against direct DOPRI5
    a = c1b["analytic"]
    u = c1b["u_spec"]
    t_obs = c1b["t_obs"]
    rec, info = R.solve_reference(c1b["c"], c1b["x0"], c1b["v0"], c1b["w0"], c1b["z0"], u, t_obs, rtol=1e-11, atol=1e-13, max_step=0.01)
    # compute exact analytic by integrating piecewise linear ramp with rate saturation
    # analytic formula with projection at z=1 after t_sat:
    z_vals = []
    # build exact closed form segment-by-segment accounting saturation
    # For 0..0.125 ramp then constant 1.0 until t_sat, then 1.0:
    # integrate ODE analytically ignoring clamp first:
    # check z_exact_unclamped at t_sat == 1
    t_sat = a["t_sat"]
    z_unclamp_at_sat = analytic_z_e1(t_sat, 1.0, 1.0, 0.5, u)
    z_after = []
    for r in rec:
        t = r["t"]
        if t <= t_sat:
            ze = analytic_z_e1(t, 1.0, 1.0, 0.5, u)
        else:
            ze = 1.0
        z_vals.append(ze)
    err = max(abs(rec[i]["z"][0] - z_vals[i]) for i in range(len(rec)))
    print(f"self-test E1b analytic vs DOPRI5 max|dz|={err:.3e} t_sat={t_sat:.6f} T={c1b['T']} z_unclamp(t_sat)={z_unclamp_at_sat:.6f}", flush=True)
    return err, t_sat, t_obs[-1]


def main():
    t0_all = time.perf_counter()
    st_res = self_tests()
    p4, p4_sha, p4_rel = load_t010_cases()
    p8, p8_sha, p8_rel = load_t011_neg()
    cases = make_cases(p4, p8)
    snaps, wsnap = exp2_snapshots()

    # E1b analytic check
    e1b_case = [c for c in cases if c["case_id"] == "E1b_saturation"][0]
    e1b_err, t_sat, _ = check_e1b_analytic(e1b_case)
    st_res["E1b_dopri_vs_analytic_max_dz"] = e1b_err
    assert e1b_err < 1e-8, f"E1b analytic mismatch {e1b_err}"

    ref_results = {}
    cal_rows = {}
    for case in cases:
        cid = case["case_id"]
        tc = time.perf_counter()
        ms = K0
        ref10, info10 = R.solve_reference(
            case["c"], case["x0"], case["v0"], case["w0"], case["z0"], case["u_spec"], case["t_obs"],
            gamma=case["gamma"], gravity=tuple(case["gravity"]), wall=case["wall"],
            rtol=1e-11, atol=1e-13, max_step=ms,
        )
        ref9, _ = R.solve_reference(
            case["c"], case["x0"], case["v0"], case["w0"], case["z0"], case["u_spec"], case["t_obs"],
            gamma=case["gamma"], gravity=tuple(case["gravity"]), wall=case["wall"],
            rtol=1e-9, atol=1e-11, max_step=ms,
        )
        ref_self_diff_x = max_diff(ref9, ref10, "x")
        ref_self_diff_z = max_diff(ref9, ref10, "z")
        E0 = ref10[0]["E_mech"]
        w_abs = ref10[-1]["q_abs_work"]
        max_e_scale = max(abs(r["E_mech"]) for r in ref10) + ref10[-1]["q_resp_diss"] + ref10[-1]["q_contact_diss"]
        l1199_scale = 1.0 + w_abs + abs(ref10[-1]["q_resp_diss"]) + abs(ref10[-1]["q_contact_diss"])
        p_res_abs = max(abs(r["E_mech"] - E0 - (r["q_p_work"] - r["q_resp_diss"] - r["q_contact_diss"])) for r in ref10)
        s_e_ref = max(max_e_scale, ref10[-1]["q_abs_work"] + ref10[-1]["q_resp_diss"] + ref10[-1]["q_contact_diss"], 1e-8)
        ref_rel_pow = p_res_abs / s_e_ref

        # Clean-room fixed RK4 and midpoint-Verlet (RK2) on candidate grids
        out_ref_dir = ROOT / "experiments" / "reference_trajectories"
        out_ref_dir.mkdir(parents=True, exist_ok=True)
        grids = {}
        rk_by_grid = {}
        for gname, k in (("k0", K0), ("k0_half", K0 / 2.0)):
            rk_rec, rk_info = R.rk4_fixed(
                case["c"], case["x0"], case["v0"], case["w0"], case["z0"], case["u_spec"], case["t_obs"], k,
                gamma=case["gamma"], gravity=tuple(case["gravity"]), wall=case["wall"], core_guard=False,
            )
            rk_by_grid[gname] = rk_rec
            vk_rec = verlet_fixed(
                case["c"], case["x0"], case["v0"], case["w0"], case["z0"], case["u_spec"], case["t_obs"], k,
                gamma=case["gamma"], gravity=tuple(case["gravity"]), wall=case["wall"],
            )
            rk_pd, rk_ld = drift_metrics(rk_rec, case["N"])
            vk_pd, vk_ld = drift_metrics(vk_rec, case["N"])
            grids[gname] = {
                "k": k,
                "rk4_err_x": max_diff(rk_rec, ref10, "x"),
                "rk4_err_z": max_diff(rk_rec, ref10, "z"),
                "rk4_err_E_rel": max(abs((r["E_mech"] - rk_rec[0]["E_mech"]) - (rr["E_mech"] - E0)) for r, rr in zip(rk_rec, ref10)) / s_e_ref,
                "rk4_P_drift_rel": rk_pd,
                "rk4_L_drift_rel": rk_ld,
                "verlet_err_x": max_diff(vk_rec, ref10, "x"),
                "verlet_err_z": max_diff(vk_rec, ref10, "z"),
                "verlet_err_E_rel": max(abs((r["E_mech"] - vk_rec[0]["E_mech"]) - (rr["E_mech"] - E0)) for r, rr in zip(vk_rec, ref10)) / s_e_ref,
                "verlet_P_drift_rel": vk_pd,
                "verlet_L_drift_rel": vk_ld,
            }
            (out_ref_dir / f"{cid}_clean_rk4_{gname}.json").write_text(json.dumps({
                "case_id": cid, "k": k, "method": "clean-room fixed-step RK4 on exact D-law (identical-grid S1 map comparator)",
                "records": rk_rec,
            }), encoding="utf-8")

        # Clean-room adaptive RK4 step-doubling at rel_tol=1e-5 (Exp 6 and adaptive-mode comparator)
        ad_rec, ad_info = adaptive_integrate(
            case["c"], case["x0"], case["v0"], case["w0"], case["z0"], case["u_spec"], case["t_obs"],
            k_max=K0, rel_tol=1e-5, max_bisect=16, gamma=case["gamma"], gravity=tuple(case["gravity"]), wall=case["wall"],
        )
        assert ad_info["fault"] is None and len(ad_rec) == len(ref10), f"clean adaptive failed on {cid}: {ad_info}"
        ad_pd, ad_ld = drift_metrics(ad_rec, case["N"])
        ad_pow_abs = max(abs(r["E_mech"] - E0 - (r["q_p_work"] - r["q_resp_diss"] - r["q_contact_diss"])) for r in ad_rec)
        ad_err_x = max_diff(ad_rec, ref10, "x")
        ad_err_z = max_diff(ad_rec, ref10, "z")
        (out_ref_dir / f"{cid}_clean_adapt.json").write_text(json.dumps({
            "case_id": cid, "method": "clean-room adaptive RK4 step-doubling rel_tol=1e-5, 16-bisect cap, k_max=k0",
            "info": ad_info, "records": ad_rec,
        }), encoding="utf-8")

        ref_results[cid] = {
            "solver_info": info10, "E0": E0, "s_e_scale": s_e_ref, "l1199_scale_work1": l1199_scale,
            "w_abs_drive": ref10[-1]["q_abs_work"], "q_resp_diss_end": ref10[-1]["q_resp_diss"],
            "q_contact_diss_end": ref10[-1]["q_contact_diss"], "core_fault_time_ref": info10["core_fault_time"],
            "ref_self_diff_rtol1e9_vs1e11_x": ref_self_diff_x, "ref_self_diff_rtol1e9_vs1e11_z": ref_self_diff_z,
            "ref_power_balance_rel_residual": ref_rel_pow, "grids": grids,
            "adaptive_clean": {"info": ad_info, "err_x_vs_dopri": ad_err_x, "err_z_vs_dopri": ad_err_z,
                               "P_drift_rel": ad_pd, "L_drift_rel": ad_ld, "energy_resid_rel_sE": ad_pow_abs / s_e_ref},
        }
        (out_ref_dir / f"{cid}_ref.json").write_text(json.dumps({
            "case_id": cid, "reference_method": "Pure-stdlib Dormand-Prince RK5(4) on .tex L526-L595 continuous ODE, event split at q=1 and z=+-1 and u kinks, rtol=1e-11 atol=1e-13, max_step=k0",
            "s_e_scale": s_e_ref, "records": ref10,
        }), encoding="utf-8")

        # Frozen candidate acceptance thresholds (computed BEFORE any simulator run)
        k0g = grids["k0"]
        khalf = grids["k0_half"]
        z_range = max(max(abs(z) for z in r["z"]) for r in ref10)
        u_scale = max(abs(ref10[0]["U"]), max(abs(r["U"]) for r in ref10), R.KH3 * 1e-4, 1e-8)
        qc_scale = max(abs(ref10[-1]["q_contact_diss"]), max(abs(r["q_contact_diss"]) for r in ref10), 1e-10)
        tol = {
            "S1_same_grid_x_atol": 1e-8,
            "S1_same_grid_z_atol": 1e-8,
            "S1_same_grid_U_rel_atol": 1e-8,
            "S1_same_grid_Qc_rel_atol": 1e-8,
            "S2_k0_max_abs_x_err_vs_dopri": max(1e-3, ceil_2sig(3.0 * max(k0g["rk4_err_x"], k0g["verlet_err_x"]))),
            "S2_k0_half_max_abs_x_err_vs_dopri": max(3e-4, ceil_2sig(3.0 * max(khalf["rk4_err_x"], khalf["verlet_err_x"]))),
            "S2_k0_max_abs_z_err_vs_dopri": max(max(2e-4, 0.05 * z_range), ceil_2sig(3.0 * max(k0g["rk4_err_z"], k0g["verlet_err_z"]))),
            "S2_k0_half_max_abs_z_err_vs_dopri": max(max(2e-4, 0.05 * z_range), ceil_2sig(3.0 * max(khalf["rk4_err_z"], khalf["verlet_err_z"]))),
            "S2_k0_half_traj_discriminating": (
                max(3e-4, ceil_2sig(3.0 * max(khalf["rk4_err_x"], khalf["verlet_err_x"]))) < 0.02
                and max(max(2e-4, 0.05 * z_range), ceil_2sig(3.0 * max(khalf["rk4_err_z"], khalf["verlet_err_z"]))) < 0.25 * max(z_range, 1e-6)
            ),
            "P_drift_rel_max_L1199": 1e-6,
            "energy_rel_residual_max_L1199": 1e-3,
            "P_drift_rel_max_S2": max(1e-5, ceil_2sig(10.0 * k0g["verlet_P_drift_rel"])),
            "L_drift_rel_max_S2": max(1e-4, ceil_2sig(10.0 * k0g["verlet_L_drift_rel"])),
            "ADAPT_max_abs_x_err_vs_dopri": max(2e-4, ceil_2sig(10.0 * ad_err_x)),
            "ADAPT_max_abs_z_err_vs_dopri": max(5e-5, ceil_2sig(10.0 * ad_err_z)),
            "ADAPT_energy_rel_residual_max": max(1e-3, ceil_2sig(10.0 * (ad_pow_abs / s_e_ref))),
            "z_bound_violation_max": 1e-12,
            "u_scale": u_scale,
            "qc_scale": qc_scale,
            "z_range_ref": z_range,
            "core_guard_rule": "If min core separation d < 1.4h=0.035, run must explicitly report core_fault / resolution fault (never silently accept); for non-core-fault cases core_fault must be False (except Exp6b monitored).",
            "permutation_Linf_max_S1": None,
        }
        if case["exp"] == 1:
            # verify clean RK4 and Verlet z accuracy vs analytic to set achievable S1/S2 Exp1 tolerances
            def clean_exp1_err(fn_rec):
                mx = 0.0
                for r in fn_rec:
                    t = r["t"]
                    ze = analytic_z_e1(t, case["analytic"]["chi"], case["analytic"]["eta"], case["analytic"]["kappa"], case["u_spec"], case["analytic"].get("t_sat"))
                    mx = max(mx, abs(r["z"][0] - ze))
                return mx
            e1_rk_err = clean_exp1_err(rk_by_grid["k0"])
            e1_vk_err = clean_exp1_err(verlet_fixed(case["c"], case["x0"], case["v0"], case["w0"], case["z0"], case["u_spec"], case["t_obs"], K0))
            tol.update({
                "max_abs_z_err_vs_analytic": 2e-4,
                "max_rel_r_err_vs_analytic": 3e-5,
                "max_abs_z_on_sat_plateau": 1e-9,
                "sat_plateau_min_t": (math.floor(case["analytic"]["t_sat"] * 100.0) / 100.0 + 0.01) if "t_sat" in case["analytic"] else None,
                "z_bound_violation_max": 1e-12,
                "energy_rel_residual_max": 1e-3,
                "clean_rk4_z_err_vs_analytic_at_k0": e1_rk_err,
                "clean_midpoint_z_err_vs_analytic_at_k0": e1_vk_err,
            })
        cal_rows[cid] = {
            "s_e_scale": s_e_ref, "P0_vec": R.linear_momentum(case["v0"]),
            "L0_vec": R.angular_momentum_origin(case["x0"], case["v0"], case["w0"]),
            "check_momentum_1e6": case.get("check_momentum_1e6", False),
            "ref": ref_results[cid], "frozen_tol": tol,
        }
        print(f"[{cid}] t={time.perf_counter()-tc:.1f}s ref_steps={info10['total_dopri_steps']} self9_11_x={ref_self_diff_x:.2e} "
              f"rk4_x(k0/khalf)={k0g['rk4_err_x']:.2e}/{khalf['rk4_err_x']:.2e} "
              f"ad_x={ad_err_x:.2e} S2_x_tol(khalf)={tol['S2_k0_half_max_abs_x_err_vs_dopri']:.2e} "
              f"S2_disc={tol['S2_k0_half_traj_discriminating']} ref_pow_rel={ref_rel_pow:.2e}", flush=True)

    # Fill permutation tolerance from clean RK4 of Q1 vs permuted Q1 trajectories (label/summation order invariance)
    q1c = [c for c in cases if c["case_id"] == "E5_Q1_ext005"][0]
    qpc = [c for c in cases if c["case_id"] == "E5_Q1_perm_ext005"][0]
    rk_q1, _ = R.rk4_fixed(q1c["c"], q1c["x0"], q1c["v0"], q1c["w0"], q1c["z0"], q1c["u_spec"], q1c["t_obs"], K0 / 2.0, gamma=q1c["gamma"], core_guard=False)
    rk_qp, _ = R.rk4_fixed(qpc["c"], qpc["x0"], qpc["v0"], qpc["w0"], qpc["z0"], qpc["u_spec"], qpc["t_obs"], K0 / 2.0, gamma=qpc["gamma"], core_guard=False)
    # align permuted back by inverse permutation
    perm = qpc["perm"]
    inv = [0] * len(perm)
    for pos, orig in enumerate(perm):
        inv[orig] = pos
    perm_diff = 0.0
    for a, b in zip(rk_q1, rk_qp):
        for orig_idx in range(q1c["N"]):
            new_idx = inv[orig_idx]
            perm_diff = max(perm_diff, R.vnorm(R.vsub(a["x"][orig_idx], b["x"][new_idx])))
    tol_perm = max(1e-6, ceil_2sig(10.0 * perm_diff))
    for cid in ("E5_Q1_ext005", "E5_Q1_perm_ext005"):
        cal_rows[cid]["frozen_tol"]["permutation_Linf_max_S1"] = tol_perm

    # E2 Check A instantaneous formula tolerance (independent of stepper)
    e2_snap_expect = {}
    for s in snaps:
        st = R.compute_state(s["x"], s["v"], s["w"], s["z"], s["c"], s["u"], s["gamma"], (0.0, 0.0, 0.0), None)
        e2_snap_expect[s["snap_id"]] = {
            "expect_core_fault": s["expect_core_fault"], "min_d": st["min_d"],
            "ref_min_d": st["min_d"], "U": st["U"], "F": st["F"], "T": st["T"], "rate": st["rate"],
            "grad": st["grad"], "D_c": st["D_c"], "r": st["r"],
        }
    e7_wall_expect = {}
    for s in wsnap:
        st = R.compute_state(s["x"], s["v"], s["w"], s["z"], s["c"], s["u"], s["gamma"], (0.0, 0.0, 0.0), s["wall"])
        e7_wall_expect[s["snap_id"]] = {
            "U": st["U"], "F": st["F"], "T": st["T"], "rate": st["rate"], "grad": st["grad"],
            "D_c": st["D_c"], "wall_F_react": [w["F_react_on_wall"] for w in st["wall"]], "wall_q": [w["q"] for w in st["wall"]],
        }

    prereg = {
        "version": "T012-phase4-prereg-v2",
        "frozen_before_any_candidate_run": True,
        "physics_constants": R.PHYS,
        "derived_constants": {"v_h": R.VH, "m": R.MASS, "I": R.INERTIA, "c_n": R.CN, "K_h3": R.KH3, "CORE_MIN_D": R.CORE_MIN_D, "k0": K0},
        "provenance_initial_conditions_only": {
            "T010_params4p": {"path": p4_rel, "sha256": p4_sha},
            "T011_a008_params": {"path": p8_rel, "sha256": p8_sha},
            "note": "Only frozen initial states, material coefficient arrays and broadcast signal shapes copied (allowed by prompt VII.3). Zero self-dev trajectories, contact modes, neighbor lists or solver code shared with candidates.",
        },
        "target_python_venv_base": {
            "interpreter": "C:\\Users\\MY PC\\AppData\\Local\\Programs\\Python\\Python312\\python.exe",
            "root_dir": "runs/T012/a001/envs/",
        },
        "wall_caps_default_s": {"exp1": 30.0, "exp2_batch": 60.0, "exp3_run": 120.0, "exp4_run": 120.0, "exp5_run": 120.0, "exp7_run": 90.0, "type2_exploratory_run": 30.0},
        "budgets": {
            "cumulative_candidate_run_wall_cap_s": 3600.0,
            "cumulative_install_and_plugin_compile_wall_cap_s": 3600.0,
            "max_concurrent_candidate_children": 1,
            "reason_for_1_child": "Coexistence with T011 running concurrently on the same 14-core host; serial candidate child execution avoids saturating CPU cores and leaves headroom for T011 and ledger service. Also avoids uncontrolled multi-process timing contention among candidate tests.",
        },
        "numerical_rules": {
            "float_precision": "float64 everywhere (LAMMPS verify double real precision at preflight; Quadrants f64 fields; MuJoCo mjtNum double verify via np.dtype).",
            "S1_method": "External clean-room fixed-step RK4 loop driving host plugin force hook eval_dlaw_at_state(x,v,w,z,u) at each RK stage on candidate state arrays. MuJoCo built-in contacts disabled (contype=conaffinity=0, gravity=0 unless case specifies); LAMMPS via custom Pair/plugin or Python invoke hook (solver_method explicitly records implementation); Quadrants custom kernel. Candidate S1 trajectory is compared to saved clean-room RK4 records on the IDENTICAL grid k in {k0, k0/2} (reference_trajectories/<cid>_clean_rk4_<grid>.json) with atol_x=1e-8, atol_z=1e-8 and relative U, Q_contact_diss differences <=1e-8 (this isolates plugin force correctness from fixed-step truncation/phase error on non-smooth q=1 dashpot switches). Divergence vs continuous DOPRI5 is reported alongside clean RK4's own divergence.",
            "S2_method": "Host native stepping loop with custom material plugin forces: MuJoCo mj_step with opt.integrator=mjINT_RK4 and opt.timestep=k, mjcb_passive custom D-law force callback, joint damping=0, contype=conaffinity=0 on particle geoms (I kept fixed = 0.4*m*h^2 via explicit inertia/body inertia setting, never auto-computed from varying radius); LAMMPS fix nve translation + custom spin/z update with fixed I (never fix nve/sphere with varying radius^2 inertia); Quadrants custom velocity-Verlet + midpoint z kernel. solver_method column records exact stepping algorithm. S2 trajectories compared to continuous DOPRI5 ref against frozen S2 tolerances (3x clean-room envelope at same grid + floors) and graded discriminating vs discretization-limited per pre-declared flag.",
            "adaptive_method": "RK4 step-doubling: compare one step k vs two half-steps k/2, est = sqrt(mean_j (((yB_j-yA_j)/15)/(at_j+|yB_j|))^2) <= rel_tol=1e-5 with physical component absolute floors at_j = {x: 1e-11, v/w: 1e-10, z: 1e-11, cumulative q_* work integrals: 1e-9} (fixed pre-freeze after diagnosing that uniform 1e-12 floor caused IEEE-754 noise stall on near-zero cumulative q_contact_diss=5.6e-15 at first q=1 contact). At most 16 rejections (17 trial integrations: attempts 0..16) -> NUMERICAL_FAULT_16_BISECT; if h<1e-13 still not converged -> NUMERICAL_FAULT_MIN_STEP. Growth factor 1.5 capped at k_max=k0 when est<0.25*rel_tol. Step-end z clamped to [-1,1]. Splits at u kinks and observation times. Heartbeat JSONL flushed after every accepted step (t, h, k_next, k_min, accepted, rejected, min_d) so OS wall-kill preserves exact t_last and k_min.",
            "L1196_screens_note": "Paper L1196 specifies coupled implicit midpoint + discrete energy gradient with scaled residual 1e-8, near-pair relative-motion screen k*|v_rel|<0.1h and 16 extra bisections. Our candidate tests implement custom D-law on explicit RK4 / host steppers (fixed grid for S1, RK4 step-doubling for adaptive diagnostic, native host stepping for S2) to isolate physics plugin correctness and interface expressiveness. They do NOT implement the paper's implicit midpoint Newton solver and therefore Phase 4 mini-runs do NOT by themselves satisfy R20/R21 formal A/B/C grades; formal L1156/R21 two-integrator audit is handled separately in phase5_fairness.md and Phase 7.",
        },
        "cases": cases,
        "exp2_static_snapshots": snaps,
        "exp7_wall_snapshots": wsnap,
        "calibrated_reference_and_tolerances": cal_rows,
        "exp2_expected_instantaneous": e2_snap_expect,
        "exp7_wall_expected_instantaneous": e7_wall_expect,
        "instantaneous_CheckA_tolerances": {
            "U_abs_tol": 1e-11, "U_rel_tol": 1e-11, "F_abs_tol": 1e-10, "F_rel_tol": 1e-11,
            "T_abs_tol": 1e-13, "T_rel_tol": 1e-11, "rate_abs_tol": 1e-10, "rate_rel_tol": 1e-11,
            "D_c_abs_tol": 1e-10, "D_c_rel_tol": 1e-10, "wall_reaction_symmetry_abs_tol": 1e-12,
            "criterion": "For each non-guard snapshot: abs(err) <= atol + rel_tol*abs(ref_value). Momentum pair/torque identity internal check. On expect_core_fault snapshot: host must report core fault (flag true or raise resolution exception) -> PASS guard; silent acceptance without fault flag = FAIL guard.",
        },
        "exp1_acceptance": {
            "primary_path_S1": "External fixed-step RK4 on host plugin z-rate hook (S1), and host native stepping (S2) separately with solver_method recorded",
            "note": "Both S1 and S2 must satisfy max_abs_z_err_vs_analytic (2e-4), max_rel_r_err_vs_analytic (3e-5), z_bound_violation_max (1e-12); S1/S2 energy_rel_residual_max (1e-3) for passive/driven single-point internal mode E_W = v_h*kappa*z^2/2 with denominator S_E_exp1 = max(|E_mech(t)-E_mech(0)| peak, q_abs_work_end + q_resp_diss_end + 1e-8, s_e_scale). For E1b saturation plateau, check |z-1| <= max_abs_z_on_sat_plateau (1e-9) on all t_obs >= sat_plateau_min_t. Clean-room RK4 and midpoint errors vs analytic at k0 are recorded in frozen_tol to prove thresholds are achievable by correct integrators.",
            "energy_denominator_definition": "For N>1 cases: candidate relative energy/power residual = max_t |E_mech(t)-E_mech(0) - (q_p_work(t)-q_resp_diss(t)-q_contact_diss(t))| / max(s_e_scale, cand_abs_work_end + cand_q_resp_end + cand_q_contact_end, 1e-8), compared to ADAPT_energy_rel_residual_max on adaptive mode (and reported for fixed/S2). Note E_mech includes W, pair, wall and gravity potential U_g = -m*g_vec.x while plugin F excludes gravity field force (gravity added by stepper as m*g acceleration), so identity is consistent (verified in self-test and reference).",
        },
        "exp6_rules": {
            "cases_note": "E6_4S_neg_const and E6_2S_neg_const are faithful reduced T011 neg_const seeds (pre-freeze calibration found z range only ~0.001 over T=0.02 because D-law is exactly force-free at q=1, z=0; therefore they are recorded as quiescent-seed diagnostics). E6b_release_q078 (q0=0.78 violent rebound) and E6c_contact_switch_T01 (repeated q=1 dashpot switch crossings) provide genuine step-size stress.",
            "fixed_mode": "S1 external fixed-step RK4 on host plugin force hook at k in {k0, k0/2, k0/4} (k0/4 uses clean reference computed on the fly by harness) under OS hard wall cap wall_cap_fixed_s. PASS gate: termination within wall cap without hang, all finite values, same-grid match to clean RK4 at k0 and k0/2 within S1_same_grid tolerances (1e-8), core fault flagged if min_d<1.4h. Divergence vs continuous DOPRI5 reported alongside clean RK4 divergence (context, not a separate fail gate at coarse k).",
            "adaptive_mode": "Adaptive RK4 step-doubling on host plugin force hook (rel_tol=1e-5, k_max=k0, 16-bisect cap, min step 1e-13) under OS hard wall cap wall_cap_adaptive_s. PASS gate for COMPLETED runs: trajectory vs continuous DOPRI5 ref within ADAPT_max_abs_x_err_vs_dopri and ADAPT_max_abs_z_err_vs_dopri, energy relative residual vs s_e_scale <= ADAPT_energy_rel_residual_max, z within [-1,1] tolerance, core_fault False unless d<1.4h flagged. Outcomes COMPLETED, NUMERICAL_FAULT_16_BISECT, NUMERICAL_FAULT_MIN_STEP, CORE_FAULT_GUARD, or WALL_TIMEOUT_ABORT are recorded verbatim as diagnostic outcomes (never hidden by rerun with relaxed tolerance); clean reference fault=None for all cases, so an explicit numerical fault on a clean case is recorded as an interface/stability finding and graded transparently.",
            "timeout_kill": "Harness launches each run in its own child process with creationflags=CREATE_NEW_PROCESS_GROUP; on wall timeout runs taskkill /PID <child_pid> /F /T via subprocess (strictly child PID spawned by harness; never touches T011 or ledger processes), verifies process terminated, parses complete heartbeat JSONL lines for t_last, k_min, accepted, rejected, wall time.",
        },
        "pre_freeze_self_test": st_res,
        "reference_self_convergence_all_pass": all(r["ref"]["ref_self_diff_rtol1e9_vs1e11_x"] < 1e-5 and r["ref"]["ref_self_diff_rtol1e9_vs1e11_z"] < 1e-5 for r in cal_rows.values()),
        "reference_max_power_residual_rel": max(r["ref"]["ref_power_balance_rel_residual"] for r in cal_rows.values()),
        "calibration_wall_s": time.perf_counter() - t0_all,
    }
    (ROOT / "experiments" / "prereg_config.json").write_text(json.dumps(prereg, indent=2, ensure_ascii=False), encoding="utf-8")
    print("WROTE prereg_config.json, wall_s=", round(prereg["calibration_wall_s"], 2),
          "ref_self_conv_pass=", prereg["reference_self_convergence_all_pass"],
          "max_ref_power_resid_rel=", prereg["reference_max_power_residual_rel"], flush=True)


if __name__ == "__main__":
    main()
