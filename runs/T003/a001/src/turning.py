"""T003 turning-point extraction and sequence classification."""
import numpy as np

import common

DEAD = 1e-12


def old_grid_turns(rows):
    qs = [r["q"] for r in rows]
    out = []
    for i in range(1, len(rows) - 1):
        kind = None
        if qs[i] <= qs[i - 1] and qs[i] <= qs[i + 1] and qs[i] < 0.999:
            kind = "inner"
        elif qs[i] >= qs[i - 1] and qs[i] >= qs[i + 1] and qs[i] > 1.0:
            kind = "outer"
        if kind is not None:
            r = rows[i]
            out.append({"kind": kind, "source": "grid", "step_before": r["step"], "step_after": r["step"],
                        "t": r["t"], "q": r["q"], "d": r["d"], "E_turn": r["E"], "KE": r["KE"],
                        "E_minus_E0": r["E_minus_E0"], "sfrac": 0.0})
    return out


def hermite_turns(rows, p, s, E0, b_list, z=None):
    if z is None:
        z = np.zeros(2)
    b = np.array(b_list, dtype=float)
    n = len(rows)
    x_i = np.array([[r["xi_x"], r["xi_y"], r["xi_z"]] for r in rows], dtype=float)
    x_j = np.array([[r["xj_x"], r["xj_y"], r["xj_z"]] for r in rows], dtype=float)
    v_i = np.array([[r["vi_x"], r["vi_y"], r["vi_z"]] for r in rows], dtype=float)
    v_j = np.array([[r["vj_x"], r["vj_y"], r["vj_z"]] for r in rows], dtype=float)
    d = np.array([r["d"] for r in rows], dtype=float)
    q = np.array([r["q"] for r in rows], dtype=float)
    t = np.array([r["t"] for r in rows], dtype=float)
    dx = x_j - x_i
    dv = v_j - v_i
    rdot_v = np.einsum("ij,ij->i", dx, dv)
    rdot = rdot_v / d
    dt = rows[1]["t"] - rows[0]["t"]

    def pot(ds):
        dxv = np.array([float(ds), 0.0, 0.0], dtype=float)
        return float(common.substrates.potential(common.LAW, dxv, z, b, p))

    out = []
    zero_steps = set()
    for k in range(1, n):
        if rdot[k] == 0.0:
            zero_steps.add(k)
            u = pot(d[k])
            out.append({"kind": "inner" if q[k] < 1.0 else ("outer" if q[k] > 1.0 else "boundary"),
                        "source": "exact_zero", "step_before": rows[k]["step"], "step_after": rows[k]["step"],
                        "t": float(t[k]), "q": float(q[k]), "d": float(d[k]), "E_turn": u, "KE": 0.0,
                        "E_minus_E0": u - E0, "sfrac": 0.0})
    for k in range(0, n - 1):
        if k in zero_steps or (k + 1) in zero_steps:
            continue
        r0 = rdot[k]
        r1 = rdot[k + 1]
        if r0 == 0.0 or r1 == 0.0:
            continue
        if (r0 > 0.0) == (r1 > 0.0):
            continue
        sfrac = r0 / (r0 - r1)
        tstar = t[k] + sfrac * dt
        s2 = sfrac * sfrac
        s3 = s2 * sfrac
        h00 = 2.0 * s3 - 3.0 * s2 + 1.0
        h10 = s3 - 2.0 * s2 + sfrac
        h01 = -2.0 * s3 + 3.0 * s2
        h11 = s3 - s2
        dstar = h00 * d[k] + h10 * dt * r0 + h01 * d[k + 1] + h11 * dt * r1
        qstar = dstar / s
        u = pot(dstar)
        out.append({"kind": "inner" if qstar < 1.0 else ("outer" if qstar > 1.0 else "boundary"),
                    "source": "bracket", "step_before": rows[k]["step"], "step_after": rows[k + 1]["step"],
                    "t": float(tstar), "q": float(qstar), "d": float(dstar), "E_turn": u, "KE": 0.0,
                    "E_minus_E0": u - E0, "sfrac": float(sfrac)})
    out.sort(key=lambda r: r["t"])
    return out


def analyze_sequence(points, dead=DEAD):
    m = len(points)
    vals = [p["E_minus_E0"] for p in points]
    diffs = []
    trends = []
    for j in range(1, m):
        diff = vals[j] - vals[j - 1]
        diffs.append(diff)
        if diff > dead:
            trends.append("rising")
        elif diff < -dead:
            trends.append("falling")
        else:
            trends.append("flat")
    first7 = vals[:7]
    first7_trends = trends[:6] if len(trends) >= 6 else trends
    first7_all_rising = (len(first7) == 7 and len(first7_trends) == 6
                         and all(x == "rising" for x in first7_trends))
    first_fall_after_7 = None
    for j in range(7, m):
        diff = vals[j] - vals[j - 1]
        if diff < -dead:
            first_fall_after_7 = {"index": j + 1, "value": vals[j], "diff": diff,
                                  "t": points[j]["t"], "q": points[j]["q"]}
            break
    best = {"len": 0, "start_index": None, "end_index": None}
    i = 1
    while i < m:
        if vals[i] - vals[i - 1] > dead:
            j = i
            while j + 1 < m and vals[j + 1] - vals[j] > dead:
                j += 1
            run_len = j - i + 1
            if run_len > best["len"]:
                best = {"len": run_len, "start_index": i, "end_index": j + 1}
            i = j + 1
        else:
            i += 1
    below7 = None
    if m >= 8:
        for j in range(7, m):
            if vals[j] < vals[6] - dead:
                below7 = {"index": j + 1, "value": vals[j], "diff_vs_7": vals[j] - vals[6]}
                break
    return {"n_points": m, "first_seven": first7, "first_seven_diffs": diffs[:6],
            "first_seven_trends": first7_trends, "first_seven_all_rising": first7_all_rising,
            "first_clear_fall_after_7": first_fall_after_7, "longest_rising_run": best,
            "last": {"index": m, "t": points[-1]["t"] if m else None,
                     "value": vals[-1] if m else None},
            "fell_below_seventh": below7 is not None, "first_below_seventh": below7,
            "has_clear_fall_in_window": any(x == "falling" for x in trends)}
