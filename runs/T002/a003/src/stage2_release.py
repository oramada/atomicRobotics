"""T002 Stage 2: conservative two-point release with author substrates.conservative only.

Diagnostic only. Fixed z=0, no damping/drive/external force, no contact kernel, no state update.
"""
import csv
import hashlib
import inspect
import json
import math
import os
import platform
import sys
import traceback

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ATTEMPT = os.path.abspath(os.path.join(HERE, ".."))
ROOT = os.path.abspath(os.path.join(ATTEMPT, "..", "..", ".."))
KIT = os.path.join(ROOT, "Atomic_Robot_Execution_Kit", "Atomic_Robot_Execution_Kit")
DATA = os.path.join(ATTEMPT, "data")
LOGS = os.path.join(ATTEMPT, "logs")
sys.path.insert(0, KIT)
import atomlab.substrates as substrates

LAW = "dilation"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pair_terms(x, b, z, p):
    dx = x[1] - x[0]
    ci = substrates.conservative(LAW, dx, z, b, p)
    cj = substrates.conservative(LAW, -dx, z, b[::-1], p)
    fi = np.asarray(ci["force_i"], dtype=float)
    fj = np.asarray(cj["force_i"], dtype=float)
    ui = float(ci["energy"])
    uj = float(cj["energy"])
    return fi, fj, ui, uj


def run_traj(case, spec, dt, nsteps, p, m, s):
    q0 = spec["q0"]
    b = np.array(spec["b"], dtype=float)
    z = np.array([0.0, 0.0])
    d0 = q0 * s
    x = np.array([[-0.5 * d0, 0.0, 0.0], [0.5 * d0, 0.0, 0.0]], dtype=float)
    v = np.zeros((2, 3), dtype=float)
    fi, fj, ui, uj = pair_terms(x, b, z, p)
    f = np.vstack([fi, fj])
    e0 = float(ui)
    rows = []
    state = dict(
        max_abs_energy_drift=0.0,
        max_signed_energy_dev=-float("inf"),
        max_positive_energy_dev=0.0,
        max_momentum_drift=0.0,
        max_com_drift=0.0,
        min_q=float("inf"),
        max_q=-float("inf"),
        max_energy_call_asymmetry=0.0,
        max_force_pair_sum_norm=0.0,
        first_cross_step=None,
        first_cross_t_before=None,
        first_cross_t_after=None,
        first_cross_q_before=None,
        first_cross_q_after=None,
        downward_cross_count=0,
        upward_cross_count=0,
        anomaly=False,
        anomaly_step=None,
        anomaly_time=None,
        anomaly_reason="",
        steps_completed=0,
    )
    prev_q = None
    prev_t = None
    anomaly = False
    t = 0.0
    for step in range(0, nsteps + 1):
        if step > 0:
            v_half = v + 0.5 * dt * (f / m)
            x_new = x + dt * v_half
            if not np.all(np.isfinite(x_new)) or not np.all(np.isfinite(v_half)):
                state["anomaly"] = True
                state["anomaly_step"] = step
                state["anomaly_time"] = repr(step * dt)
                state["anomaly_reason"] = "nonfinite position or half velocity"
                anomaly = True
                break
            d_new = float(np.linalg.norm(x_new[1] - x_new[0]))
            if d_new < 1.4 * p["h"]:
                state["anomaly"] = True
                state["anomaly_step"] = step
                state["anomaly_time"] = repr(step * dt)
                state["anomaly_reason"] = "core separation below 1.4h: d=" + repr(d_new)
                anomaly = True
                break
            fi_new, fj_new, ui_new, uj_new = pair_terms(x_new, b, z, p)
            f_new = np.vstack([fi_new, fj_new])
            v_new = v_half + 0.5 * dt * (f_new / m)
            if not (np.all(np.isfinite(v_new)) and np.all(np.isfinite(f_new))
                    and math.isfinite(ui_new) and math.isfinite(uj_new)):
                state["anomaly"] = True
                state["anomaly_step"] = step
                state["anomaly_time"] = repr(step * dt)
                state["anomaly_reason"] = "nonfinite velocity, force or energy"
                anomaly = True
                break
            x, v, f = x_new, v_new, f_new
            ui, uj = ui_new, uj_new
            t = step * dt
        dx = x[1] - x[0]
        d = float(np.linalg.norm(dx))
        q = d / s
        ke = 0.5 * m * float(np.dot(v[0], v[0]) + np.dot(v[1], v[1]))
        pe = float(ui)
        e = ke + pe
        pvec = m * (v[0] + v[1])
        com = 0.5 * (x[0] + x[1])
        fsum = f[0] + f[1]
        state["max_energy_call_asymmetry"] = max(state["max_energy_call_asymmetry"], abs(ui - uj))
        state["max_force_pair_sum_norm"] = max(state["max_force_pair_sum_norm"], float(np.linalg.norm(fsum)))
        edev = e - e0
        state["max_abs_energy_drift"] = max(state["max_abs_energy_drift"], abs(edev))
        state["max_signed_energy_dev"] = max(state["max_signed_energy_dev"], edev)
        state["max_positive_energy_dev"] = max(state["max_positive_energy_dev"], max(0.0, edev))
        state["max_momentum_drift"] = max(state["max_momentum_drift"], float(np.linalg.norm(pvec)))
        state["max_com_drift"] = max(state["max_com_drift"], float(np.linalg.norm(com)))
        state["min_q"] = min(state["min_q"], q)
        state["max_q"] = max(state["max_q"], q)
        if step > 0:
            if prev_q is not None and prev_q >= 1.0 and q < 1.0:
                state["downward_cross_count"] += 1
                if state["first_cross_step"] is None:
                    state["first_cross_step"] = step
                    state["first_cross_t_before"] = prev_t
                    state["first_cross_t_after"] = t
                    state["first_cross_q_before"] = prev_q
                    state["first_cross_q_after"] = q
            if prev_q is not None and prev_q < 1.0 and q >= 1.0:
                state["upward_cross_count"] += 1
        rows.append(dict(
            step=step, t=repr(t), dt=repr(dt),
            xi_x=repr(x[0, 0]), xi_y=repr(x[0, 1]), xi_z=repr(x[0, 2]),
            xj_x=repr(x[1, 0]), xj_y=repr(x[1, 1]), xj_z=repr(x[1, 2]),
            vi_x=repr(v[0, 0]), vi_y=repr(v[0, 1]), vi_z=repr(v[0, 2]),
            vj_x=repr(v[1, 0]), vj_y=repr(v[1, 1]), vj_z=repr(v[1, 2]),
            d=repr(d), q=repr(q),
            Fi_x=repr(f[0, 0]), Fi_y=repr(f[0, 1]), Fi_z=repr(f[0, 2]),
            Fj_x=repr(f[1, 0]), Fj_y=repr(f[1, 1]), Fj_z=repr(f[1, 2]),
            KE=repr(ke), PE=repr(pe), PE_swapped=repr(float(uj)), E=repr(e), E_minus_E0=repr(edev),
            P_x=repr(pvec[0]), P_y=repr(pvec[1]), P_z=repr(pvec[2]),
            COM_x=repr(com[0]), COM_y=repr(com[1]), COM_z=repr(com[2]),
        ))
        state["steps_completed"] = step
        prev_q = q
        prev_t = t
    rel = None
    if case == "A" and abs(e0) > 0:
        rel = state["max_abs_energy_drift"] / abs(e0)
    state.update(
        case=case, q0=q0, b_i=float(b[0]), b_j=float(b[1]), dt=repr(dt), dt_tag=DT_TAG[dt],
        nsteps=nsteps, t_final=repr(t), E0=repr(e0), e0_abs=repr(abs(e0)),
        relative_energy_drift_A=repr(rel) if rel is not None else "",
    )
    return rows, state


DT_TAG = {0.01 / 32: "k", 0.01 / 64: "k2", 0.01 / 128: "k4"}


def main():
    os.makedirs(DATA, exist_ok=True)
    os.makedirs(LOGS, exist_ok=True)
    with open(os.path.join(KIT, "protocol.json"), encoding="utf-8") as fh:
        protocol = json.load(fh)
    p = protocol["physics"]
    with open(os.path.join(ATTEMPT, "params", "t002_params.json"), encoding="utf-8") as fh:
        params = json.load(fh)
    s = 2.0 * p["h"]
    vol = 4.0 * math.pi * p["h"] ** 3 / 3.0
    m = p["rho"] * vol

    metrics = []
    all_rows = {}
    for case in ["A", "B", "C"]:
        spec = params["stage2"]["scenarios"][case]
        for dt in params["stage2"]["dt"]:
            nsteps = int(round(params["stage2"]["final_time"] / dt))
            rows, state = run_traj(case, spec, float(dt), nsteps, p, m, s)
            tag = DT_TAG[float(dt)]
            path = os.path.join(DATA, "release_%s_%s.csv" % (case, tag))
            _write_csv(path, rows)
            state["csv"] = os.path.basename(path)
            state["n_steps_csv"] = len(rows)
            state["nsteps_requested"] = nsteps
            metrics.append(state)
            all_rows[(case, tag)] = rows
            print("done", case, tag, "rows", len(rows), "max_abs_E", state["max_abs_energy_drift"],
                  "min_q", state["min_q"], "max_q", state["max_q"],
                  "first_cross", state["first_cross_t_before"], state["first_cross_t_after"],
                  "anomaly", state["anomaly"], state["anomaly_reason"])

    # Step-size comparison for scenario A (and all cases with nonzero drift).
    ratios = {}
    for case in ["A", "B", "C"]:
        d = {m["dt_tag"]: m["max_abs_energy_drift"] for m in metrics if m["case"] == case}
        r = {}
        if d["k"] != 0 and d["k2"] != 0:
            r["r_k2_over_k"] = d["k2"] / d["k"]
        if d["k2"] != 0 and d["k4"] != 0:
            r["r_k4_over_k2"] = d["k4"] / d["k2"]
        ratios[case] = r

    summary = dict(
        task="T002", attempt="a003", stage="stage2",
        environment=dict(
            python=sys.version, executable=sys.executable,
            platform=platform.platform(), machine=platform.machine(),
            numpy=_version("numpy"), scipy=_version("scipy"),
        ),
        imports=dict(
            substrates=os.path.abspath(substrates.__file__),
            conservative=os.path.abspath(inspect.getsourcefile(substrates.conservative)),
        ),
        source_sha256=dict(
            substrates=sha256_file(os.path.join(KIT, "atomlab", "substrates.py")),
            protocol=sha256_file(os.path.join(KIT, "protocol.json")),
            params=sha256_file(os.path.join(ATTEMPT, "params", "t002_params.json")),
            pre_registration=sha256_file(os.path.join(ATTEMPT, "pre_registration.md")),
        ),
        physics=p, mass=m, volume=vol, s=s,
        dt_tags=DT_TAG, ratios=ratios,
        metrics=metrics,
        scope="conservative diagnostic only; fixed z=0; velocity Verlet; no damping, drive, contact or internal update; not formal solver acceptance",
    )
    with open(os.path.join(DATA, "release_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True)
        fh.write("\n")

    metric_keys = [
        "case", "q0", "b_i", "b_j", "dt_tag", "dt", "nsteps_requested", "n_steps_csv", "steps_completed",
        "t_final", "E0", "max_abs_energy_drift", "max_signed_energy_dev", "max_positive_energy_dev",
        "relative_energy_drift_A", "max_momentum_drift", "max_com_drift", "min_q", "max_q",
        "first_cross_step", "first_cross_t_before", "first_cross_t_after",
        "first_cross_q_before", "first_cross_q_after", "downward_cross_count", "upward_cross_count",
        "anomaly", "anomaly_step", "anomaly_time", "anomaly_reason",
        "max_energy_call_asymmetry", "max_force_pair_sum_norm", "csv",
    ]
    out_rows = []
    for mrow in metrics:
        out_rows.append({k: _fmt_metric(mrow.get(k)) for k in metric_keys})
    _write_csv(os.path.join(DATA, "release_metrics.csv"), out_rows)
    return 0


def _fmt_metric(v):
    if v is None:
        return ""
    if isinstance(v, float):
        return repr(v)
    return v


def _version(name):
    mod = __import__(name)
    return mod.__version__


def _write_csv(path, rows):
    if not rows:
        return
    keys = list(rows[0].keys())
    for r in rows[1:]:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception:
        tb = traceback.format_exc()
        print(tb, file=sys.stderr)
        with open(os.path.join(LOGS, "stage2_exception.txt"), "w", encoding="utf-8") as fh:
            fh.write(tb)
        sys.exit(2)
