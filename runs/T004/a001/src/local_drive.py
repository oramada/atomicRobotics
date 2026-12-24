"""T004 diagnostic local-drive integrator for fixed particle positions.

NOT a production solver: fixed x, v=0, spin=0; integrates z only with a
small projected RK4 using the author material.internal rate kernel.
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ATTEMPT = os.path.abspath(os.path.join(HERE, ".."))
ROOT = os.path.abspath(os.path.join(ATTEMPT, "..", "..", ".."))
KIT = os.path.join(ROOT, "Atomic_Robot_Execution_Kit", "Atomic_Robot_Execution_Kit")
if KIT not in sys.path:
    sys.path.insert(0, KIT)
from atomlab import material  # noqa: E402


def load_params(path):
    import json
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def c_matrix(n, base):
    c = np.zeros((n, 4), dtype=float)
    c[:, 0] = base["b"]
    c[:, 1] = base["chi"]
    c[:, 2] = base["eta"]
    c[:, 3] = base["kappa"]
    return c


def setup_case(name, cfg, params):
    """Return fixed x, c, z0, u, gamma for a pre-registered case."""
    n = 1 if cfg["kind"] == "single" else 2
    c = c_matrix(n, params["material_defaults"])
    if "kappa" in cfg:
        c[:, 3] = cfg["kappa"]
    if n == 1:
        x = np.zeros((1, 3), dtype=float)
    else:
        h = params["physics"]["h"]
        d = 2.0 * h * cfg["q"]
        nvec = np.asarray(params["geometry"]["direction"], dtype=float)
        x = np.vstack([np.zeros(3), d * nvec])
    z0 = np.asarray(cfg["z0"], dtype=float)
    return x, c, z0, float(cfg["u"]), float(params["material_defaults"]["gamma"])


def kernel(x, z, c, u, gamma, p):
    zero = np.zeros_like(x)
    return material.internal(x, zero, zero, z, c, u, gamma, p)


def clip_state(z):
    clipped = np.clip(z, -1.0, 1.0)
    return clipped, float(np.sum(np.abs(z - clipped)))


def rk4_step(x, z, c, u, gamma, p, dt):
    """One projected RK4 step for fixed positions. Returns z_new, clip info."""
    clip_total = 0.0
    clip_events = 0

    def rate(zz):
        nonlocal clip_total, clip_events
        zc, ca = clip_state(zz)
        if ca > 0.0:
            clip_events += 1
            clip_total += ca
        return np.asarray(kernel(x, zc, c, u, gamma, p)["rate"], dtype=float), zc

    k1, z1 = rate(z)
    k2, z2 = rate(z + 0.5 * dt * k1)
    k3, _ = rate(z + 0.5 * dt * k2)
    k4, _ = rate(z + dt * k3)
    z_raw = z + dt * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0
    z_new, ca = clip_state(z_raw)
    if ca > 0.0:
        clip_events += 1
        clip_total += ca
    return z_new, clip_events, clip_total


def node_record(x, z, c, u, gamma, p, t, step, dt, volume):
    out = kernel(x, z, c, u, gamma, p)
    rate = np.asarray(out["rate"], dtype=float)
    eta = c[:, 2]
    kappa = c[:, 3]
    w_site = float(volume * np.sum(kappa * z * z / 2.0))
    energy = float(out["energy"])
    pair_energy = energy - w_site
    power = float(sum(float(out["drive"][i]) * float(rate[i]) for i in range(len(z))))
    diss_mat = float(volume * np.sum(eta * rate * rate))
    loss_contact = float(out["loss"])
    row = {
        "step": step,
        "t": repr(float(t)),
        "z1": repr(float(z[0])),
        "dz1": repr(float(rate[0])),
        "z2": repr(float(z[1])) if len(z) > 1 else "",
        "dz2": repr(float(rate[1])) if len(z) > 1 else "",
        "energy": repr(energy),
        "W_site": repr(w_site),
        "U_pair": repr(pair_energy),
        "power_drive": repr(power),
        "diss_internal": repr(diss_mat),
        "loss_contact": repr(loss_contact),
        "clip_events": 0,
        "clip_total": repr(0.0),
    }
    return row


def run_case(name, cfg, params, dt, nsteps, volume):
    p = params["physics"]
    x, c, z, u, gamma = setup_case(name, cfg, params)
    rows = [node_record(x, z, c, u, gamma, p, 0.0, 0, dt, volume)]
    total_clip_events = 0
    total_clip = 0.0
    for step in range(1, nsteps + 1):
        z, ce, ca = rk4_step(x, z, c, u, gamma, p, dt)
        total_clip_events += ce
        total_clip += ca
        row = node_record(x, z, c, u, gamma, p, step * dt, step, dt, volume)
        row["clip_events"] = ce
        row["clip_total"] = repr(float(ca))
        rows.append(row)
    return rows, total_clip_events, total_clip


def as_arrays(rows):
    def col(key):
        return np.array([float(r[key]) for r in rows if r[key] != ""], dtype=float)
    out = {
        "t": col("t"),
        "z1": col("z1"),
        "dz1": col("dz1"),
        "energy": col("energy"),
        "W_site": col("W_site"),
        "U_pair": col("U_pair"),
        "power": col("power_drive"),
        "diss": col("diss_internal"),
        "loss": col("loss_contact"),
    }
    if rows[0]["z2"] != "":
        out["z2"] = col("z2")
        out["dz2"] = col("dz2")
    return out


def simpson(values, dt):
    n = len(values) - 1
    if n % 2 != 0:
        raise ValueError("Simpson requires an even number of intervals")
    return float(dt / 3.0 * (values[0] + values[-1]
                             + 4.0 * np.sum(values[1:-1:2])
                             + 2.0 * np.sum(values[2:-1:2])))


def analytic_trajectory(name, cfg, t):
    u = float(cfg["u"])
    z0 = float(cfg["z0"][0])
    if name == "S0":
        return np.zeros_like(t)
    if name == "Splus":
        return 1.0 - np.exp(-t)
    if name == "Sminus":
        return -(1.0 - np.exp(-t))
    if name == "S05":
        return 0.5 * (1.0 - np.exp(-t))
    if name == "Snearplus":
        return 1.0 - 0.01 * np.exp(-t)
    if name == "Snearminus":
        return -(1.0 - 0.01 * np.exp(-t))
    return None
