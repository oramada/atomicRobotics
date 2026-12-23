"""T003 shared dynamics and parsing helpers. Read-only on all prior files."""
import csv
import hashlib
import json
import math
import os
import sys

import numpy as np

LAW = "dilation"
HERE = os.path.dirname(os.path.abspath(__file__))
ATTEMPT = os.path.abspath(os.path.join(HERE, ".."))
ROOT = os.path.abspath(os.path.join(ATTEMPT, "..", "..", ".."))
KIT = os.path.join(ROOT, "Atomic_Robot_Execution_Kit", "Atomic_Robot_Execution_Kit")
T002 = os.path.join(ROOT, "runs", "T002", "a003")
DATA = os.path.join(ATTEMPT, "data")
PARAMS = os.path.join(ATTEMPT, "params", "t003_params.json")
sys.path.insert(0, KIT)
import atomlab.substrates as substrates

COLUMNS = [
    "step", "t", "dt",
    "xi_x", "xi_y", "xi_z", "xj_x", "xj_y", "xj_z",
    "vi_x", "vi_y", "vi_z", "vj_x", "vj_y", "vj_z",
    "d", "q",
    "Fi_x", "Fi_y", "Fi_z", "Fj_x", "Fj_y", "Fj_z",
    "KE", "PE", "PE_swapped", "E", "E_minus_E0",
    "P_x", "P_y", "P_z", "COM_x", "COM_y", "COM_z",
]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def load_physics():
    protocol = load_json(os.path.join(KIT, "protocol.json"))
    p = protocol["physics"]
    s = 2.0 * p["h"]
    vol = 4.0 * math.pi * p["h"] ** 3 / 3.0
    m = p["rho"] * vol
    return p, m, s


def parse_old_number(text):
    s = text.strip()
    if s.startswith("np.float64(") and s.endswith(")"):
        s = s[len("np.float64("):-1]
    if not s:
        raise ValueError("empty numeric field")
    allowed = set("0123456789+-.eE")
    if any(c not in allowed for c in s):
        raise ValueError("non-numeric token: %r" % text[:80])
    return float(s)


def parse_old_int(text):
    s = text.strip()
    if not s or any(c not in "0123456789" for c in s):
        raise ValueError("non-integer step token: %r" % text[:80])
    return int(s)


def read_old_rows(path):
    rows = []
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for raw in reader:
            row = {}
            for k, v in raw.items():
                if k == "step":
                    row[k] = parse_old_int(v)
                else:
                    row[k] = parse_old_number(v)
            rows.append(row)
    return rows


def read_new_rows(path):
    rows = []
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for raw in reader:
            row = {}
            for k, v in raw.items():
                row[k] = int(v) if k == "step" else float(v)
            rows.append(row)
    return rows


def write_rows(path, rows):
    with open(path, "w", newline="", encoding="ascii") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        for row in rows:
            out = {}
            for k in COLUMNS:
                if k == "step":
                    out[k] = int(row[k])
                else:
                    out[k] = repr(float(row[k]))
            w.writerow(out)


def pair_terms(x, b, z, p):
    dx = x[1] - x[0]
    ci = substrates.conservative(LAW, dx, z, b, p)
    cj = substrates.conservative(LAW, -dx, z, b[::-1], p)
    fi = np.asarray(ci["force_i"], dtype=float)
    fj = np.asarray(cj["force_i"], dtype=float)
    ui = float(ci["energy"])
    uj = float(cj["energy"])
    return fi, fj, ui, uj


def run_traj(dt, nsteps, p, m, s, q0=1.1, b_list=(1.0, 1.0)):
    b = np.array(b_list, dtype=float)
    z = np.array([0.0, 0.0])
    d0 = q0 * s
    x = np.array([[-0.5 * d0, 0.0, 0.0], [0.5 * d0, 0.0, 0.0]], dtype=float)
    v = np.zeros((2, 3), dtype=float)
    fi, fj, ui, uj = pair_terms(x, b, z, p)
    f = np.vstack([fi, fj])
    e0 = float(ui)
    rows = []
    anomaly = None
    t = 0.0
    for step in range(0, nsteps + 1):
        if step > 0:
            v_half = v + 0.5 * dt * (f / m)
            x_new = x + dt * v_half
            if not np.all(np.isfinite(x_new)) or not np.all(np.isfinite(v_half)):
                anomaly = dict(step=step, t=float(step * dt), reason="nonfinite position or half velocity")
                break
            if x_new[1, 0] <= x_new[0, 0]:
                anomaly = dict(step=step, t=float(step * dt), reason="particle order lost",
                               x_i_x=float(x_new[0, 0]), x_j_x=float(x_new[1, 0]))
                break
            d_new = float(np.linalg.norm(x_new[1] - x_new[0]))
            if d_new < 1.4 * p["h"]:
                anomaly = dict(step=step, t=float(step * dt), reason="core separation below 1.4h", d=d_new)
                break
            if d_new / s > 1.2:
                anomaly = dict(step=step, t=float(step * dt), reason="q above 1.2", d=d_new, q=d_new / s)
                break
            fi_new, fj_new, ui_new, uj_new = pair_terms(x_new, b, z, p)
            f_new = np.vstack([fi_new, fj_new])
            v_new = v_half + 0.5 * dt * (f_new / m)
            if not (np.all(np.isfinite(v_new)) and np.all(np.isfinite(f_new))
                    and math.isfinite(ui_new) and math.isfinite(uj_new)):
                anomaly = dict(step=step, t=float(step * dt), reason="nonfinite velocity, force or energy")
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
        rows.append({
            "step": step, "t": float(t), "dt": float(dt),
            "xi_x": float(x[0, 0]), "xi_y": float(x[0, 1]), "xi_z": float(x[0, 2]),
            "xj_x": float(x[1, 0]), "xj_y": float(x[1, 1]), "xj_z": float(x[1, 2]),
            "vi_x": float(v[0, 0]), "vi_y": float(v[0, 1]), "vi_z": float(v[0, 2]),
            "vj_x": float(v[1, 0]), "vj_y": float(v[1, 1]), "vj_z": float(v[1, 2]),
            "d": d, "q": q,
            "Fi_x": float(f[0, 0]), "Fi_y": float(f[0, 1]), "Fi_z": float(f[0, 2]),
            "Fj_x": float(f[1, 0]), "Fj_y": float(f[1, 1]), "Fj_z": float(f[1, 2]),
            "KE": ke, "PE": pe, "PE_swapped": float(uj),
            "E": e, "E_minus_E0": e - e0,
            "P_x": float(pvec[0]), "P_y": float(pvec[1]), "P_z": float(pvec[2]),
            "COM_x": float(com[0]), "COM_y": float(com[1]), "COM_z": float(com[2]),
        })
    return rows, anomaly, e0
