"""Shared center-geometry, shape and work metrics for T011 (N=4). Pure numpy."""
import sys
sys.dont_write_bytecode = True

import math
import numpy as np

PAIRS = [(i, j) for i in range(4) for j in range(i + 1, 4)]
PNAMES = ["01", "02", "03", "12", "13", "23"]


def kabsch_rms(A, B):
    """RMS per-particle distance after removing translation and best proper rotation.
    A, B have shape (4, 3). Reference B (centered)."""
    Ac = A - A.mean(axis=0, keepdims=True)
    Bc = B - B.mean(axis=0, keepdims=True)
    H = Ac.T @ Bc
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(U @ Vt)
    R = U @ np.diag([1.0, 1.0, d]) @ Vt
    diff = (Ac @ R) - Bc
    return float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))


def align_to_ref(A, B):
    Ac = A - A.mean(axis=0, keepdims=True)
    Bc = B - B.mean(axis=0, keepdims=True)
    H = Ac.T @ Bc
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(U @ Vt)
    R = U @ np.diag([1.0, 1.0, d]) @ Vt
    return Ac @ R, Bc


def geom_metrics(x, z, v=None, w=None, p=None, m=None, I=None):
    """x (n,4,3), z (n,4), v/w optional (n,4,3). Returns dict of 1-D arrays (n,)."""
    n = x.shape[0]
    edge = np.zeros((n, 6))
    for k, (i, j) in enumerate(PAIRS):
        edge[:, k] = np.linalg.norm(x[:, j, :] - x[:, i, :], axis=1)
    h = float(p["h"]) if p is not None else 0.025
    lam = float(p["lambda"]) if p is not None else 0.12
    r = h * np.exp(lam * z)
    out = {}
    for k, nm in enumerate(PNAMES):
        out["e" + nm] = edge[:, k]
        out["n" + nm] = edge[:, k] / edge.mean(axis=1)
    out["mean_edge"] = edge.mean(axis=1)
    out["e01_minus_e23"] = edge[:, 0] - edge[:, 5]
    out["edge_spread"] = edge.max(axis=1) - edge.min(axis=1)
    out["edge_rel_spread"] = out["edge_spread"] / out["mean_edge"]
    A_base = np.linalg.norm(np.cross(x[:, 2] - x[:, 1], x[:, 3] - x[:, 1]), axis=1) / 2.0
    V = np.einsum("ij,ij->i", x[:, 1] - x[:, 0],
                  np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0])) / 6.0
    out["V"] = V
    out["A_base"] = A_base
    out["H"] = 3.0 * V / A_base
    out["scale"] = out["mean_edge"] / out["mean_edge"][0]
    out["mean_z"] = z.mean(axis=1)
    out["mean_r_delta"] = (r - h).mean(axis=1)
    out["z_spread"] = z.max(axis=1) - z.min(axis=1)
    for i in range(4):
        out["z%d" % i] = z[:, i]
        out["r%d" % i] = r[:, i]
    q = np.zeros((n, 6))
    for k, (i, j) in enumerate(PAIRS):
        s_ij = r[:, i] + r[:, j]
        q[:, k] = edge[:, k] / s_ij
        out["q" + PNAMES[k]] = q[:, k]
    out["q_min"] = q.min(axis=1)
    out["q_max"] = q.max(axis=1)
    out["d_min"] = edge.min(axis=1)
    com = x.mean(axis=1)
    for a, nm in enumerate(("x", "y", "z")):
        out["com" + nm] = com[:, a]
    if v is not None and m is not None:
        P = m * v.sum(axis=1)
        out["Px"], out["Py"], out["Pz"] = P[:, 0], P[:, 1], P[:, 2]
        out["P_norm"] = np.linalg.norm(P, axis=1)
    if v is not None and w is not None and m is not None and I is not None:
        L = np.cross(x, m * v).sum(axis=1) + I * w.sum(axis=1)
        out["Lx"], out["Ly"], out["Lz"] = L[:, 0], L[:, 1], L[:, 2]
        out["L_norm"] = np.linalg.norm(L, axis=1)
    return out


def cumsum_at_nominal(sub_rows, keys, t_nom):
    """Cumulative step quantities at last substep with t_end <= t_nom + tol."""
    t_end = np.array([float(r["t_end"]) for r in sub_rows], float)
    out = {}
    for k in keys:
        vals = np.array([float(r[k]) for r in sub_rows], float)
        cs = np.cumsum(vals)
        out[k] = np.zeros(len(t_nom))
        j = 0
        for i, tn in enumerate(t_nom):
            while j < len(t_end) and t_end[j] <= tn + 1e-12:
                j += 1
            if j > 0:
                out[k][i] = cs[j - 1]
    return out
