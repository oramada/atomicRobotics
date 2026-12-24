"""Exact regular-tetrahedron geometries and proper symmetry rotation for T011 a007 R3."""
import math
import numpy as np


def build_R_sym(X0):
    """Proper rotation R (det=+1) taking vertex 0 direction to vertex 1 direction.
    X0 regular tetrahedron centered at C0. Maps X0[0] to X0[1] about C0."""
    X0 = np.asarray(X0, float).reshape(4, 3)
    C0 = X0.mean(axis=0)
    d = X0 - C0
    a3 = d[0] / np.linalg.norm(d[0])
    t1 = d[1] - np.dot(d[1], a3) * a3
    a1 = t1 / np.linalg.norm(t1)
    a2 = np.cross(a3, a1)
    b3 = d[1] / np.linalg.norm(d[1])
    s1 = d[2] - np.dot(d[2], b3) * b3
    b1 = s1 / np.linalg.norm(s1)
    b2 = np.cross(b3, b1)
    A = np.column_stack([a1, a2, a3])
    B = np.column_stack([b1, b2, b3])
    R = B @ A.T
    return R


def make_geometries(X0_list):
    X0 = np.asarray(X0_list, float).reshape(4, 3)
    C0 = X0.mean(axis=0)
    R = build_R_sym(X0)
    Xrot = C0 + (X0 - C0) @ R.T  # row i = C0 + R (X0[i] - C0)
    # Verify vertex 0 moved exactly to old vertex 1 position
    x0_moved_err = float(np.max(np.abs(Xrot[0] - X0[1])))
    # Verify set of rows equals set of X0 rows
    max_set_err = 0.0
    perm_map = []
    for i in range(4):
        errs = [float(np.linalg.norm(Xrot[i] - X0[j])) for j in range(4)]
        jbest = int(np.argmin(errs))
        max_set_err = max(max_set_err, errs[jbest])
        perm_map.append(jbest)
    # Label permutation (pure program relabelling check): positions permuted by swap(0,2)
    perm_idx = [2, 1, 0, 3]
    Xperm_pos = X0[perm_idx].copy()
    geoms = dict(
        X0=X0.tolist(),
        Xrot=Xrot.tolist(),
        Xperm_pos=Xperm_pos.tolist())
    meta = dict(R_sym=R.tolist(), det_R=float(np.linalg.det(R)),
                ortho_err=float(np.max(np.abs(R.T @ R - np.eye(3)))),
                x0_moved_to_x1_err=x0_moved_err, vertex_set_max_err=max_set_err,
                perm_map_rows_from_X0=perm_map,
                perm_label_indices=perm_idx,
                axis_u0=( (X0[0] - X0[[1, 2, 3]].mean(axis=0)) / np.linalg.norm(X0[0] - X0[[1, 2, 3]].mean(axis=0)) ).tolist())
    return geoms, meta


def material_rows(kind, MS, MD):
    if kind == "4S":
        return [list(MS) for _ in range(4)], "none"
    if kind == "4D":
        return [list(MD) for _ in range(4)], "none"
    if kind == "3S1D":
        return [list(MD)] + [list(MS) for _ in range(3)], "minority_D_at_p0"
    if kind == "1S3D":
        return [list(MS)] + [list(MD) for _ in range(3)], "minority_S_at_p0"
    if kind == "2S2D":
        return [list(MS), list(MS), list(MD), list(MD)], "S_p0p1_D_p2p3"
    raise ValueError("unknown comp kind " + kind)
