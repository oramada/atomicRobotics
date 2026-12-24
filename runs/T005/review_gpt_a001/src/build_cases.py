"""Deterministically generate the frozen T005 test matrix (stdlib only, no atomlab)."""
import json
import math
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]


def add(a, b):
    return [a[0] + b[0], a[1] + b[1], a[2] + b[2]]


def sub(a, b):
    return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]


def scale(s, a):
    return [s * a[0], s * a[1], s * a[2]]


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def norm(a):
    return math.sqrt(sum(x * x for x in a))


def unit(a):
    return scale(1.0 / norm(a), a)


def rot_matrix_from_quaternion(q):
    w, x, y, z = q
    n2 = w * w + x * x + y * y + z * z
    return [
        [(w * w + x * x - y * y - z * z) / n2, 2 * (x * y - w * z) / n2, 2 * (x * z + w * y) / n2],
        [2 * (x * y + w * z) / n2, (w * w - x * x + y * y - z * z) / n2, 2 * (y * z - w * x) / n2],
        [2 * (x * z - w * y) / n2, 2 * (y * z + w * x) / n2, (w * w - x * x - y * y + z * z) / n2],
    ]


def mat_vec(R, v):
    return [sum(R[i][j] * v[j] for j in range(3)) for i in range(3)]


def det3(R):
    return (
        R[0][0] * (R[1][1] * R[2][2] - R[1][2] * R[2][1])
        - R[0][1] * (R[1][0] * R[2][2] - R[1][2] * R[2][0])
        + R[0][2] * (R[1][0] * R[2][1] - R[1][1] * R[2][0])
    )


def build_material(p, b=(1.0, 1.0), z=(0.0, 0.0), chi=(1.0, 1.0), eta=(1.0, 1.0), kappa=(1.0, 1.0)):
    c = [[b[i], chi[i], eta[i], kappa[i]] for i in range(2)]
    return c, list(b), list(kappa)


def positions_from_q(p, q, n, center, z=(0.0, 0.0)):
    h = p["physics"]["h"]
    lam = p["physics"]["lambda"]
    r0 = h * math.exp(lam * z[0])
    r1 = h * math.exp(lam * z[1])
    s = r0 + r1
    d = q * s
    x0 = sub(center, scale(0.5 * d, n))
    x1 = add(center, scale(0.5 * d, n))
    return [x0, x1]


def make_state(p, q, n, v0, v1, spin0=(0.0, 0.0, 0.0), spin1=(0.0, 0.0, 0.0),
               z=(0.0, 0.0), b=(1.0, 1.0), u=0.0, center=None, explicit_x=None):
    if center is None:
        center = p["geometry"]["pair_center"]
    x = explicit_x if explicit_x is not None else positions_from_q(p, q, n, center, z)
    c, b_list, kappa_list = build_material(p, b=b, z=z)
    return {
        "x": [list(x[0]), list(x[1])],
        "v": [list(v0), list(v1)],
        "spin": [list(spin0), list(spin1)],
        "z": list(z),
        "b": b_list,
        "kappa": kappa_list,
        "c": c,
        "u": u,
        "gamma": 1.0,
    }


def main():
    params = json.loads((BASE / "params/t005_params.json").read_text(encoding="utf-8"))
    p = params["physics"]
    g = params["geometry"]
    n = g["normal_general"]
    t1 = g["tangent_1"]
    t2 = g["tangent_2"]
    nx = g["normal_x_axis"]
    center = g["pair_center"]

    cases = []

    def add_case(cid, category, st, tags, q_label=None, **extra):
        item = {
            "id": cid,
            "category": category,
            "q_label": q_label,
            "tags": list(tags),
            "expect_core_fault": bool(extra.pop("expect_core_fault", False)),
            "state": st,
        }
        item.update(extra)
        cases.append(item)

    zero3 = (0.0, 0.0, 0.0)
    # A. Static contact (v=0, spin=0)
    add_case("S_rest_q090", "static_contact", make_state(params, 0.9, n, zero3, zero3),
             ["loss_zero", "dissip_zero", "torque_zero"], 0.9)
    add_case("S_rest_q097", "static_contact", make_state(params, 0.97, n, zero3, zero3, b=(0.6, 0.9)),
             ["loss_zero", "dissip_zero", "torque_zero"], 0.97)

    # B. Normal approach
    add_case("N_app_sym_q090", "normal_approach",
             make_state(params, 0.9, n, scale(0.4, n), scale(-0.4, n)),
             ["approach_active", "normal_only"], 0.9)
    add_case("N_app_asym_q085", "normal_approach",
             make_state(params, 0.85, n, scale(0.1, n), scale(-0.5, n)),
             ["approach_active", "normal_only"], 0.85)
    add_case("N_app_offcenter_z", "normal_approach",
             make_state(params, 0.88, n, scale(0.3, n), scale(-0.2, n), z=(0.25, -0.1), b=(0.7, 0.4)),
             ["approach_active", "normal_only"], 0.88)

    # C. Normal separation
    add_case("N_sep_q090", "normal_separation",
             make_state(params, 0.9, n, scale(-0.3, n), scale(0.5, n)),
             ["separation_zero_dissip"], 0.9)
    add_case("N_sep_q085", "normal_separation",
             make_state(params, 0.85, n, scale(-0.6, n), scale(0.2, n)),
             ["separation_zero_dissip"], 0.85)

    # D. Pure tangential slip (wn = 0 by construction)
    add_case("T_pure_t1", "pure_tangential",
             make_state(params, 0.92, n, zero3, scale(0.5, t1)),
             ["tangential_only", "friction_positive_loss"], 0.92)
    add_case("T_pure_oblique", "pure_tangential",
             make_state(params, 0.88, n, add(scale(-0.2, t1), scale(0.1, t2)),
                        add(scale(0.4, t1), scale(-0.3, t2))),
             ["tangential_only", "friction_positive_loss"], 0.88)
    add_case("T_pure_qhigh", "pure_tangential",
             make_state(params, 0.99, n, scale(0.1, t2), add(scale(-0.2, t1), scale(0.3, t2))),
             ["tangential_only", "friction_positive_loss"], 0.99)

    # E. Spin-induced slip
    add_case("Spin_pure_i", "spin_slip",
             make_state(params, 0.9, n, zero3, zero3, spin0=(0.0, 0.0, 2.0)),
             ["spin_only", "friction_positive_loss"], 0.9)
    add_case("Spin_both_3d", "spin_slip",
             make_state(params, 0.93, n, zero3, zero3, spin0=(0.4, -0.2, 0.7), spin1=(-0.1, 0.5, -0.3)),
             ["spin_only", "friction_positive_loss"], 0.93)
    add_case("Spin_unequal_r", "spin_slip",
             make_state(params, 0.87, n, zero3, zero3, spin0=(0.2, 0.6, -0.4), spin1=(0.5, 0.1, 0.2),
                        z=(0.3, -0.2), b=(0.8, 0.5)),
             ["spin_only", "friction_positive_loss"], 0.87)

    # F. Combined translation and spin
    add_case("C_mix_1", "combined_motion",
             make_state(params, 0.88, n, (0.2, -0.3, 0.1), (-0.4, 0.1, 0.3),
                        spin0=(0.3, 0.4, -0.5), spin1=(-0.2, 0.6, 0.1)),
             ["mixed_active"], 0.88)
    add_case("C_mix_2_unequal_z_b_u", "combined_motion",
             make_state(params, 0.94, n, (-0.1, 0.5, 0.2), (0.3, -0.2, 0.4),
                        spin0=(0.7, -0.1, 0.2), spin1=(0.1, -0.3, -0.6),
                        z=(0.4, 0.15), b=(0.5, 0.9), u=0.4),
             ["mixed_active"], 0.94)
    add_case("C_mix_3_lowcomp", "combined_motion",
             make_state(params, 0.78, n, (0.15, 0.25, -0.1), (-0.35, 0.05, 0.2),
                        spin0=(-0.4, 0.3, 0.2), spin1=(0.2, -0.6, 0.4)),
             ["mixed_active"], 0.78)
    add_case("C_mix_1_u065", "combined_motion",
             make_state(params, 0.88, n, (0.2, -0.3, 0.1), (-0.4, 0.1, 0.3),
                        spin0=(0.3, 0.4, -0.5), spin1=(-0.2, 0.6, 0.1), u=0.65),
             ["mixed_active", "u_pair_compare"], 0.88, compare_to="C_mix_1")

    # G. Zero slip and regularized small slip
    Vc = (0.4, -0.2, 0.3)
    add_case("Z_common_translation", "zero_and_small_slip",
             make_state(params, 0.9, n, Vc, Vc),
             ["no_slip_despite_motion", "loss_zero"], 0.9)
    V = (0.2, -0.1, 0.15)
    Om = (0.3, 0.4, -0.2)
    x_rig = positions_from_q(params, 0.92, n, center, (0.0, 0.0))
    v_rig0 = add(V, cross(Om, sub(x_rig[0], center)))
    v_rig1 = add(V, cross(Om, sub(x_rig[1], center)))
    add_case("Z_rigid_body_rotation", "zero_and_small_slip",
             make_state(params, 0.92, n, v_rig0, v_rig1, spin0=Om, spin1=Om, explicit_x=x_rig),
             ["no_slip_despite_motion", "loss_zero"], 0.92)
    add_case("Z_spin_about_normal", "zero_and_small_slip",
             make_state(params, 0.9, n, zero3, zero3, spin0=scale(0.7, n), spin1=scale(0.7, n)),
             ["no_slip_despite_motion", "loss_zero"], 0.9)

    u_dir = add(scale(0.6, t1), scale(-0.8, t2))  # unit vector perpendicular to n
    sweep_lams = [0.0, 1e-5, 1e-3, 0.01, 0.1, 1.0]
    for idx, lam_v in enumerate(sweep_lams):
        add_case(f"Z_reg_{idx}", "zero_and_small_slip",
                 make_state(params, 0.9, n, zero3, scale(lam_v, u_dir)),
                 ["regularization_sweep"], 0.9, sweep_lam=lam_v, sweep_group="reg_tangent")

    # H. Contact boundary and non-contact
    # Approach plus tangential motion along general n.
    v_b0 = add(scale(0.2, n), scale(0.0, t1))
    v_b1 = add(scale(-0.3, n), scale(0.15, t1))
    add_case("B_below_one", "boundary_and_noncontact",
             make_state(params, 1.0 - 1e-6, n, v_b0, v_b1),
             ["boundary_below_active"], 1.0 - 1e-6)
    # Exact q=1 on x axis: x1-x0 = 0.05 and s = 2*0.025 = 0.05 exactly in float.
    x_exact1 = [[0.0, 0.0, 0.0], [2.0 * p["h"], 0.0, 0.0]]
    assert norm(sub(x_exact1[1], x_exact1[0])) / (2.0 * p["h"]) == 1.0
    add_case("B_exact_one", "boundary_and_noncontact",
             make_state(params, 1.0, nx, (0.2, 0.1, 0.0), (-0.3, -0.2, 0.1),
                        spin0=(0.1, 0.2, -0.3), spin1=(-0.2, 0.4, 0.1), explicit_x=x_exact1),
             ["at_q1_zero_dissip", "loss_zero"], 1.0)
    add_case("B_above_one_cohesive", "boundary_and_noncontact",
             make_state(params, 1.0 + 1e-6, n, v_b0, v_b1),
             ["above_q1_cohesive_no_dissip", "loss_zero", "dissip_zero"], 1.0 + 1e-6)
    add_case("B_mid_cohesive", "boundary_and_noncontact",
             make_state(params, 1.08, n, v_b0, v_b1),
             ["above_q1_cohesive_no_dissip", "loss_zero", "dissip_zero"], 1.08)
    add_case("B_q120_cutoff", "boundary_and_noncontact",
             make_state(params, 1.2, n, v_b0, v_b1),
             ["boundary_cutoff_no_dissip", "loss_zero", "dissip_zero"], 1.2)
    add_case("B_far_noncontact_q125", "boundary_and_noncontact",
             make_state(params, 1.25, n, v_b0, v_b1),
             ["far_noncontact", "loss_zero", "dissip_zero"], 1.25)
    add_case("B_far_noncontact_q130", "boundary_and_noncontact",
             make_state(params, 1.3, n, v_b0, v_b1),
             ["far_noncontact", "loss_zero", "dissip_zero"], 1.3)
    add_case("B_core_fault", "boundary_and_noncontact",
             make_state(params, 0.6, n, v_b0, v_b1),
             ["core_guard"], 0.6, expect_core_fault=True)

    # Symmetry specs over representative states.
    R = rot_matrix_from_quaternion(g["rotation_quaternion_wxyz"])
    assert abs(det3(R) - 1.0) < 1e-12
    sym_base_ids = ["C_mix_2_unequal_z_b_u", "Spin_both_3d", "T_pure_oblique"]
    sym_specs = []
    for bid in sym_base_ids:
        sym_specs.append({"id": "swap_" + bid, "kind": "label_swap", "base_case_id": bid})
        sym_specs.append({"id": "rot_" + bid, "kind": "rigid_rotation", "base_case_id": bid})
        sym_specs.append({"id": "boost_" + bid, "kind": "velocity_boost", "base_case_id": bid})

    meta = {
        "rotation_matrix": R,
        "rotation_origin": g["rotation_origin"],
        "velocity_boost": g["velocity_boost"],
        "torque_origins": g["torque_origins"],
        "sweep_case_ids": [f"Z_reg_{i}" for i in range(len(sweep_lams))],
        "sweep_lams": sweep_lams,
        "u_compare_pair": ["C_mix_1", "C_mix_1_u065"],
        "tangent_sweep_unit_dir": u_dir,
        "normal_general": n,
    }
    out = {"meta": meta, "cases": cases, "symmetry_specs": sym_specs}
    (BASE / "params/cases.json").write_text(json.dumps(out, indent=2) + "\n", encoding="ascii")
    print(f"wrote {len(cases)} states and {len(sym_specs)} symmetry specs")


if __name__ == "__main__":
    main()
