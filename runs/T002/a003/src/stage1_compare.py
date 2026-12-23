"""T002 Stage 1: run author atomlab dilation kernels and compare with T001 evidence.

Executed with the locked venv (numpy 2.3.5, scipy 1.17.0). Calls author functions directly.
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
T001 = os.path.join(ROOT, "runs", "T001", "a001")
DATA = os.path.join(ATTEMPT, "data")
LOGS = os.path.join(ATTEMPT, "logs")

sys.path.insert(0, KIT)
import atomlab
import atomlab.substrates as substrates
import atomlab.material as material

LAW = "dilation"
N_DIR = np.array([0.6, 0.8, 0.0], dtype=float)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def b1_exact(q, bi, bj, p):
    """Exact Appendix B.1 dilation values at z=0 (independent of atomlab)."""
    h = p["h"]
    s = 2.0 * h
    K = p["K"]
    G = p["Gamma"]
    delta = p["delta"]
    t = min(max((q - 1.0) / delta, 0.0), 1.0)
    B = (1.0 - t * t) ** 2
    Bp = -4.0 * t * (1.0 - t * t) / delta
    comp = max(1.0 / q - 1.0, 0.0)
    A = 0.5 * comp * comp
    Ap = -comp / (q * q)
    U = K * h ** 3 * A - G * h ** 2 * bi * bj * B
    dUdd = (K * h ** 3 * Ap - G * h ** 2 * bi * bj * Bp) / s
    return U, dUdd


def make_b(b_case):
    return np.array([1.0, 1.0]) if b_case == "b1_1" else np.array([0.0, 1.0])


def make_c(b_case, params):
    a = params["stage1"]["internal"]
    bi = 1.0 if b_case == "b1_1" else 0.0
    return np.array([
        [bi, a["chi"], a["eta"], a["kappa"]],
        [1.0, a["chi"], a["eta"], a["kappa"]],
    ], dtype=float)


def author_calls(d, b_case, params, p):
    bi, bj = make_b(b_case)
    b = np.array([bi, bj])
    z = np.array([0.0, 0.0])
    dx = d * N_DIR
    x = np.array([[0.0, 0.0, 0.0], dx], dtype=float)
    v = np.zeros((2, 3))
    spin = np.zeros((2, 3))
    c = make_c(b_case, params)
    u = params["stage1"]["internal"]["u"]
    gamma = params["stage1"]["internal"]["gamma"]
    U_pot = float(substrates.potential(LAW, dx, z, b, p))
    cons = substrates.conservative(LAW, dx, z, b, p)
    cons_sw = substrates.conservative(LAW, -dx, z, b[::-1], p)
    pot_sw = float(substrates.potential(LAW, -dx, z, b[::-1], p))
    internal = material.internal(x, v, spin, z, c, u, gamma, p)
    internal_sw = material.internal(x[::-1], v, spin, z, c[::-1], u, gamma, p)
    return dict(
        dx=dx, x=x, b=b, z=z, c=c,
        U_pot=U_pot, cons=cons, cons_sw=cons_sw, pot_sw=pot_sw,
        internal=internal, internal_sw=internal_sw,
    )


def vec(v):
    return [float(v[0]), float(v[1]), float(v[2])]


def vec2(v):
    return [float(v[0]), float(v[1])]


def norm(v):
    return float(np.linalg.norm(v))


def main():
    os.makedirs(DATA, exist_ok=True)
    os.makedirs(LOGS, exist_ok=True)
    with open(os.path.join(KIT, "protocol.json"), encoding="utf-8") as fh:
        protocol = json.load(fh)
    p = protocol["physics"]
    with open(os.path.join(ATTEMPT, "params", "t002_params.json"), encoding="utf-8") as fh:
        params = json.load(fh)

    ref_rows = list(csv.DictReader(open(os.path.join(T001, "data", "analytic_cases.csv"), newline="", encoding="utf-8")))
    t001_boundary = list(csv.DictReader(open(os.path.join(T001, "data", "boundary_samples.csv"), newline="", encoding="utf-8")))
    t001_boundary_map = {}
    for r in t001_boundary:
        t001_boundary_map[(r["b_case"], r["q0"], r["side"], r["offset_q"])] = r

    scalar_gate = params["stage1"]["scalar_gate"]
    norm_gate = params["stage1"]["pair_and_swap_norm_gate"]

    summary = dict(
        task="T002", attempt="a001", stage="stage1",
        environment=dict(
            python=sys.version, executable=sys.executable,
            platform=platform.platform(), machine=platform.machine(),
            numpy=numpy_version(), scipy=scipy_version(),
        ),
        imports=dict(
            atomlab=os.path.abspath(atomlab.__file__),
            substrates=os.path.abspath(substrates.__file__),
            material=os.path.abspath(material.__file__),
            potential=os.path.abspath(inspect.getsourcefile(substrates.potential)),
            conservative=os.path.abspath(inspect.getsourcefile(substrates.conservative)),
            internal=os.path.abspath(inspect.getsourcefile(material.internal)),
        ),
        source_sha256={},
        params_sha256=sha256_file(os.path.join(ATTEMPT, "params", "t002_params.json")),
        pre_registration_sha256=sha256_file(os.path.join(ATTEMPT, "pre_registration.md")),
        t001_reference_sha256=sha256_file(os.path.join(T001, "data", "analytic_cases.csv")),
        failures=[],
    )
    for rel in ["protocol/Atomic_Robot_Mechanism_Discovery.tex", "protocol.json", "requirements.txt",
                "atomlab/substrates.py", "atomlab/material.py"]:
        summary["source_sha256"][rel] = sha256_file(os.path.join(KIT, rel))

    scalar_rows = []
    norm_rows = []
    case_rows = []
    first_failure = None

    # ---- Scalar comparison and pair/swap norms over the 10 T001 cases ----
    for ref in ref_rows:
        b_case = ref["b_case"]
        q_target = float(ref["q_target"])
        d = float(ref["d"])
        res = author_calls(d, b_case, params, p)
        bi, bj = float(make_b(b_case)[0]), float(make_b(b_case)[1])
        q_actual = norm(res["dx"]) / (2.0 * p["h"])
        refs = {
            "U": float(ref["U"]),
            "Fi_x": float(ref["Fi_x"]), "Fi_y": float(ref["Fi_y"]), "Fi_z": float(ref["Fi_z"]),
            "Fj_x": float(ref["Fj_x"]), "Fj_y": float(ref["Fj_y"]), "Fj_z": float(ref["Fj_z"]),
        }
        fis = vec(res["cons"]["force_i"])
        fjs = vec(res["cons_sw"]["force_i"])
        fint = res["internal"]["force"]
        fi_int = vec(fint[0])
        fj_int = vec(fint[1])
        fi_sw_int = vec(res["internal_sw"]["force"][0])
        fj_sw_int = vec(res["internal_sw"]["force"][1])

        author_map = {
            "potential": {"U": res["U_pot"]},
            "conservative": {"U": float(res["cons"]["energy"]), "Fi_x": fis[0], "Fi_y": fis[1], "Fi_z": fis[2]},
            "conservative_swapped": {"U": float(res["cons_sw"]["energy"]),
                                      "Fj_x": fjs[0], "Fj_y": fjs[1], "Fj_z": fjs[2]},
            "internal": {"U": float(res["internal"]["energy"]),
                         "Fi_x": fi_int[0], "Fi_y": fi_int[1], "Fi_z": fi_int[2],
                         "Fj_x": fj_int[0], "Fj_y": fj_int[1], "Fj_z": fj_int[2]},
            "internal_swapped": {"U": float(res["internal_sw"]["energy"]),
                                 "Fj_x": fi_sw_int[0], "Fj_y": fi_sw_int[1], "Fj_z": fi_sw_int[2],
                                 "Fi_x": fj_sw_int[0], "Fi_y": fj_sw_int[1], "Fi_z": fj_sw_int[2]},
        }
        for source, vals in author_map.items():
            for qty, val in vals.items():
                rv = refs[qty]
                diff = abs(val - rv)
                tol = scalar_gate["abs_base"] + scalar_gate["rel_factor"] * abs(rv)
                passed = diff <= tol
                scalar_rows.append(dict(b_case=b_case, q_target=q_target, q_actual=repr(q_actual),
                                        quantity=qty, source=source, value=repr(val), reference=repr(rv),
                                        abs_diff=repr(diff), tolerance=repr(tol), passed=passed))
                if not passed and first_failure is None:
                    first_failure = dict(kind="scalar", b_case=b_case, q_target=q_target, source=source,
                                         quantity=qty, value=val, reference=rv, abs_diff=diff, tolerance=tol)

        # Pair sums and swap checks using actually returned vectors.
        pairs = {
            "substrates_pair_sum_norm": norm(np.array(fis) + np.array(fjs)),
            "internal_pair_sum_norm": norm(np.array(fi_int) + np.array(fj_int)),
            "substrates_swap_vs_neg_fi_norm": norm(np.array(fjs) + np.array(fis)),
            "internal_swap_vs_neg_fi_norm": norm(np.array(fi_sw_int) + np.array(fi_int)),
            "internal_swap_F0_vs_original_F1_norm": norm(np.array(fi_sw_int) - np.array(fj_int)),
            "internal_swap_F1_vs_original_F0_norm": norm(np.array(fj_sw_int) - np.array(fi_int)),
            "substrates_swap_vs_t001_fj_norm": norm(np.array(fjs) - np.array([refs["Fj_x"], refs["Fj_y"], refs["Fj_z"]])),
            "internal_F0_vs_t001_fi_norm": norm(np.array(fi_int) - np.array([refs["Fi_x"], refs["Fi_y"], refs["Fi_z"]])),
            "internal_F1_vs_t001_fj_norm": norm(np.array(fj_int) - np.array([refs["Fj_x"], refs["Fj_y"], refs["Fj_z"]])),
            "substrates_swap_energy_minus_orig_abs": abs(float(res["cons_sw"]["energy"]) - float(res["cons"]["energy"])),
            "internal_swap_energy_minus_orig_abs": abs(float(res["internal_sw"]["energy"]) - float(res["internal"]["energy"])),
        }
        passed_all = all(v <= (norm_gate if "norm" in k else 1e-12) for k, v in pairs.items())
        norm_rows.append(dict(b_case=b_case, q_target=q_target, q_actual=repr(q_actual),
                              **{k: repr(v) for k, v in pairs.items()}, passed=passed_all))
        if not passed_all and first_failure is None:
            bad = {k: v for k, v in pairs.items() if v > (norm_gate if "norm" in k else 1e-12)}
            first_failure = dict(kind="norm", b_case=b_case, q_target=q_target, bad=bad)

        case_rows.append(dict(
            b_case=b_case, q_target=q_target, q_actual=repr(q_actual), d=repr(d),
            b=repr(res["b"].tolist()), z=repr(res["z"].tolist()),
            U_potential=repr(res["U_pot"]),
            cons_energy=repr(float(res["cons"]["energy"])), cons_force_i=repr(fis),
            cons_swapped_energy=repr(float(res["cons_sw"]["energy"])), cons_swapped_force_i=repr(fjs),
            internal_energy=repr(float(res["internal"]["energy"])),
            internal_force=repr([fi_int, fj_int]),
            internal_rate=repr(vec2(res["internal"]["rate"])),
            internal_loss=repr(float(res["internal"]["loss"])),
            internal_power=repr(float(res["internal"]["power"])),
            internal_grad=repr(vec2(res["internal"]["grad"])),
            internal_drive=repr(vec2(res["internal"]["drive"])),
            internal_swapped_energy=repr(float(res["internal_sw"]["energy"])),
            internal_swapped_force_i=repr(fi_sw_int),
            internal_swapped_rate=repr(vec2(res["internal_sw"]["rate"])),
        ))

    # ---- Centered finite differences of author potential (non-boundary q only) ----
    fd_rows = []
    s = 2.0 * p["h"]
    ref_by_case_q = {}
    for ref in ref_rows:
        ref_by_case_q[(ref["b_case"], float(ref["q_target"]))] = ref
    for b_case in ["b1_1", "b0_1"]:
        bi, bj = float(make_b(b_case)[0]), float(make_b(b_case)[1])
        b = np.array([bi, bj])
        z = np.array([0.0, 0.0])
        for q_target in params["stage1"]["fd_q"]:
            ref = ref_by_case_q[(b_case, q_target)]
            d = float(ref["d"])
            base_x = np.array([[0.0, 0.0, 0.0], d * N_DIR], dtype=float)
            base = author_calls(d, b_case, params, p)
            fi = vec(base["cons"]["force_i"])
            fj = vec(base["cons_sw"]["force_i"])
            for step_factor in params["stage1"]["fd_step_factors"]:
                eps = step_factor * s
                step_tag = "s1em05" if step_factor == 1e-5 else "s1em06"
                for particle in ["i", "j"]:
                    pidx = 0 if particle == "i" else 1
                    for comp in range(3):
                        e = np.zeros(3)
                        e[comp] = 1.0
                        xp = base_x.copy()
                        xm = base_x.copy()
                        xp[pidx] += eps * e
                        xm[pidx] -= eps * e
                        dxp = xp[1] - xp[0]
                        dxm = xm[1] - xm[0]
                        Up = float(substrates.potential(LAW, dxp, z, b, p))
                        Um = float(substrates.potential(LAW, dxm, z, b, p))
                        numeric = -(Up - Um) / (2.0 * eps)
                        analytic = fi[comp] if particle == "i" else fj[comp]
                        ref_comp = float(ref["Fi_" + "xyz"[comp]]) if particle == "i" else float(ref["Fj_" + "xyz"[comp]])
                        tol = params["stage1"]["fd_abs_base"] + params["stage1"]["fd_abs_slope"] * abs(analytic)
                        diff = abs(numeric - analytic)
                        passed = diff <= tol
                        fd_rows.append(dict(
                            b_case=b_case, q_target=q_target, q_actual=ref["q_actual"],
                            step_tag=step_tag, eps_d=repr(eps), particle=particle,
                            component="xyz"[comp], numeric=repr(numeric),
                            analytic_author=repr(analytic), reference_t001=repr(ref_comp),
                            diff_author=repr(diff), diff_reference=repr(abs(numeric - ref_comp)),
                            tolerance=repr(tol), passed=passed,
                        ))
                        if not passed and first_failure is None:
                            first_failure = dict(kind="fd", b_case=b_case, q_target=q_target,
                                                 step_tag=step_tag, particle=particle, component="xyz"[comp],
                                                 numeric=numeric, analytic=analytic, diff=diff, tolerance=tol)

    # ---- Boundary one-sided checks using author potential/conservative ----
    b_rows = []
    boundary_ok = True
    for b_case in ["b1_1", "b0_1"]:
        bi, bj = float(make_b(b_case)[0]), float(make_b(b_case)[1])
        b = np.array([bi, bj])
        z = np.array([0.0, 0.0])
        for q0 in params["stage1"]["boundary_q"]:
            d0 = q0 * s
            U0_exact, F0_exact = b1_exact(q0, bi, bj, p)
            U0_author = float(substrates.potential(LAW, d0 * N_DIR, z, b, p))
            cons0 = substrates.conservative(LAW, d0 * N_DIR, z, b, p)
            F0_author = float(np.dot(cons0["force_i"], N_DIR))
            lim_ok = (abs(U0_author - U0_exact) <= 1e-12 and abs(F0_author - F0_exact) <= 1e-12)
            if not lim_ok and first_failure is None:
                first_failure = dict(kind="boundary_q0", b_case=b_case, q0=q0,
                                     U_author=U0_author, U_exact=U0_exact,
                                     F_author=F0_author, F_exact=F0_exact)
            for side in ["left", "right"]:
                for off in params["stage1"]["boundary_offsets"]:
                    qs = q0 - off if side == "left" else q0 + off
                    ds = qs * s
                    dxs = ds * N_DIR
                    Us = float(substrates.potential(LAW, dxs, z, b, p))
                    conss = substrates.conservative(LAW, dxs, z, b, p)
                    Fs = float(np.dot(conss["force_i"], N_DIR))
                    Us_exact, Fs_exact = b1_exact(qs, bi, bj, p)
                    secant = (Us - U0_author) / (ds - d0)
                    sec_diff = secant - F0_exact
                    key = (b_case, str(q0), side, off)
                    t001row = t001_boundary_map.get((b_case, format(q0, ".1f") if q0 != 1.0 else "1.0", side, _fmt_off(off)))
                    row = dict(
                        b_case=b_case, q0=str(q0), side=side, offset_q=_fmt_off(off),
                        q_sample=repr(qs), d_sample=repr(ds),
                        U_author=repr(Us), U_b1=repr(Us_exact),
                        U_diff_b1=repr(abs(Us - Us_exact)),
                        radial_force_author=repr(Fs), radial_force_b1=repr(Fs_exact),
                        radial_diff_b1=repr(abs(Fs - Fs_exact)),
                        U_limit_side=repr(U0_exact), slope_limit_side=repr(F0_exact),
                        secant_slope=repr(secant), secant_minus_slope_limit=repr(sec_diff),
                        t001_U=repr(float(t001row["U_sample"])) if t001row else "",
                        t001_radial=repr(float(t001row["radial_force_sample"])) if t001row else "",
                        diff_vs_t001_U=repr(abs(Us - float(t001row["U_sample"]))) if t001row else "",
                        diff_vs_t001_radial=repr(abs(Fs - float(t001row["radial_force_sample"]))) if t001row else "",
                    )
                    b_rows.append(row)
                    gate_val = 1e-12 if off == 1e-2 else None
                    if off == 1e-7 and abs(sec_diff) > 1e-6:
                        boundary_ok = False
                        if first_failure is None:
                            first_failure = dict(kind="boundary_secant", b_case=b_case, q0=q0,
                                                 side=side, offset_q=off, secant=secant,
                                                 slope_limit=F0_exact, diff=sec_diff)
            # per-side finest secant gate for all offsets at 1e-7
            for side in ["left", "right"]:
                sub = [r for r in b_rows if r["b_case"] == b_case and r["q0"] == str(q0) and r["side"] == side and r["offset_q"] == "1e-07"]
                if sub and abs(float(sub[0]["secant_minus_slope_limit"])) > 1e-6:
                    boundary_ok = False
    boundary_limits_pass = all(
        abs(float(r["U_author"]) - float(r["U_b1"])) <= 1e-12 + 1e-9 * abs(float(r["U_b1"]))
        and abs(float(r["radial_force_author"]) - float(r["radial_force_b1"])) <= 1e-12 + 1e-9 * abs(float(r["radial_force_b1"]))
        for r in b_rows
    )
    # q0 limit check across both b cases at both boundaries
    for b_case in ["b1_1", "b0_1"]:
        bi, bj = float(make_b(b_case)[0]), float(make_b(b_case)[1])
        b = np.array([bi, bj]); z = np.array([0.0, 0.0])
        for q0 in params["stage1"]["boundary_q"]:
            U0e, F0e = b1_exact(q0, bi, bj, p)
            U0a = float(substrates.potential(LAW, q0 * s * N_DIR, z, b, p))
            F0a = float(np.dot(substrates.conservative(LAW, q0 * s * N_DIR, z, b, p)["force_i"], N_DIR))
            if abs(U0a - U0e) > 1e-12 or abs(F0a - F0e) > 1e-12:
                boundary_limits_pass = False
                if first_failure is None:
                    first_failure = dict(kind="boundary_q0", b_case=b_case, q0=q0, U_author=U0a,
                                         U_exact=U0e, F_author=F0a, F_exact=F0e)

    # Write CSVs
    _write_csv(os.path.join(DATA, "stage1_scalar_compare.csv"), scalar_rows)
    _write_csv(os.path.join(DATA, "stage1_norm_checks.csv"), norm_rows)
    _write_csv(os.path.join(DATA, "stage1_cases_raw.csv"), case_rows)
    _write_csv(os.path.join(DATA, "stage1_fd_compare.csv"), fd_rows)
    _write_csv(os.path.join(DATA, "stage1_boundary_author.csv"), b_rows)

    scalar_pass = all(r["passed"] for r in scalar_rows)
    norms_pass = all(r["passed"] for r in norm_rows)
    fd_pass = all(r["passed"] for r in fd_rows)
    fd_worst = max(fd_rows, key=lambda r: float(r["diff_author"]) / float(r["tolerance"]))
    fd_max_abs = max(fd_rows, key=lambda r: float(r["diff_author"]))
    norm_max = max(
        max(float(r[k]) for k in r if k.endswith("_norm"))
        for r in norm_rows
    ) if norm_rows else None
    stage1_pass = bool(scalar_pass and norms_pass and fd_pass and boundary_ok and boundary_limits_pass and first_failure is None)

    summary.update(
        counts=dict(scalar_rows=len(scalar_rows), norm_rows=len(norm_rows), fd_rows=len(fd_rows),
                    boundary_rows=len(b_rows), cases=len(case_rows)),
        checks=dict(scalar_pass=scalar_pass, norms_pass=norms_pass, fd_pass=fd_pass,
                    boundary_limits_pass=boundary_limits_pass, boundary_finest_secant_pass=boundary_ok,
                    stage1_pass=stage1_pass),
        maxima=dict(fd_max_abs_diff=float(fd_max_abs["diff_author"]),
                    fd_worst_ratio=float(fd_worst["diff_author"]) / float(fd_worst["tolerance"]),
                    fd_worst_case=dict(fd_worst),
                    norm_max=norm_max),
        first_failure=first_failure,
    )
    if first_failure is not None:
        with open(os.path.join(DATA, "minimal_failure.json"), "w", encoding="utf-8") as fh:
            json.dump(first_failure, fh, indent=2, sort_keys=True)
            fh.write("\n")
    with open(os.path.join(DATA, "stage1_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


def numpy_version():
    import numpy
    return numpy.__version__


def scipy_version():
    import scipy
    return scipy.__version__


def _fmt_off(off):
    return {1e-2: "0.01", 1e-4: "0.0001", 1e-6: "1e-06", 1e-7: "1e-07"}[off]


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
        with open(os.path.join(LOGS, "stage1_exception.txt"), "w", encoding="utf-8") as fh:
            fh.write(tb)
        sys.exit(2)
