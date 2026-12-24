"""T001 validation runner: pure standard library, deterministic, no external data."""

import argparse
import csv
import json
import math
import os
import platform
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import independent_pair as ip  # noqa: E402


def fnum(x):
    return repr(float(x))


def write_csv(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for r in rows:
            w.writerow(r)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True, help="output data directory")
    ap.add_argument("--params", default=None)
    args = ap.parse_args()
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    params_path = args.params or os.path.join(here, "params", "t001_params.json")
    with open(params_path, encoding="utf-8") as fh:
        cfg = json.load(fh)
    p = cfg["paper_constants"]
    t = cfg["test_inputs_chosen_by_T001"]
    acc = cfg["acceptance"]
    out = args.out
    os.makedirs(out, exist_ok=True)

    h = p["h"]
    lam = p["lambda"]
    delta = p["delta"]
    z = t["z"]
    ri, rj = ip.radii(z, h, lam)
    s = ri + rj
    dir_raw = t["direction"]
    dnorm = math.sqrt(sum(v * v for v in dir_raw))
    n = [v / dnorm for v in dir_raw]
    assert abs(math.sqrt(sum(v * v for v in n)) - 1.0) < 1e-15
    b_cases = t["b_cases"]
    q_grid = t["q_grid"]
    fd_factors = t["fd_step_factors"]
    boundary_offsets = t["boundary_offsets_q"]
    cutoff = 1.0 + delta
    nonboundary = [q for q in q_grid if abs(q - 1.0) > 1e-12 and abs(q - cutoff) > 1e-12]
    boundary = [q for q in q_grid if q not in nonboundary]

    raw_fd_rows = []
    fd_rows = []
    third_rows = []
    analytic_rows = []
    failures = []
    max_err = 0.0
    max_pair_sum = 0.0
    max_swap = 0.0
    max_translation = 0.0

    for bc, (bi, bj) in enumerate(b_cases):
        btag = f"b{bi:g}_{bj:g}".replace(".", "p")
        for qt in q_grid:
            d_plan = qt * s
            xi = [0.0, 0.0, 0.0]
            xj = [d_plan * n[0], d_plan * n[1], d_plan * n[2]]
            base = ip.analytic_pair(xi, xj, bi, bj, z[0], z[1], p)
            # analytic summary row for every q, including cutoffs
            arow = [btag, fnum(bi), fnum(bj), fnum(qt), fnum(base["q"]), fnum(base["d"]),
                    fnum(s), fnum(base["U"])]
            for k in range(3):
                arow.append(fnum(base["force_i"][k]))
            for k in range(3):
                arow.append(fnum(base["force_j"][k]))
            analytic_rows.append(arow)

            # Newton third law and label-swap symmetry at the base geometry
            sumv = [base["force_i"][k] + base["force_j"][k] for k in range(3)]
            sn = math.sqrt(sum(v * v for v in sumv))
            sw = ip.analytic_pair(xj, xi, bj, bi, z[1], z[0], p)
            diffv = [sw["force_i"][k] - (-base["force_i"][k]) for k in range(3)]
            dn = math.sqrt(sum(v * v for v in diffv))
            energy_swap_diff = abs(sw["U"] - base["U"])
            max_pair_sum = max(max_pair_sum, sn)
            max_swap = max(max_swap, dn)
            tpass = (sn <= acc["third_law_norm"]) and (dn <= acc["third_law_norm"])
            third_rows.append([btag, fnum(qt), fnum(base["q"]), fnum(sn), fnum(dn),
                               fnum(energy_swap_diff), tpass])
            if not tpass:
                failures.append({"type": "third_law", "b": btag, "q_target": qt,
                                 "pair_sum_norm": sn, "swap_norm": dn})

            # diagnostic: rigid-translation central difference of U should give zero net force
            eps_t = s * 1e-5
            for k in range(3):
                up = [xi[m] + (eps_t if m == k else 0.0) for m in range(3)]
                xjp = [xj[m] + (eps_t if m == k else 0.0) for m in range(3)]
                um = [xi[m] - (eps_t if m == k else 0.0) for m in range(3)]
                xjm = [xj[m] - (eps_t if m == k else 0.0) for m in range(3)]
                fp = ip.potential_from_coords(up, xjp, bi, bj, z[0], z[1], p)
                fm = ip.potential_from_coords(um, xjm, bi, bj, z[0], z[1], p)
                val = -(fp - fm) / (2.0 * eps_t)
                max_translation = max(max_translation, abs(val))

        # non-boundary central-difference checks only
        for qt in nonboundary:
            d_plan = qt * s
            xi = [0.0, 0.0, 0.0]
            xj = [d_plan * n[0], d_plan * n[1], d_plan * n[2]]
            base = ip.analytic_pair(xi, xj, bi, bj, z[0], z[1], p)
            for factor in fd_factors:
                eps = s * factor
                step_tag = f"s{float(factor):.0e}".replace("+", "").replace("-", "m")
                for particle in ("i", "j"):
                    for k in range(3):
                        evals = {}
                        for sign, stag in ((-1, "minus"), (1, "plus")):
                            if particle == "i":
                                xip = list(xi)
                                xip[k] += sign * eps
                                xjp = list(xj)
                            else:
                                xip = list(xi)
                                xjp = list(xj)
                                xjp[k] += sign * eps
                            U = ip.potential_from_coords(xip, xjp, bi, bj, z[0], z[1], p)
                            evals[sign] = U
                            dxp = [xjp[m] - xip[m] for m in range(3)]
                            dp = math.sqrt(sum(v * v for v in dxp))
                            raw_fd_rows.append([
                                btag, fnum(qt), fnum(base["q"]), step_tag, fnum(eps),
                                particle, k, stag, fnum(dp), fnum(dp / s), fnum(U)])
                        numeric = -(evals[1] - evals[-1]) / (2.0 * eps)
                        analytic = (base["force_i"] if particle == "i" else base["force_j"])[k]
                        err = abs(numeric - analytic)
                        tol = acc["component_abs_base"] + acc["component_abs_slope"] * abs(analytic)
                        passed = err <= tol
                        max_err = max(max_err, err)
                        if not passed:
                            failures.append({"type": "fd_component", "b": btag, "q_target": qt,
                                             "step": step_tag, "particle": particle,
                                             "component": k, "analytic": analytic,
                                             "numeric": numeric, "error": err,
                                             "tolerance": tol})
                        fd_rows.append([
                            btag, fnum(bi), fnum(bj), fnum(qt), fnum(base["q"]),
                            fnum(base["d"]), fnum(s), step_tag, fnum(eps),
                            particle, k, fnum(analytic), fnum(numeric), fnum(err),
                            fnum(tol), passed])
    # boundary checks
    boundary_limit_rows = []
    boundary_sample_rows = []
    boundary_pass = True
    max_limit_diff = 0.0
    max_finest_secant = 0.0
    finest_off = min(boundary_offsets)
    for bc, (bi, bj) in enumerate(b_cases):
        btag = f"b{bi:g}_{bj:g}".replace(".", "p")
        for q0 in boundary:
            lim = ip.boundary_side_limits(q0, bi, bj, p)
            U0 = ip.energy_at_q(q0, bi, bj, p)
            sl0 = ip.slope_at_q(q0, bi, bj, s, p)
            for side in ("left", "right"):
                dU = abs(U0 - lim[side]["U"])
                dS = abs(sl0 - lim[side]["dU_dd"])
                max_limit_diff = max(max_limit_diff, dU, dS)
                ok = (dU <= acc["boundary_limit_abs"]) and (dS <= acc["boundary_limit_abs"])
                boundary_pass = boundary_pass and ok
                boundary_limit_rows.append([btag, fnum(q0), side, fnum(U0), fnum(lim[side]["U"]),
                                            fnum(dU), fnum(sl0), fnum(lim[side]["dU_dd"]),
                                            fnum(dS), ok])
            # left/right limits must agree directly
            lrU = abs(lim["left"]["U"] - lim["right"]["U"])
            lrS = abs(lim["left"]["dU_dd"] - lim["right"]["dU_dd"])
            max_limit_diff = max(max_limit_diff, lrU, lrS)
            if lrU > acc["boundary_limit_abs"] or lrS > acc["boundary_limit_abs"]:
                boundary_pass = False
                failures.append({"type": "boundary_lr_limit", "q0": q0, "lrU": lrU, "lrS": lrS})
            for off in boundary_offsets:
                for side, sign in (("left", -1.0), ("right", 1.0)):
                    qs = q0 + sign * off
                    Us = ip.energy_at_q(qs, bi, bj, p)
                    radial = ip.slope_at_q(qs, bi, bj, s, p)
                    if side == "left":
                        secant = (U0 - Us) / (off * s)
                    else:
                        secant = (Us - U0) / (off * s)
                    boundary_sample_rows.append([
                        btag, fnum(q0), side, fnum(off), fnum(qs), fnum(qs * s),
                        fnum(Us), fnum(radial), fnum(lim[side]["U"]),
                        fnum(Us - lim[side]["U"]), fnum(lim[side]["dU_dd"]),
                        fnum(secant), fnum(secant - lim[side]["dU_dd"])])
                    if abs(off - finest_off) < 1e-18:
                        max_finest_secant = max(max_finest_secant,
                                                abs(secant - lim[side]["dU_dd"]))
                        if abs(secant - lim[side]["dU_dd"]) > acc["boundary_secant_abs_at_1e-7"]:
                            boundary_pass = False
                            failures.append({"type": "boundary_secant", "b": btag, "q0": q0,
                                             "side": side, "secant": secant,
                                             "limit": lim[side]["dU_dd"]})

    write_csv(os.path.join(out, "fd_raw_evaluations.csv"),
              ["b_case", "q_target", "q_actual_base", "step_tag", "eps_d", "particle",
               "component", "side", "eval_d", "eval_q", "potential"],
              raw_fd_rows)
    write_csv(os.path.join(out, "fd_case_errors.csv"),
              ["b_case", "b_i", "b_j", "q_target", "q_actual", "d", "s", "step_tag", "eps_d",
               "particle", "component", "analytic", "numeric", "abs_error", "tolerance",
               "passed"],
              fd_rows)
    write_csv(os.path.join(out, "analytic_cases.csv"),
              ["b_case", "b_i", "b_j", "q_target", "q_actual", "d", "s", "U",
               "Fi_x", "Fi_y", "Fi_z", "Fj_x", "Fj_y", "Fj_z"],
              analytic_rows)
    write_csv(os.path.join(out, "third_law.csv"),
              ["b_case", "q_target", "q_actual", "pair_sum_norm", "swap_force_norm",
               "swap_energy_diff", "passed"],
              third_rows)
    write_csv(os.path.join(out, "boundary_limits.csv"),
              ["b_case", "q0", "side", "U_at_q0", "U_limit", "abs_diff_U",
               "slope_at_q0", "slope_limit", "abs_diff_slope", "passed"],
              boundary_limit_rows)
    write_csv(os.path.join(out, "boundary_samples.csv"),
              ["b_case", "q0", "side", "offset_q", "q_sample", "d_sample", "U_sample",
               "radial_force_sample", "U_limit_side", "U_sample_minus_limit",
               "slope_limit_side", "secant_slope", "secant_minus_slope_limit"],
              boundary_sample_rows)

    all_fd_pass = all(r[-1] for r in fd_rows)
    third_law_pass = all(r[-1] for r in third_rows)
    summary = {
        "task": "T001",
        "attempt": "a001",
        "acceptance": acc,
        "environment": {
            "python": sys.version,
            "platform": platform.platform(),
            "machine": platform.machine(),
            "float_radix": sys.float_info.radix,
            "float_digits": sys.float_info.dig,
            "float_epsilon": sys.float_info.epsilon,
            "hashseed": os.environ.get("PYTHONHASHSEED", "unset"),
        },
        "counts": {
            "analytic_cases": len(analytic_rows),
            "fd_components": len(fd_rows),
            "raw_fd_evaluations": len(raw_fd_rows),
            "third_law_rows": len(third_rows),
            "boundary_limit_rows": len(boundary_limit_rows),
            "boundary_sample_rows": len(boundary_sample_rows),
        },
        "checks": {
            "all_fd_components_pass": all_fd_pass,
            "third_law_pass": third_law_pass,
            "boundary_pass": boundary_pass,
            "max_component_abs_error": max_err,
            "max_pair_sum_norm": max_pair_sum,
            "max_swap_force_norm": max_swap,
            "max_boundary_limit_diff": max_limit_diff,
            "max_finest_boundary_secant_minus_limit": max_finest_secant,
            "max_translation_fd_net_force_diagnostic": max_translation,
            "failure_count": len(failures),
        },
        "failures": failures,
    }
    with open(os.path.join(out, "summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True, allow_nan=False)
        fh.write("\n")
    print(json.dumps(summary["checks"], indent=2, sort_keys=True))
    if failures:
        print("FAILURES:", json.dumps(failures, indent=2))


if __name__ == "__main__":
    main()
