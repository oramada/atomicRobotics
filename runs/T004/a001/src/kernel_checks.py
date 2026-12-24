"""T004 static kernel checks for the local drive (no time integration)."""
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ATTEMPT = os.path.abspath(os.path.join(HERE, ".."))
sys.path.insert(0, HERE)
import local_drive as ld  # noqa: E402

PARAMS = ld.load_params(os.path.join(ATTEMPT, "params", "t004_params.json"))
PHYS = PARAMS["physics"]
VOL = 4.0 * np.pi * PHYS["h"] ** 3 / 3.0
GATES = PARAMS["gates"]


def one_check(name, z, u, exp_rate, exp_power, exp_energy=None, tol=None):
    x = np.zeros((1, 3), dtype=float)
    c = ld.c_matrix(1, PARAMS["material_defaults"])
    out = ld.kernel(x, np.array([z]), c, u, float(PARAMS["material_defaults"]["gamma"]), PHYS)
    rate = float(out["rate"][0])
    power = float(out["power"])
    energy = float(out["energy"])
    loss = float(out["loss"])
    ok_rate = abs(rate - exp_rate) <= (tol or GATES["kernel_abs"])
    ok_power = abs(power - exp_power) <= (tol or GATES["kernel_abs"])
    ok_energy = True if exp_energy is None else abs(energy - exp_energy) <= (tol or GATES["kernel_abs"])
    ok_loss = abs(loss) <= GATES["zero_abs"]
    return {
        "check": name,
        "z": repr(float(z)),
        "u": repr(float(u)),
        "rate": repr(rate),
        "expected_rate": repr(float(exp_rate)),
        "power": repr(power),
        "expected_power": repr(float(exp_power)),
        "energy": repr(energy),
        "expected_energy": "" if exp_energy is None else repr(float(exp_energy)),
        "loss": repr(loss),
        "abs_err_rate": repr(abs(rate - exp_rate)),
        "abs_err_power": repr(abs(power - exp_power)),
        "passed": bool(ok_rate and ok_power and ok_energy and ok_loss),
    }


def main():
    rows = []
    rows.append(one_check("K_zero", 0.0, 0.0, 0.0, 0.0, 0.0, GATES["zero_abs"]))
    rows.append(one_check("K_plus", 0.0, 1.0, 1.0, VOL, 0.0))
    rows.append(one_check("K_minus", 0.0, -1.0, -1.0, VOL, 0.0))
    for z, u, er, ep in [(1.0, 1.0, 0.0, 0.0),
                         (1.0, -1.0, -2.0, 2.0 * VOL),
                         (-1.0, -1.0, 0.0, 0.0),
                         (-1.0, 1.0, 2.0, 2.0 * VOL)]:
        rows.append(one_check("K_boundary", z, u, er, ep, VOL * z * z / 2.0))

    # Input validation: these must raise ValueError.
    x = np.zeros((1, 3), dtype=float)
    c = ld.c_matrix(1, PARAMS["material_defaults"])
    validation = {}
    for tag, z, u in [("u_gt_1", 0.0, 1.0 + 1e-7), ("z_gt_1", 1.0 + 1e-7, 0.0)]:
        try:
            ld.kernel(x, np.array([z]), c, u, 1.0, PHYS)
            validation[tag] = {"raised": False}
        except ValueError as exc:
            validation[tag] = {"raised": True, "message": str(exc)}
    try:
        ld.kernel(x, np.array([0.0]), c, 1.0, 1.0, PHYS)
        validation["u_eq_1"] = {"raised": False}
    except ValueError as exc:
        validation["u_eq_1"] = {"raised": True, "message": str(exc)}
    validation["passed"] = bool(validation["u_gt_1"]["raised"]
                                and validation["z_gt_1"]["raised"]
                                and not validation["u_eq_1"]["raised"])

    fields = list(rows[0].keys())
    with open(os.path.join(ATTEMPT, "data", "kernel_checks.csv"), "w", newline="", encoding="ascii") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    summary = {
        "volume": repr(VOL),
        "all_passed": bool(all(r["passed"] for r in rows) and validation["passed"]),
        "checks": rows,
        "validation": validation,
    }
    with open(os.path.join(ATTEMPT, "data", "kernel_validation.json"), "w", encoding="ascii") as fh:
        json.dump(validation, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0 if summary["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
