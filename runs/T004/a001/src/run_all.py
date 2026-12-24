"""T004 run all pre-registered local-drive checks and build raw tables/summary."""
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
T = float(PARAMS["time"]["final_time"])
DT = dict(zip(PARAMS["time"]["dt_tags"], PARAMS["time"]["dt_values"]))


def write_csv(path, rows):
    fields = list(rows[0].keys())
    with open(path, "w", newline="", encoding="ascii") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def run_and_save(name, dt_tag):
    cfg = PARAMS["cases"][name]
    dt = float(DT[dt_tag])
    nsteps = int(round(T / dt))
    rows, clip_events, clip_total = ld.run_case(name, cfg, PARAMS, dt, nsteps, VOL)
    write_csv(os.path.join(ATTEMPT, "data", "trajectory_%s_%s.csv" % (name, dt_tag)), rows)
    arr = ld.as_arrays(rows)
    return rows, arr, clip_events, clip_total, dt, nsteps


def metrics_for(name, dt_tag):
    cfg = PARAMS["cases"][name]
    rows, arr, clip_events, clip_total, dt, nsteps = run_and_save(name, dt_tag)
    delta_e = float(arr["energy"][-1] - arr["energy"][0])
    w_drive = ld.simpson(arr["power"], dt)
    d_mat = ld.simpson(arr["diss"], dt)
    d_contact = ld.simpson(arr["loss"], dt)
    residual = delta_e - w_drive + d_mat + d_contact
    out = {
        "case": name,
        "dt_tag": dt_tag,
        "dt": dt,
        "steps": nsteps,
        "E0": float(arr["energy"][0]),
        "ET": float(arr["energy"][-1]),
        "deltaE": delta_e,
        "W_drive": w_drive,
        "D_mat": d_mat,
        "D_contact": d_contact,
        "residual": residual,
        "max_abs_z": float(np.max(np.abs(np.concatenate([arr["z1"], arr.get("z2", arr["z1"])])))),
        "final_z1": float(arr["z1"][-1]),
        "final_dz1": float(arr["dz1"][-1]),
        "clip_events": int(clip_events),
        "clip_total": float(clip_total),
        "max_abs_loss": float(np.max(np.abs(arr["loss"]))),
        "U_pair0": float(arr["U_pair"][0]),
        "U_pairT": float(arr["U_pair"][-1]),
        "W_site0": float(arr["W_site"][0]),
        "W_siteT": float(arr["W_site"][-1]),
    }
    if "z2" in arr:
        out["final_z2"] = float(arr["z2"][-1])
        out["symmetry_max_abs"] = float(np.max(np.abs(arr["z1"] - arr["z2"])))
    analytic = ld.analytic_trajectory(name, cfg, arr["t"])
    if analytic is not None:
        err = arr["z1"] - analytic
        out["max_abs_exact"] = float(np.max(np.abs(err)))
        out["final_abs_exact"] = float(abs(float(err[-1])))
    return out, arr


def main():
    # Require static kernel checks to have passed before integration.
    kpath = os.path.join(ATTEMPT, "data", "kernel_checks.csv")
    with open(kpath, "r", encoding="ascii") as fh:
        krows = list(csv.DictReader(fh))
    if not all(r["passed"] == "True" for r in krows):
        print("kernel checks not all passed; stop")
        return 2

    main_cases = ["S0", "Splus", "Sminus", "S05", "Pnear05", "Pfar05"]
    all_metrics = {}
    arrays = {}
    for name in main_cases:
        for dt_tag in PARAMS["time"]["dt_tags"]:
            m, arr = metrics_for(name, dt_tag)
            all_metrics[(name, dt_tag)] = m
            arrays[(name, dt_tag)] = arr

    # Boundary / saturation cases (fine grid only).
    boundary_cases = ["Snearplus", "Snearminus", "Spush"]
    boundary = {}
    for name in boundary_cases:
        m, arr = metrics_for(name, "fine")
        boundary[name] = m

    # Pairwise comparisons.
    comparisons = {}
    for dt_tag in PARAMS["time"]["dt_tags"]:
        single = arrays[("S05", dt_tag)]["z1"]
        far = arrays[("Pfar05", dt_tag)]
        near = arrays[("Pnear05", dt_tag)]
        comparisons["Pfar05_vs_S05_" + dt_tag] = {
            "max_abs_z_diff": float(np.max(np.abs(far["z1"] - single))),
            "max_abs_z2_diff": float(np.max(np.abs(far["z2"] - single))),
            "max_abs_Upair": float(np.max(np.abs(far["U_pair"]))),
        }
        comparisons["Pnear05_vs_S05_" + dt_tag] = {
            "max_abs_z_diff": float(np.max(np.abs(near["z1"] - single))),
            "final_z_pair": float(near["z1"][-1]),
            "final_z_single": float(single[-1]),
            "delta_Upair": float(near["U_pair"][-1] - near["U_pair"][0]),
            "delta_Wpair": float((near["W_site"][-1] - near["W_site"][0])
                                 - (arrays[("S05", dt_tag)]["W_site"][-1]
                                    - arrays[("S05", dt_tag)]["W_site"][0])),
        }

    # Resolve gates.
    failures = []

    def require(cond, message):
        if not cond:
            failures.append(message)

    for key, m in all_metrics.items():
        name, tag = key
        require(m["clip_events"] == 0, "%s %s clipped" % (name, tag))
        require(m["max_abs_z"] <= 1.0, "%s %s abs z > 1" % (name, tag))
        require(m["max_abs_loss"] <= GATES["contact_loss_abs"], "%s %s contact loss" % (name, tag))
        require(abs(m["residual"]) <= GATES["identity_abs"], "%s %s residual" % (name, tag))
        if "symmetry_max_abs" in m:
            require(m["symmetry_max_abs"] <= GATES["symmetry_abs"], "%s %s symmetry" % (name, tag))
        exact_gate = GATES["single_exact_abs"] if tag == "coarse" else GATES["single_exact_fine_abs"]
        if name in ("S0", "Splus", "Sminus", "S05"):
            require(m["max_abs_exact"] <= GATES["single_exact_abs"], "%s %s exact max" % (name, tag))
            require(m["final_abs_exact"] <= exact_gate, "%s %s exact final" % (name, tag))

    # Convergence ratios and refined error for smooth interior cases.
    conv_cases = ["Splus", "Sminus", "S05", "Pnear05"]
    convergence = {}
    for name in conv_cases:
        rc = all_metrics[(name, "coarse")]["residual"]
        rf = all_metrics[(name, "fine")]["residual"]
        ratio = (abs(rc) / abs(rf)) if rf != 0.0 else float("inf")
        convergence[name] = {"R_coarse": rc, "R_fine": rf, "ratio": ratio}
        require(abs(rf) < abs(rc) / float(GATES["identity_convergence_ratio_min"]),
                "%s residual did not shrink by factor >=4" % name)
        if "max_abs_exact" in all_metrics[(name, "coarse")]:
            require(all_metrics[(name, "fine")]["max_abs_exact"]
                    < all_metrics[(name, "coarse")]["max_abs_exact"],
                    "%s exact error did not shrink" % name)

    # Pfar / S05 equality.
    for tag in PARAMS["time"]["dt_tags"]:
        cmp = comparisons["Pfar05_vs_S05_" + tag]
        require(cmp["max_abs_z_diff"] <= GATES["symmetry_abs"], "Pfar vs S05 z " + tag)
        require(cmp["max_abs_z2_diff"] <= GATES["symmetry_abs"], "Pfar vs S05 z2 " + tag)
        require(cmp["max_abs_Upair"] <= GATES["contact_loss_abs"], "Pfar pair energy " + tag)

    # Boundary gates.
    for name in ("Snearplus", "Snearminus"):
        m = boundary[name]
        require(m["clip_events"] == 0, name + " clipped")
        require(m["max_abs_z"] <= 1.0, name + " abs z >1")
        require(m["max_abs_exact"] <= GATES["near_exact_abs"], name + " exact")
    sp = boundary["Spush"]
    require(sp["max_abs_z"] <= 1.0, "Spush abs z >1")
    require(sp["clip_events"] >= 1, "Spush did not clip")
    require(abs(sp["final_z1"] - 1.0) <= 1e-12, "Spush final z != 1")
    require(abs(sp["final_dz1"]) <= 1e-12, "Spush final rate != 0")

    # Write residual table.
    fields = ["case", "dt_tag", "dt", "steps", "E0", "ET", "deltaE", "W_drive", "D_mat",
              "D_contact", "residual", "max_abs_z", "final_z1", "final_dz1", "clip_events",
              "clip_total", "max_abs_loss", "U_pair0", "U_pairT", "W_site0", "W_siteT",
              "final_z2", "symmetry_max_abs", "max_abs_exact", "final_abs_exact"]
    with open(os.path.join(ATTEMPT, "data", "residuals.csv"), "w", newline="", encoding="ascii") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for key in all_metrics:
            w.writerow(all_metrics[key])
        for name in boundary_cases:
            w.writerow(boundary[name])

    with open(os.path.join(ATTEMPT, "data", "boundary_summary.csv"), "w", newline="", encoding="ascii") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for name in boundary_cases:
            w.writerow(boundary[name])

    summary = {
        "params": PARAMS,
        "volume": VOL,
        "main": {k[0] + "|" + k[1]: v for k, v in all_metrics.items()},
        "boundary": boundary,
        "comparisons": comparisons,
        "convergence": convergence,
        "failures": failures,
        "all_pass": len(failures) == 0,
    }
    with open(os.path.join(ATTEMPT, "data", "summary.json"), "w", encoding="ascii") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True)
        fh.write("\n")

    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0 if summary["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
