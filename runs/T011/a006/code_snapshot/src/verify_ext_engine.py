"""Pre-registered regression and legality checks for engineN_ext vs original engineN."""
import sys
sys.dont_write_bytecode = True

import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import engineN as e0  # noqa: E402
import engineN_ext as e1  # noqa: E402


def load_rows(path):
    with open(path, newline="", encoding="ascii") as fh:
        return list(csv.reader(fh))


def compare_csv(p1, p2):
    r1 = load_rows(p1)
    r2 = load_rows(p2)
    if r1[0] != r2[0]:
        return dict(same_header=False, n_rows_1=len(r1), n_rows_2=len(r2), max_diff=None, bit_equal_text=False)
    same_text = open(p1, "rb").read() == open(p2, "rb").read()
    nmin = min(len(r1), len(r2))
    maxd = 0.0
    for i in range(1, nmin):
        if len(r1[i]) != len(r2[i]):
            return dict(same_header=True, n_rows_1=len(r1), n_rows_2=len(r2), max_diff=None, bit_equal_text=False)
        for a, b in zip(r1[i], r2[i]):
            fa, fb = float(a), float(b)
            d = abs(fa - fb)
            if d > maxd:
                maxd = d
    return dict(same_header=True, n_rows_1=len(r1), n_rows_2=len(r2), max_diff=maxd, bit_equal_text=same_text)


def main():
    P4 = json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))
    RC = json.loads((ROOT / "params" / "r12_params.json").read_text(encoding="ascii"))
    pr = dict(physics=P4["physics"], solver=P4["solver"], common_solver=P4["common_solver"])
    X0 = np.array(RC["X0"], float).reshape(4, 3)
    # Compressed start (edge 0.048) for active-contact Newton/friction regression
    Xc = X0 * (0.048 / 0.05)
    MS = np.array(RC["materials"]["MAT_S"], float)
    c_ms = [list(MS) for _ in range(4)]
    init_c = dict(x=Xc.tolist(), v=[[0.0, 0.0, 0.0] for _ in range(4)],
                  w=[[0.0, 0.0, 0.0] for _ in range(4)], z=[0.0, 0.0, 0.0, 0.0])

    specs = [
        ("const", dict(type="const", value=0.15), []),
        ("ramp_hold", dict(type="ramp_hold", u_max=0.15, slew=1.5, t_kink=0.1), []),
    ]
    ts = np.linspace(-0.001, 0.03, 10001).tolist()
    fn_checks = []
    traj_checks = []
    gr = RC["grids"]["G1"]
    lims = dict(lim_omega=gr["lim_omega"], lim_lambda=gr["lim_lambda"], lim_rel_motion=gr["lim_rel_motion"])
    for tag, spec, u_kinks in specs:
        f0 = e0.make_u_fn(spec)
        f1 = e1.make_u_fn(spec)
        max_fu_diff = max(abs(float(f0(t)) - float(f1(t))) for t in ts)
        fn_checks.append(dict(spec=tag, n_samples=len(ts), max_fn_diff=max_fu_diff, passed=(max_fu_diff == 0.0)))
        # Full short trajectory regression at T=0.01 s on G1 (integer multiple of k)
        run_pairs = [("reg_%s_orig" % tag, e0), ("reg_%s_ext" % tag, e1)]
        for rid, mod in run_pairs:
            cj = dict(case_id=rid, T=0.01, c=c_ms, gamma=[1.0] * 4, u_spec=spec, u_kinks=u_kinks,
                      dissipation_enabled=True, pair_order="fwd", initial_state=init_c)
            mod.run_trajectory_c(rid, 1, float(gr["k_max"]), lims, cj, pr, label="a006_reg")
        p_orig = ROOT / "data" / "runs"
        for suffix in ("_nominal_states.csv", "_substeps.csv"):
            cmp = compare_csv(str(p_orig / ("reg_%s_orig%s" % (tag, suffix))),
                              str(p_orig / ("reg_%s_ext%s" % (tag, suffix))))
            cmp.update(spec=tag, file_suffix=suffix)
            traj_checks.append(cmp)

    # pwl and sine legality checks on proposed signals
    legality = []
    for name, sp in RC["signals"].items():
        fn = e1.make_u_fn(sp)
        vals = [float(fn(float(t))) for t in np.linspace(0.0, 1.0, 100001)]
        umin, umax = min(vals), max(vals)
        max_slope = 0.0
        if sp["type"] == "pwl":
            pts = sp["points"]
            for k in range(1, len(pts)):
                sl = abs(pts[k][1] - pts[k - 1][1]) / (pts[k][0] - pts[k - 1][0])
                max_slope = max(max_slope, sl)
            # exact breakpoint values
            bp_ok = all(abs(float(fn(p[0])) - p[1]) <= 1e-15 for p in pts)
        else:
            bp_ok = abs(float(fn(0.0)) - float(sp.get("value", 0.0))) <= 1e-15
        legality.append(dict(signal=name, u_min=umin, u_max=umax, max_abs_slope=max_slope,
                             breakpoints_ok=bp_ok, passed=(umin >= -1.0 and umax <= 1.0 and max_slope <= 8.0 and bp_ok)))

    # Negative validation tests (must raise ValueError)
    neg_tests = []
    bad_specs = [
        ("slope_over_8", dict(type="pwl", points=[[0.0, 0.0], [0.01, 0.09]])),
        ("u_over_1", dict(type="pwl", points=[[0.0, 0.0], [0.01, 1.01]])),
        ("sine_slope_over_8", dict(type="sine", A=0.3, f=5.0)),
        ("sine_A_over_1", dict(type="sine", A=1.2, f=0.5)),
    ]
    for nm, bsp in bad_specs:
        raised = False
        try:
            e1.make_u_fn(bsp)
        except ValueError:
            raised = True
        neg_tests.append(dict(test=nm, raised_value_error=raised))

    ok = (all(c["passed"] for c in fn_checks) and all(c["max_diff"] == 0.0 for c in traj_checks)
          and all(l["passed"] for l in legality) and all(t["raised_value_error"] for t in neg_tests))

    # Hash cross-check: engineN and physicsN unchanged from a005 frozen values
    h_eng = hashlib.sha256((ROOT / "src" / "engineN.py").read_bytes()).hexdigest()
    h_phys = hashlib.sha256((ROOT / "src" / "physicsN.py").read_bytes()).hexdigest()
    summary = dict(
        engineN_sha=h_eng, physicsN_sha=h_phys,
        engineN_expected_sha="51a020ecac00359af307d18a3ef0460ba58ecb579e4fc24cdfd455ad2bff5903",
        physicsN_expected_sha="f25932a68862306cb9800efb68960cd797510736da700b4cd37121d128ace6cc",
        fn_checks=fn_checks, traj_checks=traj_checks, legality=legality, neg_tests=neg_tests,
        all_passed=bool(ok))
    summary["all_passed"] = bool(ok and h_eng == summary["engineN_expected_sha"]
                                  and h_phys == summary["physicsN_expected_sha"])
    (ROOT / "data" / "ext_engine_verification.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="ascii", newline="\n")
    print("EXT_VERIFY all_passed %s" % summary["all_passed"])
    for t in traj_checks:
        print("  traj %s%s max_diff %r bit_text %s" % (t["spec"], t["file_suffix"], t["max_diff"], t["bit_equal_text"]))
    return 0 if summary["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
