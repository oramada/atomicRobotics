"""Post-hoc diagnostic: exp5_friction_spin at grid4 (not a preregistered gate)."""
import sys
sys.dont_write_bytecode = True

import csv
import hashlib
import json
import os
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
A005_RUNS = ROOT.parent / "a005" / "data" / "runs"
DIAG_ROOT = ROOT / "data" / "diag_root"
sys.path.insert(0, str(ROOT / "src"))
os.environ["T008_ATTEMPT_ROOT"] = str(DIAG_ROOT)

from common_t008 import to_native  # noqa: E402
import engine3_c as eng  # noqa: E402


def load_nom(path):
    out = []
    with open(path, "r", encoding="ascii", newline="") as fh:
        for r in csv.DictReader(fh):
            x = np.array([[float(r["x%d_%d" % (i, k)]) for k in range(3)] for i in range(3)])
            v = np.array([[float(r["v%d_%d" % (i, k)]) for k in range(3)] for i in range(3)])
            w = np.array([[float(r["w%d_%d" % (i, k)]) for k in range(3)] for i in range(3)])
            z = np.array([float(r["z%d" % i]) for i in range(3)])
            out.append(dict(t=float(r["t"]), x=x, v=v, w=w, z=z))
    return out


def diff_series(A, B, fields=("x", "v", "w", "z"), tol=1e-10):
    acc = {f: [] for f in fields}
    matched = 0
    missing = 0
    for sa in A:
        cand = [sb for sb in B if abs(sb["t"] - sa["t"]) <= tol]
        if not cand:
            missing += 1
            continue
        matched += 1
        sb = cand[0]
        for f in fields:
            acc[f].append((np.asarray(sa[f], float) - np.asarray(sb[f], float)).reshape(-1))
    out = dict(matched=matched, missing=missing)
    for f in fields:
        arr = np.concatenate(acc[f]) if acc[f] else np.zeros(1)
        out[f + "_rms"] = float(np.sqrt(np.mean(arr * arr)))
        out[f + "_max"] = float(np.max(np.abs(arr)))
    return out


def main():
    params = json.loads((ROOT / "params" / "experiment_params.json").read_text(encoding="ascii"))
    pr = dict(physics=params["physics"], solver=params["solver"],
              common_solver=params["common_solver"])
    case = params["cases"]["exp5_friction_spin"]
    k4 = 3.90625e-5
    lims = dict(lim_omega=0.025, lim_lambda=0.025, lim_rel_motion=0.0003125)
    (DIAG_ROOT / "data" / "runs").mkdir(parents=True, exist_ok=True)
    s = eng.run_trajectory_c(
        "diag_exp5_g4", 4, k4, lims, case, pr,
        label="T008 a006 post-hoc diagnostic exp5 grid4 (not a preregistered gate)")
    run_prefix = DIAG_ROOT / "data" / "runs" / "diag_exp5_g4"
    noms = {}
    for g in (1, 2, 3):
        noms[g] = load_nom(A005_RUNS / ("exp5_friction_spin_g%d_nominal_states.csv" % g))
    noms[4] = load_nom(Path(str(run_prefix) + "_nominal_states.csv"))
    g1_times = [st["t"] for st in noms[1]]
    subs = {}
    for g in (2, 3, 4):
        subs[g] = [st for st in noms[g]
                   if any(abs(st["t"] - t) <= 1e-10 for t in g1_times)]
    d12 = diff_series(noms[1], subs[2])
    d23 = diff_series(subs[2], subs[3])
    d34 = diff_series(subs[3], subs[4])
    series = []
    for idx, st in enumerate(noms[1]):
        if st["t"] > 0.0019:
            break
        row = dict(t=st["t"])
        for f in ("v", "w"):
            arr12 = np.asarray(noms[1][idx][f] - subs[2][idx][f], float)
            arr23 = np.asarray(subs[2][idx][f] - subs[3][idx][f], float)
            arr34 = np.asarray(subs[3][idx][f] - subs[4][idx][f], float)
            row["max_%s_12" % f] = float(np.max(np.abs(arr12)))
            row["max_%s_23" % f] = float(np.max(np.abs(arr23)))
            row["max_%s_34" % f] = float(np.max(np.abs(arr34)))
        series.append(row)
    with open(Path(str(run_prefix) + "_summary_core.json"), "r", encoding="ascii") as fh:
        diag_sum = json.load(fh)
    summary = dict(
        status=s["status"], grid=4, k_cell=k4, lims=lims,
        n_cells_completed=s["n_cells_completed"], n_cells_planned=s["n_cells_planned"],
        n_substeps=s["n_substeps"], n_splits=s["n_splits"],
        wall_time_s=s["wall_time_s"], process_time_s=s["process_time_s"],
        max_newton_scaled_resid=s["max_newton_scaled_resid"],
        max_k_omega=s["max_k_omega"], max_k_lambda=s["max_k_lambda"],
        max_k_omega_post=s["max_k_omega_post"], max_k_lambda_post=s["max_k_lambda_post"],
        event_counts=s["event_counts"], ledger_identity_gap=s["ledger_identity_gap"],
        paired_g1_times=d12["matched"], missing_g2=d12["missing"],
        missing_g3=d23["missing"], missing_g4=d34["missing"],
        D12=d12, D23=d23, D34=d34,
        dw_series_early=series,
        diag_summary_file="data/diag_root/data/runs/diag_exp5_g4_summary_core.json",
    )
    json_path = ROOT / "data" / "diag_exp5_grid4_summary.json"
    with open(json_path, "x", encoding="ascii", newline="\n") as fh:
        fh.write(json.dumps(to_native(summary), indent=2, ensure_ascii=True, sort_keys=True) + "\n")
    print("DIAG_STATUS", s["status"], "substeps", s["n_substeps"],
          "D34_v", d34["v_rms"], "D34_w", d34["w_rms"], flush=True)
    return 0 if s["status"] == "COMPLETED" else 1


if __name__ == "__main__":
    raise SystemExit(main())
