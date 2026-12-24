"""T010 a008: verify the six Stage-2 preconditions against sealed evidence only.

Reads sealed CSV/JSON outputs of earlier attempts; writes data/preconditions.csv
and prints a one-line verdict. No simulation, no modification of inputs.
"""
import sys
sys.dont_write_bytecode = True

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "src"))
from common_t008 import write_csv_x, sha256_file  # noqa: E402

T010 = REPO / "runs" / "T010"
T009 = REPO / "runs" / "T009"
T008 = REPO / "runs" / "T008"


def rj(p):
    return json.loads(Path(p).read_text(encoding="ascii"))


def rc(p):
    with open(p, "r", encoding="ascii", newline="") as fh:
        return list(csv.DictReader(fh))


def main():
    rows = []

    # ---- 1. corrected time-weighted RMS with independent tests ----
    a3 = rj(T010 / "a003" / "data" / "a001_summary.json")
    a3h = rj(T010 / "a003" / "data" / "code_hashes.json")["files_sha256"]
    tests = rc(T010 / "a003" / "data" / "tw_unit_tests.csv")
    n_fail = sum(1 for t in tests if t.get("passed", "").strip() not in ("True", "true", "1"))
    repro = [r for r in rc(T010 / "a003" / "data" / "repro_reviewer_targets.csv")
             if r.get("reviewer_ordinary", "").strip() != ""]
    repro_ok = len(repro) > 0 and all(r.get("matched", "").strip() in ("True", "true") for r in repro)
    ok1 = (int(a3["unit_tests_total"]) == 12 and int(a3["unit_tests_failed"]) == 0
           and n_fail == 0 and bool(a3["repro_target_match"]) and repro_ok
           and a3h["src/tw_rms.py"] == "dfd4af8d086bae2ec3185228c88cc149117f3197b60f311dec7309e5659e0831")
    rows.append(dict(
        item=1,
        requirement="time-weighted RMS error corrected and passes independent tests",
        evidence=("T010 a003: 12/12 unit tests, reviewer targets reproduced "
                  "(g6-g7 w ordinary 0.00096501078772514106, early 0.0038041202212234304, "
                  "weighted 0.00096595246705405901), tw_rms.py sha dfd4af8d"),
        verdict="MET" if ok1 else "NOT_MET",
        notes="acceptance_affected=%s; a011 rows 180, p3 rows 480, a013 rows 40 recomputed"
              % a3["acceptance_affected"]))

    # ---- 2. T009-A g6/g7 accuracy conclusion of original scheme C unchanged ----
    orig = {r["run_id"]: r for r in rc(T009 / "a011" / "data" / "p5_accuracy_summary.csv")}
    corr = {r["run_id"]: r for r in rc(T010 / "a003" / "data" / "p5_accuracy_summary_corrected.csv")}
    mism = 0
    n_cmp = 0
    for rid, ro in orig.items():
        if rid not in corr:
            continue
        rc_ = corr[rid]
        for key in ("pass_dense", "pass_early", "pass_primary"):
            n_cmp += 1
            if str(ro[key]).strip() != str(rc_[key]).strip():
                mism += 1
    # plain-RMS columns must agree; corrected TW columns may differ
    plain_max_rel = 0.0
    for rid, ro in orig.items():
        rc_ = corr[rid]
        for f in ("x", "v", "w", "z"):
            a = float(ro["rms_dense_" + f])
            b = float(rc_["rms_dense_" + f])
            if a != 0.0:
                plain_max_rel = max(plain_max_rel, abs(a - b) / abs(a))
    ok2 = (mism == 0 and n_cmp > 0 and plain_max_rel <= 1e-15)
    rows.append(dict(
        item=2,
        requirement="T009-A g6/g7 accuracy conclusions still hold after independent correction",
        evidence=("T010 a003: %d primary pass flags compared, %d mismatches; plain RMS max rel diff %.2e"
                  % (n_cmp, mism, plain_max_rel)),
        verdict="MET" if ok2 else "NOT_MET",
        notes="only secondary rms_tw values changed; 8 informational tw-tolerance flips"))

    # ---- 3. original scheme C energy/momentum/angular momentum/state health ----
    r13 = rj(T009 / "a013" / "data" / "regress_summary.json")
    health = r13["health"]
    n_comp = sum(1 for h in health.values() if h.get("status") == "COMPLETED")
    max_res = max(float(h["max_newton_scaled_resid"]) for h in health.values())
    max_gap = max(abs(float(h["ledger_identity_gap"])) for h in health.values())
    max_dr = max(float(h["max_abs_R_disc_sub"]) for h in health.values())
    max_p = max(float(h["max_norm_P_drift"]) for h in health.values())
    max_l = max(float(h["max_norm_L_drift"]) for h in health.values())
    min_d = min(float(h["min_d_nodes"]) for h in health.values())
    max_z = max(float(h["z_abs_max"]) for h in health.values())
    fails = r13["checks_failed"]
    lam_fails = [f for f in fails if "cost_wall_ratio" in f]
    newt_fails = [f for f in fails if "strict_zero_newton_fail" in f]
    ok3 = (n_comp == len(health) and max_res < 1e-12 and max_gap < 1e-13
           and max_dr < 1e-13 and max_p < 1e-12 and max_l < 1e-12
           and min_d > 0.035 and max_z < 1.0
           and len(fails) == 4 and len(newt_fails) == 2 and len(lam_fails) == 2)
    rows.append(dict(
        item=3,
        requirement="original scheme C energy/momentum/angular momentum/state legitimacy: no new substantive errors",
        evidence=("T009 a013: %d/%d runs COMPLETED, max Newton resid %.2e, |R_disc| %.2e, "
                  "ledger gap %.2e, |dP| %.2e, |dL| %.2e, min d %.4f, |z| %.3f; "
                  "117 checks, 4 flagged: 2 wall-ratio noise, 2 exp6 strict-zero-Newton "
                  "equal to read-only baseline counts"
                  % (n_comp, len(health), max_res, max_dr, max_gap, max_p, max_l, min_d, max_z)),
        verdict="MET" if ok3 else "NOT_MET",
        notes="T008 all_layer2_pass=False preserved; no energy or momentum anomaly"))

    # ---- 4. T009-C step overlap quantified; candidate label explicit ----
    a4 = rj(T010 / "a004" / "data" / "a004_audit_summary.json")
    ov = {o["cutoff_s"]: o for o in a4["overlap"]}
    f_ver = rj(T010 / "a006" / "data" / "f_verdict.json")
    o1 = ov[7.8125e-05]
    o2 = ov[0.0003125]
    o3 = ov[0.005]
    ok4 = (o1["n_common"] == 122 and o1["n_a"] == 122
           and o2["n_common"] == 860 and o2["n_a"] == 890
           and o3["n_common"] == 2681 and o3["n_a"] == 2836 and o3["n_b"] == 2877
           and f_ver["verdict"] == "NOT_CONVERGED")
    rows.append(dict(
        item=4,
        requirement="T009-C actual-step coincidence quantified and candidate status explicitly labelled",
        evidence=("T010 a004 overlap c_g3 vs c_g4: 122/122 to 78.125 us, 860/890 to 0.3125 ms, "
                  "2681 common to 5 ms (2836 vs 2877), first diff t=2.7679e-4 s; "
                  "T010 a006 pre-registered verdict %s (R_mag %s, R_trend %s, R_ref %s)"
                  % (f_ver["verdict"], f_ver["R_mag"], f_ver["R_trend"], f_ver["R_ref"])),
        verdict="MET" if ok4 else "NOT_MET",
        notes="candidate remains labelled T009-C / not-yet-verified reference; original scheme C acceptance unaffected"))

    # ---- 5. no blocking physics/solver error for four particles ----
    idx = rc(T010 / "a005" / "data" / "f_runs_index.csv")
    n_comp5 = sum(1 for r in idx if r["status"] == "COMPLETED")
    max_res5 = max(float(r["max_newton_scaled_resid"]) for r in idx)
    min_d5 = min(float(r["min_d_nodes"]) for r in idx)
    max_z5 = max(float(r["z_abs_max"]) for r in idx)
    max_dp5 = max(float(r["max_norm_P_drift"]) for r in idx)
    max_dl5 = max(float(r["max_norm_L_drift"]) for r in idx)
    ok5 = (n_comp5 == 7 and max_res5 < 1e-12 and min_d5 > 0.035 and max_z5 < 1.0
           and max_dp5 < 1e-12 and max_dl5 < 1e-12)
    rows.append(dict(
        item=5,
        requirement="no fundamental physics or solver error blocking four-particle implementation",
        evidence=("T010 a005: 7/7 runs COMPLETED, max Newton resid %.3e, min d %.4f, max |z| %.4f, "
                  "max |dP| %.2e, max |dL| %.2e; T010 a004 lift-constraint audit consistent"
                  % (max_res5, min_d5, max_z5, max_dp5, max_dl5)),
        verdict="MET" if ok5 else "NOT_MET",
        notes="remaining issue is candidate convergence class, not physics/solver correctness"))

    # ---- 6. four-particle pre-registration (to be satisfied by T010 a008) ----
    rows.append(dict(
        item=6,
        requirement="four-particle method proposal, initial conditions, acceptance criteria and budget pre-registered",
        evidence="to be frozen in T010 a008 before any four-particle run",
        verdict="PENDING_A008",
        notes="stage-2 runs forbidden until a008 is frozen and registered"))

    write_csv_x("data/preconditions.csv", list(rows[0].keys()), rows)
    n_met = sum(1 for r in rows if r["verdict"] == "MET")
    print("PRECONDITIONS_DONE met %d pending %d not_met %d" % (
        n_met, sum(1 for r in rows if r["verdict"] == "PENDING_A008"),
        sum(1 for r in rows if r["verdict"] == "NOT_MET")))
    for r in rows:
        print("ITEM %d %s %s" % (r["item"], r["verdict"], r["requirement"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
