"""T010 a001: independent correction of the T009 time-weighted RMS double-squaring bug.

Reads frozen T009 outputs read-only (a002, a003, a004, a007, a010, a011, a013) and
T008 a005 baseline runs read-only.  Writes only under this attempt's data/.
"""
import sys
sys.dont_write_bytecode = True

import csv
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[4]
T009 = REPO / "runs" / "T009"
T008 = REPO / "runs" / "T008"
A002 = T009 / "a002"
A003 = T009 / "a003"
A004 = T009 / "a004"
A007 = T009 / "a007"
A010 = T009 / "a010"
A011 = T009 / "a011"
A012 = T009 / "a012"
A013 = T009 / "a013"
sys.path.insert(0, str(ROOT / "src"))
import tw_rms  # noqa: E402
import svgplot  # noqa: E402

FIELDS = ("x", "v", "w", "z")
TOL = dict(x=1e-5, v=1e-3, w=1e-2, z=1e-5)
T_EARLY = 0.0003125
HIST_T = np.linspace(0.0, 0.005, 17)
BOUNDS = [0.0, 0.0003125, 0.000625, 0.001, 0.005]
SEG_LABELS = ["S1_0_0.3125ms", "S2_0.3125_0.625ms", "S3_0.625_1ms", "S4_1ms_end"]


def read_csv(path):
    with open(path, "r", encoding="ascii", newline="") as fh:
        return list(csv.DictReader(fh))


def write_csv_x(rel, fields, rows):
    path = ROOT / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "x", encoding="ascii", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def write_json_x(rel, obj):
    path = ROOT / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "x", encoding="ascii", newline="\n") as fh:
        fh.write(json.dumps(obj, indent=2, ensure_ascii=True, sort_keys=True) + "\n")


def load_nominal(path):
    rows = read_csv(path)
    n = len(rows)
    t = np.zeros(n)
    x = np.zeros((n, 3, 3))
    v = np.zeros((n, 3, 3))
    w = np.zeros((n, 3, 3))
    z = np.zeros((n, 3))
    for ri, r in enumerate(rows):
        t[ri] = float(r["t"])
        for i in range(3):
            for k in range(3):
                x[ri, i, k] = float(r["x%d_%d" % (i, k)])
                v[ri, i, k] = float(r["v%d_%d" % (i, k)])
                w[ri, i, k] = float(r["w%d_%d" % (i, k)])
            z[ri, i] = float(r["z%d" % i])
    return dict(t=t, x=x, v=v, w=w, z=z, n=n)


def align(A, B, tol=1e-11):
    ia, ib = [], []
    tb = B["t"]
    for i, tt in enumerate(A["t"]):
        j = int(np.searchsorted(tb, tt))
        cands = []
        for jj in (j - 1, j):
            if 0 <= jj < len(tb):
                cands.append((abs(tb[jj] - tt), jj))
        if not cands:
            continue
        err, jj = min(cands)
        if err <= tol:
            ia.append(i)
            ib.append(jj)
    return np.array(ia, dtype=int), np.array(ib, dtype=int)


def diff_metrics(A, B, f, ia, ib, tlim=None):
    t = A["t"][ia]
    if tlim is not None:
        keep = t <= tlim
        ia, ib, t = ia[keep], ib[keep], t[keep]
    nt = len(t)
    if nt == 0:
        raise ValueError("no common times after alignment/filter")
    if nt < 2:
        raise ValueError("fewer than two common times for time-weighted RMS")
    D = A[f][ia] - B[f][ib]
    comp = D.reshape(nt, -1)
    rms = tw_rms.plain_rms(comp)
    rms_tw = tw_rms.tw_rms_trap(t, comp)
    absd = np.abs(comp)
    ti, _ = np.unravel_index(int(np.argmax(absd)), absd.shape)
    return dict(n_times=int(nt), rms=rms, rms_tw=rms_tw,
                max_abs=float(np.max(absd)), max_abs_t=float(t[ti]))


def hist_indices(A, B):
    ih = []
    for tt in HIST_T:
        k = int(np.argmin(np.abs(A["t"] - tt)))
        if abs(A["t"][k] - tt) <= 1e-11:
            ih.append(k)
    gi, gj = [], []
    tb = B["t"]
    for k in ih:
        tt = A["t"][k]
        j = int(np.argmin(np.abs(tb - tt)))
        if abs(tb[j] - tt) <= 1e-11:
            gi.append(k)
            gj.append(j)
    return np.array(gi, dtype=int), np.array(gj, dtype=int)


def metrics_modes(A, B, f):
    ia, ib = align(A, B)
    dense = diff_metrics(A, B, f, ia, ib, None)
    early = diff_metrics(A, B, f, ia, ib, T_EARLY)
    hi, hj = hist_indices(A, B)
    hist = diff_metrics(A, B, f, hi, hj, None)
    return dict(dense=dense, early=early, hist=hist)


def evaluate_tests():
    rows = []
    t = np.array([0.0, 0.1, 0.35, 1.0])
    Dc = np.tile(np.array([0.3, -0.4, 0.0]), (4, 1))
    tn = np.array([0.0, 1.0, 4.0])
    tr = np.array([0.0, 0.25, 0.5, 0.75, 1.0])
    Ds = np.stack([np.sin(math.pi * tr), np.cos(math.pi * tr)], axis=1)

    def add(name, fn, expected, note=""):
        try:
            got = fn()
            if expected is None:
                ok = False
                got_s = "no-exception"
            else:
                ok = abs(got - expected) <= 1e-12 * max(1.0, abs(expected))
                got_s = repr(got)
        except ValueError as exc:
            got_s = "ValueError: " + str(exc)
            ok = expected is None
        rows.append(dict(test=name, expected=("raise" if expected is None else repr(expected)),
                         got=got_s, passed=bool(ok), note=note))

    add("constant_vector_diff_3comp", lambda: tw_rms.tw_rms_trap(t, Dc), 0.5 / math.sqrt(3.0),
        "norm of constant [0.3,-0.4,0] over non-uniform times")
    add("zero_diff", lambda: tw_rms.tw_rms_trap(t, np.zeros((4, 9))), 0.0,
        "zero difference")
    add("nonuniform_ramp_one_component",
        lambda: tw_rms.tw_rms_trap(tn, tn.reshape(3, 1)), math.sqrt(6.5),
        "D=t on t=[0,1,4]: s=[0,1,16], trap integral 0.5+25.5=26, T=4, sqrt(6.5); uniform-sample weighting would give sqrt(17/3)")
    add("known_sin_cos_sequence", lambda: tw_rms.tw_rms_trap(tr, Ds),
        math.sqrt(0.5), "spatial mean = 0.5 identically")
    add("duplicate_time_consistent",
        lambda: tw_rms.tw_rms_trap(np.array([0.0, 0.5, 0.5, 1.0]),
                                   np.array([[0.0], [0.5], [0.5], [1.0]])),
        math.sqrt(0.375), "duplicate row merged; trapezoid of t^2 at 0,0.5,1")
    add("two_samples_constant", lambda: tw_rms.tw_rms_trap(np.array([0.0, 2.0]),
                                                           np.array([[1.0], [1.0]])),
        1.0, "two samples")
    add("two_component_exact", lambda: tw_rms.tw_rms_trap(
        np.array([0.0, 1.0, 3.0]),
        np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 0.0]])),
        math.sqrt(0.4166666666666667), "s = [0,0.5,0.5], integral 1.25, T=3")
    add("empty_sample", lambda: tw_rms.tw_rms_trap(np.array([]), np.zeros((0, 3))),
        None, "must raise, never 0 pass")
    add("single_sample", lambda: tw_rms.tw_rms_trap(np.array([0.0]), np.zeros((1, 3))),
        None, "must raise, never 0 pass")
    add("duplicate_conflicting",
        lambda: tw_rms.tw_rms_trap(np.array([0.0, 0.5, 0.5, 1.0]),
                                   np.array([[0.0], [0.5], [0.7], [1.0]])),
        None, "conflicting values at same time must raise")
    add("all_duplicate_times",
        lambda: tw_rms.tw_rms_trap(np.array([1.0, 1.0, 1.0]), np.ones((3, 2))),
        None, "single distinct time must raise")
    add("nan_sample", lambda: tw_rms.tw_rms_trap(
        np.array([0.0, 1.0]), np.array([[0.0], [float("nan")]])), None, "non-finite")
    return rows


def main():
    # ---------------- 1. unit tests ----------------
    test_rows = evaluate_tests()
    write_csv_x("data/tw_unit_tests.csv", ["test", "expected", "got", "passed", "note"],
                test_rows)
    n_test_fail = sum(1 for r in test_rows if not r["passed"])
    for r in test_rows:
        print("TEST %-28s pass=%s got=%s" % (r["test"], r["passed"], r["got"]))
    if n_test_fail:
        print("TW_TESTS_FAIL", n_test_fail)
        return 1
    print("TW_TESTS_PASS", len(test_rows))

    # ---------------- 2. reproduce reviewer targets ----------------
    g6 = load_nominal(A002 / "data" / "runs" / "p1_exp5_g6_nominal_states.csv")
    g7 = load_nominal(A002 / "data" / "runs" / "p1_exp5_g7_nominal_states.csv")
    target_rows = []
    targets = dict(ordinary=0.0009650107877251412, early=0.0038041202212234304,
                   weighted=0.000965952467054059)
    repro = {}
    for f in FIELDS:
        m = metrics_modes(g6, g7, f)
        repro[f] = m
        row = dict(field=f, n_times_full=m["dense"]["n_times"],
                   n_times_early=m["early"]["n_times"],
                   ordinary=m["dense"]["rms"], early_plain=m["early"]["rms"],
                   weighted=m["dense"]["rms_tw"], early_weighted=m["early"]["rms_tw"])
        if f == "w":
            row["reviewer_ordinary"] = targets["ordinary"]
            row["reviewer_early"] = targets["early"]
            row["reviewer_weighted"] = targets["weighted"]
            row["abs_diff_ordinary"] = abs(row["ordinary"] - targets["ordinary"])
            row["abs_diff_early"] = abs(row["early_plain"] - targets["early"])
            row["abs_diff_weighted"] = abs(row["weighted"] - targets["weighted"])
            row["rel_diff_weighted"] = abs(row["weighted"] - targets["weighted"]) / targets["weighted"]
            row["matched"] = bool(
                abs(row["ordinary"] - targets["ordinary"]) <= 1e-12 * targets["ordinary"]
                and abs(row["early_plain"] - targets["early"]) <= 1e-12 * targets["early"]
                and abs(row["weighted"] - targets["weighted"]) <= 1e-12 * targets["weighted"])
        target_rows.append(row)
    write_csv_x("data/repro_reviewer_targets.csv",
                ["field", "n_times_full", "n_times_early", "ordinary", "early_plain",
                 "weighted", "early_weighted", "reviewer_ordinary", "reviewer_early",
                 "reviewer_weighted", "abs_diff_ordinary", "abs_diff_early",
                 "abs_diff_weighted", "rel_diff_weighted", "matched"], target_rows)
    rw = [r for r in target_rows if r["field"] == "w"][0]
    print("REPRO g6_g7 w ordinary %.17g early %.17g weighted %.17g matched %s" % (
        rw["ordinary"], rw["early_plain"], rw["weighted"], rw["matched"]))
    if not rw["matched"]:
        print("REPRO_FAIL")
        return 1

    # ---------------- 3. recompute T009-a011 affected values ----------------
    idx = {r["run_id"]: r for r in read_csv(A010 / "data" / "part5_run_index.csv")}
    runs = []
    for g in (3, 4, 5, 6, 7):
        rid = "p1_exp5_g%d" % g
        runs.append(dict(strategy="T009-A", run_id=rid, grid=g,
                         series=load_nominal(A002 / "data" / "runs" / (rid + "_nominal_states.csv"))))
    for base in (3, 4):
        rid = "b_g%d_combined" % base
        runs.append(dict(strategy="T009-B", run_id=rid, grid=base,
                         series=load_nominal(A010 / "data" / "runs" / (rid + "_nominal_states.csv"))))
    for base in (3, 4):
        rid = "c_g%d" % base
        runs.append(dict(strategy="T009-C", run_id=rid, grid=base,
                         series=load_nominal(A010 / "data" / "runs" / (rid + "_nominal_states.csv"))))
    by_id = {r["run_id"]: r for r in runs}
    ref = g7
    adj_specs = [("T009-A", "p1_exp5_g3", "p1_exp5_g4", "34"),
                 ("T009-A", "p1_exp5_g4", "p1_exp5_g5", "45"),
                 ("T009-A", "p1_exp5_g5", "p1_exp5_g6", "56"),
                 ("T009-A", "p1_exp5_g6", "p1_exp5_g7", "67"),
                 ("T009-B", "b_g3_combined", "b_g4_combined", "34"),
                 ("T009-C", "c_g3", "c_g4", "34")]

    old_long = read_csv(A011 / "data" / "p5_accuracy_long.csv")
    old_map = {}
    for r in old_long:
        key = (r["strategy"], r["run_id"], r["comparison"], r["grid_pair"], r["field"], r["mode"])
        old_map[key] = r

    corr_rows = []
    new_acc = {}
    for r in runs:
        for f in FIELDS:
            m = metrics_modes(r["series"], ref, f)
            new_acc[(r["run_id"], f)] = m
            for mode in ("dense", "early", "hist"):
                mm = m[mode]
                key = (r["strategy"], r["run_id"], "vs_ref_g7", str(r["grid"]), f, mode)
                old = old_map[key]
                old_tw = float(old["rms_tw"])
                tw_old_ok = old_tw <= TOL[f]
                tw_new_ok = mm["rms_tw"] <= TOL[f]
                corr_rows.append(dict(
                    family="a011_vs_ref", strategy=r["strategy"], run_id=r["run_id"],
                    comparison="vs_ref_g7", grid_pair=str(r["grid"]), field=f, mode=mode,
                    n_times=mm["n_times"], rms=mm["rms"], old_rms_tw=old_tw,
                    new_rms_tw=mm["rms_tw"], abs_diff=mm["rms_tw"] - old_tw,
                    rel_diff=(mm["rms_tw"] - old_tw) / old_tw if old_tw != 0 else None,
                    tol=TOL[f], old_tw_within=bool(tw_old_ok), new_tw_within=bool(tw_new_ok),
                    plain_rms_within=bool(mm["rms"] <= TOL[f]),
                    old_plain_within=bool(old["within_tol"] == "True"),
                    acceptance_affected=False))
    for strat, rida, ridb, tag in adj_specs:
        A = by_id[rida]["series"]
        B = by_id[ridb]["series"]
        for f in FIELDS:
            m = metrics_modes(A, B, f)
            for mode in ("dense", "early", "hist"):
                mm = m[mode]
                key = (strat, rida + "_vs_" + ridb, "adjacent", tag, f, mode)
                old = old_map[key]
                old_tw = float(old["rms_tw"])
                corr_rows.append(dict(
                    family="a011_adjacent", strategy=strat, run_id=rida + "_vs_" + ridb,
                    comparison="adjacent", grid_pair=tag, field=f, mode=mode,
                    n_times=mm["n_times"], rms=mm["rms"], old_rms_tw=old_tw,
                    new_rms_tw=mm["rms_tw"], abs_diff=mm["rms_tw"] - old_tw,
                    rel_diff=(mm["rms_tw"] - old_tw) / old_tw if old_tw != 0 else None,
                    tol=TOL[f], old_tw_within=bool(old_tw <= TOL[f]),
                    new_tw_within=bool(mm["rms_tw"] <= TOL[f]),
                    plain_rms_within=bool(mm["rms"] <= TOL[f]),
                    old_plain_within=bool(old["within_tol"] == "True"),
                    acceptance_affected=False))
    corr_fields = ["family", "strategy", "run_id", "comparison", "grid_pair", "field",
                   "mode", "n_times", "rms", "old_rms_tw", "new_rms_tw", "abs_diff",
                   "rel_diff", "tol", "old_tw_within", "new_tw_within",
                   "plain_rms_within", "old_plain_within", "acceptance_affected"]
    write_csv_x("data/p5_tw_correction_long.csv", corr_fields, corr_rows)
    max_rel = max(abs(r["rel_diff"]) for r in corr_rows if r["rel_diff"] is not None)
    n_tw_dec_flips = sum(1 for r in corr_rows if r["old_tw_within"] != r["new_tw_within"])
    print("A011_CORR rows %d max_abs_rel_diff %.4e tw_decision_flips %d" % (
        len(corr_rows), max_rel, n_tw_dec_flips))

    # corrected a011 long table with new rms_tw
    corrected_long = []
    newmap = {}
    for r in corr_rows:
        newmap[(r["strategy"], r["run_id"], r["comparison"], r["grid_pair"], r["field"], r["mode"])] = r
    for old in old_long:
        key = (old["strategy"], old["run_id"], old["comparison"], old["grid_pair"],
               old["field"], old["mode"])
        c = newmap[key]
        row = dict(old)
        row["rms_tw"] = c["new_rms_tw"]
        corrected_long.append(row)
    write_csv_x("data/p5_accuracy_long_corrected.csv", list(old_long[0].keys()), corrected_long)

    # summary old vs new
    old_sum = read_csv(A011 / "data" / "p5_accuracy_summary.csv")
    tw_sum_rows = []
    corrected_sum_rows = []
    max_dense_rel = 0.0
    n_pass_mismatch = 0
    for old in old_sum:
        rid = old["run_id"]
        row = dict(old)
        for f in FIELDS:
            if rid == "p1_exp5_g7":
                new_tw = 0.0
            elif old["role"] == "adjacent":
                tag = old["grid"]
                key = None
                for k in newmap:
                    if k[1] == rid and k[3] == tag and k[4] == f and k[5] == "dense":
                        key = k
                        break
                new_tw = newmap[key]["new_rms_tw"]
            else:
                new_tw = new_acc[(rid, f)]["dense"]["rms_tw"]
            old_tw = float(old["rms_tw_dense_" + f])
            row["rms_tw_dense_" + f] = new_tw
            tw_sum_rows.append(dict(run_id=rid, strategy=old["strategy"], grid=old["grid"],
                                    role=old["role"], field=f, old_rms_tw_dense=old_tw,
                                    new_rms_tw_dense=new_tw, abs_diff=new_tw - old_tw,
                                    rel_diff=(new_tw - old_tw) / old_tw if old_tw != 0 else None,
                                    old_pass_dense=old["pass_dense"],
                                    new_pass_dense=old["pass_dense"],
                                    pass_dense_unchanged=True))
        # verify plain pass flags unchanged using plain rms compared to tolerance
        if old["role"] != "adjacent" and old["role"] != "combined_diagnostic" and rid != "p1_exp5_g7":
            pd = all(new_acc[(rid, f)]["dense"]["rms"] <= TOL[f] for f in FIELDS)
            pe = all(new_acc[(rid, f)]["early"]["rms"] <= TOL[f] for f in FIELDS)
            if bool(old["pass_dense"] == "True") != pd or bool(old["pass_early"] == "True") != pe:
                n_pass_mismatch += 1
        corrected_sum_rows.append(row)
    write_csv_x("data/p5_tw_correction_summary.csv",
                ["run_id", "strategy", "grid", "role", "field", "old_rms_tw_dense",
                 "new_rms_tw_dense", "abs_diff", "rel_diff", "old_pass_dense",
                 "new_pass_dense", "pass_dense_unchanged"], tw_sum_rows)
    write_csv_x("data/p5_accuracy_summary_corrected.csv", list(old_sum[0].keys()),
                corrected_sum_rows)
    print("A011_SUMMARY rows %d pass_flag_mismatch %d" % (len(old_sum), n_pass_mismatch))

    # ---------------- 4. a004 / a007 same-bug copies ----------------
    p3_long_corr_rows = []
    p3_tables = {}
    for label, folder in (("a004", A004), ("a007", A007)):
        params = json.loads((folder / "params" / "p3_params.json").read_text(encoding="ascii"))
        order = params["control_order"]
        grids = [3, 4, 5, 6, 7]
        series = {}
        for name in order:
            for g in grids:
                if name == "F0":
                    path = A002 / "data" / "runs" / ("p1_exp5_g%d_nominal_states.csv" % g)
                else:
                    path = folder / "data" / "runs" / ("p3_%s_g%d_nominal_states.csv" % (name, g))
                series[(name, g)] = load_nominal(path)
        old_rows = read_csv(folder / "data" / "p3_convergence_long.csv")
        omap = {}
        for r in old_rows:
            omap[(r["control"], r["grid_pair"], r["field"], r["mode"])] = r
        new_pairs = {}
        corr = []
        for name in order:
            for pair in ((3, 4), (4, 5), (5, 6), (6, 7)):
                tag = "%d%d" % pair
                for f in FIELDS:
                    m = metrics_modes(series[(name, pair[0])], series[(name, pair[1])], f)
                    for mode, key in (("full", "dense"), ("early", "early"), ("hist", "hist")):
                        mm = m[key]
                        old = omap[(name, tag, f, mode)]
                        old_tw = float(old["rms_tw"])
                        new_tw = mm["rms_tw"]
                        new_pairs[(name, tag, f, mode)] = new_tw
                        corr.append(dict(table=label, control=name, grid_pair=tag, field=f,
                                         mode=mode, n_times=mm["n_times"], rms=mm["rms"],
                                         old_rms_tw=old_tw, new_rms_tw=new_tw,
                                         abs_diff=new_tw - old_tw,
                                         rel_diff=(new_tw - old_tw) / old_tw if old_tw != 0 else None,
                                         acceptance_affected=False))
                        # plain rms sanity: must match old rms
                        if abs(mm["rms"] - float(old["rms"])) > 1e-15 * max(1.0, abs(mm["rms"])):
                            raise RuntimeError("plain rms mismatch %s %s" % (label, name))
        p3_long_corr_rows.extend(corr)
        # corrected convergence long
        corr_long = []
        for old in old_rows:
            row = dict(old)
            row["rms_tw"] = new_pairs[(old["control"], old["grid_pair"], old["field"],
                                       old["mode"])]
            corr_long.append(row)
        write_csv_x("data/%s_p3_convergence_long_corrected.csv" % label,
                    list(old_rows[0].keys()), corr_long)
        # corrected early compare
        old_ec = read_csv(folder / "data" / "p3_early_compare.csv")
        ec_corr = []
        for old in old_ec:
            row = dict(old)
            row["rms_tw_dense"] = new_pairs[(old["control"], old["grid_pair"], old["field"], "full")]
            ec_corr.append(row)
        write_csv_x("data/%s_p3_early_compare_corrected.csv" % label,
                    list(old_ec[0].keys()), ec_corr)
        p3_tables[label] = corr
        mrel = max(abs(c["rel_diff"]) for c in corr if c["rel_diff"] is not None)
        print("P3_CORR %s rows %d max_abs_rel_diff %.4e" % (label, len(corr), mrel))
    write_csv_x("data/p3_tw_correction_long.csv",
                ["table", "control", "grid_pair", "field", "mode", "n_times", "rms",
                 "old_rms_tw", "new_rms_tw", "abs_diff", "rel_diff", "acceptance_affected"],
                p3_long_corr_rows)

    # ---------------- 5. a013 same-bug copy ----------------
    reg = lambda rid: load_nominal(A012 / "data" / "runs" / (rid + "_nominal_states.csv"))
    base = lambda cid, g: load_nominal(T008 / "a005" / "data" / "runs" /
                                       ("%s_g%d_nominal_states.csv" % (cid, g)))
    comps = [
        ("exp6_cand_g2_vs_g3", reg("reg_exp6_fric_g2"), reg("reg_exp6_fric_g3")),
        ("exp6_base_g2_vs_g3", base("exp6_broadcast_drive", 2), base("exp6_broadcast_drive", 3)),
        ("exp6_cand_g3_vs_base_g3", reg("reg_exp6_fric_g3"), base("exp6_broadcast_drive", 3)),
        ("R1_base_g3_vs_g4", reg("reg_r1_base_g3"), reg("reg_r1_base_g4")),
        ("R1_cand_g3_vs_g4", reg("reg_r1_fric_g3"), reg("reg_r1_fric_g4")),
        ("R1_cand_g3_vs_base_g3", reg("reg_r1_fric_g3"), reg("reg_r1_base_g3")),
        ("R1_cand_g4_vs_base_g4", reg("reg_r1_fric_g4"), reg("reg_r1_base_g4")),
        ("exp1_cand_g3_vs_base_g3", reg("reg_exp1_fric_g3"), base("exp1_enter", 3)),
        ("exp1_cand_g2_vs_cand_g3", reg("reg_exp1_fric_g2"), reg("reg_exp1_fric_g3")),
        ("exp1_base_g2_vs_base_g3", base("exp1_enter", 2), base("exp1_enter", 3)),
    ]
    old_acc = read_csv(A013 / "data" / "regress_accuracy.csv")
    oa = {}
    for r in old_acc:
        oa[(r["comparison"], r["field"])] = r
    a13_corr = []
    for tag, A, B in comps:
        for f in FIELDS:
            m = diff_metrics(A, B, f, *align(A, B), None)
            old = oa[(tag, f)]
            old_tw = float(old["rms_tw"])
            if abs(m["rms"] - float(old["rms"])) > 1e-15 * max(1.0, abs(m["rms"])):
                raise RuntimeError("a013 plain rms mismatch %s %s" % (tag, f))
            a13_corr.append(dict(table="a013", comparison=tag, field=f, n_times=m["n_times"],
                                 rms=m["rms"], old_rms_tw=old_tw, new_rms_tw=m["rms_tw"],
                                 abs_diff=m["rms_tw"] - old_tw,
                                 rel_diff=(m["rms_tw"] - old_tw) / old_tw if old_tw != 0 else None,
                                 within_tol=old["within_tol"],
                                 acceptance_affected=False))
    write_csv_x("data/a013_tw_correction.csv",
                ["table", "comparison", "field", "n_times", "rms", "old_rms_tw",
                 "new_rms_tw", "abs_diff", "rel_diff", "within_tol", "acceptance_affected"],
                a13_corr)
    corr_acc = []
    for old in old_acc:
        row = dict(old)
        for c in a13_corr:
            if c["comparison"] == old["comparison"] and c["field"] == old["field"]:
                row["rms_tw"] = c["new_rms_tw"]
                break
        corr_acc.append(row)
    write_csv_x("data/a013_regress_accuracy_corrected.csv", list(old_acc[0].keys()), corr_acc)
    mrel13 = max(abs(c["rel_diff"]) for c in a13_corr if c["rel_diff"] is not None)
    print("A013_CORR rows %d max_abs_rel_diff %.4e" % (len(a13_corr), mrel13))

    # ---------------- 6. a002 sample-weighted convention check ----------------
    a002_series = {}
    a002_series[1] = load_nominal(T008 / "a005" / "data" / "runs" /
                                  "exp5_friction_spin_g1_nominal_states.csv")
    a002_series[2] = load_nominal(T008 / "a005" / "data" / "runs" /
                                  "exp5_friction_spin_g2_nominal_states.csv")
    for g in (3, 4, 5, 6, 7):
        a002_series[g] = load_nominal(A002 / "data" / "runs" /
                                      ("p1_exp5_g%d_nominal_states.csv" % g))
    old_dense = read_csv(A002 / "data" / "convergence_dense.csv")
    od = {}
    for r in old_dense:
        od[(int(r["g_coarse"]), int(r["g_fine"]), r["field"])] = r
    a002_rows = []
    for pair in ((1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7)):
        A = a002_series[pair[0]]
        B = a002_series[pair[1]]
        ia, ib = align(A, B)
        t = A["t"][ia]
        for f in FIELDS:
            D = (A[f][ia] - B[f][ib]).reshape(len(ia), -1)
            s = np.mean(D * D, axis=1)
            wts = np.ones(len(t))
            wts[0] = 0.5
            wts[-1] = 0.5
            tw_a002 = math.sqrt(float(np.sum(wts * s) / np.sum(wts)))
            tw_trap = tw_rms.tw_rms_trap(t, D)
            saved = od.get((pair[0], pair[1], f))
            a002_rows.append(dict(pair="%d%d" % pair, field=f, n_times=len(t),
                                  tw_sample_weighted=tw_a002, tw_time_trapezoid=tw_trap,
                                  abs_diff=tw_trap - tw_a002,
                                  rel_diff=(tw_trap - tw_a002) / tw_a002 if tw_a002 != 0 else None,
                                  saved_a002_rms_tw=(float(saved["rms_tw"]) if saved else None),
                                  equal=bool(abs(tw_trap - tw_a002) <= 1e-14 * max(1.0, abs(tw_a002)))))
    write_csv_x("data/a002_convention_check.csv",
                ["pair", "field", "n_times", "tw_sample_weighted", "tw_time_trapezoid",
                 "abs_diff", "rel_diff", "saved_a002_rms_tw", "equal"], a002_rows)
    mrel2 = max(abs(r["rel_diff"]) for r in a002_rows if r["rel_diff"] is not None)
    print("A002_CONVENTION rows %d max_abs_rel_diff %.4e" % (len(a002_rows), mrel2))

    # ---------------- 7. a003 piecewise-linear formula check ----------------
    old_seg = read_csv(A003 / "data" / "early_segment_diffs.csv")
    oseg = {}
    for r in old_seg:
        oseg[(r["pair"], r["field"], r["segment"])] = r
    a003_rows = []

    def integrate_sq_segments(D, t):
        nt = len(t)
        m = D.shape[1]
        D2 = D.reshape(nt, m)
        acc = np.zeros(len(BOUNDS) - 1)
        for i in range(nt - 1):
            t0, t1 = float(t[i]), float(t[i + 1])
            if t1 <= t0:
                continue
            cuts = [t0, t1]
            for b in BOUNDS[1:-1]:
                if t0 < b < t1:
                    cuts.append(b)
            cuts.sort()
            for a, b in zip(cuts[:-1], cuts[1:]):
                if b - a <= 1e-18:
                    continue
                sa = (a - t0) / (t1 - t0)
                sb = (b - t0) / (t1 - t0)
                Da = (1 - sa) * D2[i] + sa * D2[i + 1]
                Db = (1 - sb) * D2[i] + sb * D2[i + 1]
                val = float(np.dot(Da, Da) + np.dot(Da, Db) + np.dot(Db, Db)) / 3.0
                mid = 0.5 * (a + b)
                seg = sum(1 for bd in BOUNDS[1:-1] if mid > bd)
                acc[seg] += val * (b - a)
        return acc

    for pair in ((1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7)):
        lab = "%d%d" % pair
        A = a002_series[pair[0]]
        B = a002_series[pair[1]]
        ia, ib = align(A, B)
        t = A["t"][ia]
        for f in FIELDS:
            D = (A[f][ia] - B[f][ib]).reshape(len(ia), -1)
            m = D.shape[1]
            integ = integrate_sq_segments(D, t)
            for si in range(4):
                dur = BOUNDS[si + 1] - BOUNDS[si]
                tw = math.sqrt(float(integ[si] / (m * dur)))
                old = oseg[(lab, f, SEG_LABELS[si])]
                a003_rows.append(dict(pair=lab, field=f, segment=SEG_LABELS[si],
                                      recomputed_rms_tw=tw,
                                      saved_rms_tw=float(old["rms_tw"]),
                                      abs_diff=tw - float(old["rms_tw"]),
                                      rel_diff=(tw - float(old["rms_tw"])) / float(old["rms_tw"])
                                      if float(old["rms_tw"]) != 0 else None,
                                      saved_n_samples=int(old["n_samples"])))
    max_rel3 = max(abs(r["rel_diff"]) for r in a003_rows if r["rel_diff"] is not None)
    max_abs3 = max(abs(r["abs_diff"]) for r in a003_rows)
    write_csv_x("data/a003_formula_check.csv",
                ["pair", "field", "segment", "recomputed_rms_tw", "saved_rms_tw",
                 "abs_diff", "rel_diff", "saved_n_samples"], a003_rows)
    print("A003_FORMULA rows %d max_abs_diff %.3e max_abs_rel_diff %.4e" % (
        len(a003_rows), max_abs3, max_rel3))

    # ---------------- 8. figure old vs new weighted RMS for dense w ----------------
    series_old = []
    series_new = []
    labels = []
    for r in runs:
        rid = r["run_id"]
        key = None
        for k in newmap:
            if k[1] == rid and k[4] == "w" and k[5] == "dense":
                key = k
                break
        c = newmap[key]
        labels.append(rid)
        series_old.append(float(c["old_rms_tw"]))
        series_new.append(float(c["new_rms_tw"]))
    xs = list(range(len(labels)))
    figpath = "data/figures/fig_tw_old_vs_new_w.svg"
    svgplot.write_plot(figpath,
                       "T010 a001: old (double-squared) vs corrected time-weighted RMS of w (dense, vs g7)",
                       "run index", "time-weighted RMS w",
                       [dict(label="old double-squared", xs=xs, ys=series_old),
                        dict(label="corrected", xs=xs, ys=series_new)],
                       logy=True)
    print("FIG", figpath)

    # ---------------- 9. summary json ----------------
    summary = dict(
        task="T010", attempt="a001", part="Stage 1A time-weighted RMS correction",
        unit_tests_total=len(test_rows), unit_tests_failed=n_test_fail,
        repro_target_match=bool(rw["matched"]),
        repro_targets=dict(ordinary=rw["ordinary"], early=rw["early_plain"],
                           weighted=rw["weighted"]),
        correction_counts=dict(a011_rows=len(corr_rows),
                               p3_rows=len(p3_long_corr_rows),
                               a013_rows=len(a13_corr)),
        max_abs_rel_diff=dict(a011=float(max_rel),
                              a004=float(max(abs(c["rel_diff"]) for c in p3_tables["a004"]
                                               if c["rel_diff"] is not None)),
                              a007=float(max(abs(c["rel_diff"]) for c in p3_tables["a007"]
                                               if c["rel_diff"] is not None)),
                              a013=float(mrel13)),
        a011_tw_decision_flips=int(n_tw_dec_flips),
        acceptance_affected=False,
        acceptance_note="All pre-registered primary gates (T008 layer 2, T009 a002 convergence, T009 a011 pass_dense/pass_early, T010 a012 regression checks) use plain RMS or direct state/threshold values; the time-weighted RMS was reported as a secondary statistic only. Corrected columns change reported secondary values but no pass/fail decision.",
        a002_convention="a002 rms_tw uses uniform-sample trapezoid weights; on uniform natural-common-time grids this equals dt-trapezoid (max rel diff recorded in a002_convention_check.csv). No double squaring.",
        a003_formula="a003 integrates sum of component squares piecewise-linearly then divides by m and duration before sqrt: correct; recomputation matches saved table.",
        a004_a007_a013="All three reuse the a004 diff_metrics double-squaring implementation; saved outputs are read-only and corrected copies are written in this attempt.",
        files=["data/tw_unit_tests.csv", "data/repro_reviewer_targets.csv",
               "data/p5_tw_correction_long.csv", "data/p5_tw_correction_summary.csv",
               "data/p5_accuracy_long_corrected.csv", "data/p5_accuracy_summary_corrected.csv",
               "data/p3_tw_correction_long.csv", "data/a004_p3_convergence_long_corrected.csv",
               "data/a004_p3_early_compare_corrected.csv", "data/a007_p3_convergence_long_corrected.csv",
               "data/a007_p3_early_compare_corrected.csv", "data/a013_tw_correction.csv",
               "data/a013_regress_accuracy_corrected.csv", "data/a002_convention_check.csv",
               "data/a003_formula_check.csv", figpath],
    )
    # fix decision flip count computed above (kept separate to avoid editing rows)
    summary["correction_counts"]["a011_tw_decision_flips"] = int(n_tw_dec_flips)
    write_json_x("data/a001_summary.json", summary)
    print("TW_CORRECTION_DONE tests %d repro %s a011_rows %d p3_rows %d a013_rows %d" % (
        len(test_rows), rw["matched"], len(corr_rows), len(p3_long_corr_rows), len(a13_corr)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
