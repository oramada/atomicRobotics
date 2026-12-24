"""T011 a003 analysis: Q2/Q5 G4-G7 refinement metrics, trends and reference verdict."""
import sys
sys.dont_write_bytecode = True

import csv
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import tw_rms  # noqa: E402
import svgplot  # noqa: E402

TOL = dict(x=1e-5, v=1e-3, w=1e-2, z=1e-5)
FIELDS = ["x", "v", "w", "z"]
PAIRS = [(4, 5), (5, 6), (6, 7)]
EARLY_END = 0.0003125
FULL_END = 0.005

REPO = ROOT.parents[2]
SEALED = {4: REPO / "runs" / "T010" / "a014" / "data" / "runs",
          3: REPO / "runs" / "T010" / "a011" / "data" / "runs"}
REVIEW_RUNS = REPO / "runs" / "T010" / "review_gpt_02" / "data" / "runs"


def run_dir_for(rid):
    return ROOT / "data" / "runs"


def load_nominal(base, rid):
    rows = list(csv.DictReader(open(base / (rid + "_nominal_states.csv"), newline="", encoding="ascii")))
    t = np.array([float(r["t"]) for r in rows])
    arr = {}
    for f in FIELDS:
        if f == "z":
            arr[f] = np.array([[float(r["z%d" % p]) for p in range(4)] for r in rows])
        else:
            arr[f] = np.array([[float(r["%s%d_%d" % (f, p, k)]) for p in range(4) for k in range(3)] for r in rows])
    return t, arr


def field_metrics(t, A, B):
    D = A - B
    m = D.shape[1]
    p = tw_rms.plain_rms(D)
    tw = tw_rms.tw_rms_trap(t, D) if len(t) >= 2 else float("nan")
    absD = np.abs(D)
    flat_idx = int(np.argmax(absD))
    ni, mi = divmod(flat_idx, m)
    if D.shape[1] % 3 == 0:
        np_ = D.shape[1] // 3
        vec = D.reshape(len(t), np_, 3)
        vn = np.sqrt(np.sum(vec * vec, axis=2))
        vi, pi = np.unravel_index(int(np.argmax(vn)), vn.shape)
        max_vec = float(vn[vi, pi])
        max_vec_t = float(t[vi])
        max_vec_p = pi
    else:
        vn = np.abs(D)
        vi = int(np.argmax(np.max(vn, axis=1)))
        max_vec = float(np.max(vn[vi]))
        max_vec_t = float(t[vi])
        max_vec_p = -1
    return dict(plain_rms=float(p), tw_rms=float(tw), max_comp=float(absD[ni, mi]),
                max_comp_t=float(t[ni]), max_comp_col=int(mi), max_vec=max_vec,
                max_vec_t=max_vec_t, max_vec_particle=int(max_vec_p))


def load_substeps(base, rid):
    return list(csv.DictReader(open(base / (rid + "_substeps.csv"), newline="", encoding="ascii")))


def window_sums(subs, wend):
    sel = [r for r in subs if float(r["t_end"]) <= wend + 1e-12]
    out = {}
    for k in ("W_drive", "D_resp", "D_contact_n", "D_contact_t"):
        out[k] = sum(float(r[k]) for r in sel)
    out["n_substeps_le"] = len(sel)
    out["t_last_le"] = float(sel[-1]["t_end"]) if sel else 0.0
    return out


def load_events(base, rid):
    j = json.loads((base / (rid + "_events.json")).read_text(encoding="ascii"))
    return j["events"]


def main():
    idx_rows = list(csv.DictReader(open(ROOT / "data" / "l3_runs_index.csv", newline="", encoding="ascii")))
    status_map = {r["run_id"]: r["status"] for r in idx_rows}

    # Historical G3-G4 early w check vs review_gpt_02 numbers
    hist = {}
    for ck, ref in (("Q2", 0.02293385693946001), ("Q5", 0.024867374983655047)):
        t3, a3 = load_nominal(SEALED[3], "l2_%s_g3" % ck)
        t4, a4 = load_nominal(SEALED[4], "l2x_%s_g4" % ck)
        ta = t3
        mask = ta <= EARLY_END + 1e-15
        rms = tw_rms.plain_rms((a3["w"] - a4["w"][::2])[mask])
        hist[ck] = dict(g3_g4_early_w_plain=rms, review_value=ref, abs_diff=abs(rms - ref), match=abs(rms - ref) < 1e-14)

    # Fresh G4 early substeps vs review_gpt_02 short-window substeps
    review_check = {}
    for ck in ("Q2", "Q5"):
        fresh = load_substeps(run_dir_for("l3_%s_g4" % ck), "l3_%s_g4" % ck)
        rev = load_substeps(REVIEW_RUNS, "l2x_%s_g4" % ck)
        fsel = [r for r in fresh if float(r["t_end"]) <= EARLY_END + 1e-12]
        keys = ["t_start", "t_end", "k", "W_drive", "D_contact_n", "D_contact_t"]
        md = 0.0
        for a, b in zip(fsel, rev):
            for k in keys:
                md = max(md, abs(float(a[k]) - float(b[k])))
        ftr_path = run_dir_for("l3_%s_g4" % ck) / ("l3_%s_g4_trajectory.csv" % ck)
        rtr_path = REVIEW_RUNS / ("l2x_%s_g4_trajectory.csv" % ck)
        ftr = list(csv.DictReader(open(ftr_path, newline="", encoding="ascii")))
        rtr = list(csv.DictReader(open(rtr_path, newline="", encoding="ascii")))
        ft = [r for r in ftr if float(r["t"]) <= EARLY_END + 1e-15]
        wkeys = ["w%d_%d" % (pi, k) for pi in range(4) for k in range(3)]
        mwd = 0.0
        for a, b in zip(ft, rtr):
            for k in wkeys:
                mwd = max(mwd, abs(float(a[k]) - float(b[k])))
        review_check[ck] = dict(fresh_substeps_early=len(fsel), review_substeps=len(rev), max_diff=md,
                                max_w_traj_diff=mwd, traj_rows_early=len(ft), review_traj_rows=len(rtr),
                                exact_match=(len(fsel) == len(rev) and md == 0.0 and len(ft) == len(rtr) and mwd == 0.0))

    # Load available run series
    series = {}
    for gn in (4, 5, 6, 7):
        for ck in ("Q2", "Q5"):
            rid = "l3_%s_g%d" % (ck, gn)
            if status_map.get(rid) == "COMPLETED":
                series[(ck, gn)] = load_nominal(run_dir_for(rid), rid)

    metric_rows = []
    pair_rows = []
    pair_lookup = {}
    for ck in ("Q2", "Q5"):
        for (ga, gb) in PAIRS:
            present = (ck, ga) in series and (ck, gb) in series
            row = dict(case=ck, pair="G%d-G%d" % (ga, gb), ga=ga, gb=gb, runs_present=present,
                       n_common_full=0, n_common_early=0, primary_pass=False, failed_fields="",
                       ratio_early_w_plain=float("nan"), ratio_early_x_plain=float("nan"),
                       ratio_early_v_plain=float("nan"), ratio_early_z_plain=float("nan"),
                       max_comp_w=float("nan"), max_vec_w=float("nan"), max_vec_w_t=float("nan"))
            if present:
                ta, aa = series[(ck, ga)]
                tb, ab = series[(ck, gb)]
                step = int(round(ta[1] / tb[1])) if len(tb) > 1 and abs(ta[1]) > 0 else int(round((ta[1] - ta[0]) / (tb[1] - tb[0])))
                ncom = min(len(ta), (len(tb) - 1) // step + 1) if step > 1 else min(len(ta), len(tb))
                if step > 1:
                    tcom = ta[:ncom]
                    for i in range(ncom):
                        if abs(ta[i] - tb[i * step]) > 1e-15:
                            raise RuntimeError("common time mismatch")
                else:
                    tcom = ta[:ncom]
                failed = []
                for f in FIELDS:
                    A = aa[f][:ncom]
                    B = ab[f][::step][:ncom]
                    for wname, mask in (("full", tcom <= FULL_END + 1e-15),
                                        ("early", tcom <= EARLY_END + 1e-15)):
                        m = field_metrics(tcom[mask], A[mask], B[mask])
                        row["n_common_full"] = int(np.sum(tcom <= FULL_END + 1e-15))
                        row["n_common_early"] = int(np.sum(tcom <= EARLY_END + 1e-15))
                        ok = bool(m["plain_rms"] <= TOL[f] and m["tw_rms"] <= TOL[f])
                        metric_rows.append(dict(case=ck, pair=row["pair"], field=f, window=wname,
                                                plain_rms=m["plain_rms"], tw_rms=m["tw_rms"],
                                                max_comp=m["max_comp"], max_comp_t=m["max_comp_t"],
                                                max_comp_col=m["max_comp_col"], max_vec=m["max_vec"],
                                                max_vec_t=m["max_vec_t"], max_vec_particle=m["max_vec_particle"],
                                                tol=TOL[f], plain_ok=m["plain_rms"] <= TOL[f],
                                                tw_ok=m["tw_rms"] <= TOL[f], window_pass=ok))
                        if not ok:
                            failed.append("%s_%s" % (f, wname))
                row["primary_pass"] = len(failed) == 0
                row["failed_fields"] = ";".join(failed)
                em = {(m["field"], m["window"]): m for m in metric_rows if m["case"] == ck and m["pair"] == row["pair"]}
                row["max_comp_w"] = max(em[("w", "full")]["max_comp"], em[("w", "early")]["max_comp"])
                row["max_vec_w"] = max(em[("w", "full")]["max_vec"], em[("w", "early")]["max_vec"])
                row["max_vec_w_t"] = em[("w", "early")]["max_vec_t"]
            pair_rows.append(row)
            pair_lookup[(ck, ga, gb)] = row

    def ratio(a, b):
        if not np.isfinite(a) or not np.isfinite(b):
            return float("nan")
        if a == 0.0:
            return 0.0 if b == 0.0 else float("inf")
        return b / a

    for ck in ("Q2", "Q5"):
        p1 = pair_lookup[(ck, 4, 5)]
        p2 = pair_lookup[(ck, 5, 6)]
        p3 = pair_lookup[(ck, 6, 7)]
        for r in (p2, p3):
            prev = p1 if r["ga"] == 5 else p2
            for f in FIELDS:
                ea = [m for m in metric_rows if m["case"] == ck and m["pair"] == prev["pair"] and m["field"] == f and m["window"] == "early"]
                eb = [m for m in metric_rows if m["case"] == ck and m["pair"] == r["pair"] and m["field"] == f and m["window"] == "early"]
                r["ratio_early_%s_plain" % f] = ratio(ea[0]["plain_rms"], eb[0]["plain_rms"]) if ea and eb else float("nan")

    def trend_ok(r_prev, r_cur):
        vals = []
        ok_w = np.isfinite(r_cur["ratio_early_w_plain"]) and r_cur["ratio_early_w_plain"] < 1.0
        ok_others = True
        for f in FIELDS:
            rv = r_cur["ratio_early_%s_plain" % f]
            vals.append(rv)
            if not (np.isfinite(rv) and rv <= 1.25):
                ok_others = False
        return bool(ok_w and ok_others)

    # Event and dissipation summary per available run
    ev_rows = []
    for gn in (4, 5, 6, 7):
        for ck in ("Q2", "Q5"):
            rid = "l3_%s_g%d" % (ck, gn)
            if status_map.get(rid) != "COMPLETED":
                continue
            base = run_dir_for(rid)
            subs = load_substeps(base, rid)
            evs = load_events(base, rid)
            traj = list(csv.DictReader(open(base / (rid + "_trajectory.csv"), newline="", encoding="ascii")))
            tt = np.array([float(r["t"]) for r in traj])
            wn = np.array([[np.linalg.norm([float(r["w%d_%d" % (p, k)]) for k in range(3)]) for p in range(4)] for r in traj])
            for wname, wend in (("full", FULL_END), ("early", EARLY_END)):
                ws = window_sums(subs, wend)
                sel_e = [e for e in evs if float(e["t_est"]) <= wend + 1e-12]
                tm = tt <= wend + 1e-12
                peak_v = np.max(wn[tm])
                tp = float(tt[tm][int(np.argmax(np.max(wn[tm], axis=1)))])
                c_exit = sum(1 for e in sel_e if e["event_type"] == "contact_exit")
                row = dict(run=rid, case=ck, grid=gn, window=wname,
                           W_drive=ws["W_drive"], D_resp=ws["D_resp"],
                           D_contact_n=ws["D_contact_n"], D_contact_t=ws["D_contact_t"],
                           n_substeps_le=ws["n_substeps_le"], t_last_le=ws["t_last_le"],
                           n_events=len(sel_e), contact_exits=c_exit,
                           event_types=";".join(sorted(set("%s:%s" % (e["event_type"], e["direction"]) for e in sel_e))),
                           event_times=";".join("%.9g" % float(e["t_est"]) for e in sel_e),
                           peak_spin_vec=float(peak_v), peak_spin_t=tp)
                ev_rows.append(row)

    # Reference verdict per case (G6 candidate and G7 candidate)
    verdict = {"tolerances": TOL, "historical_g3_g4_check": hist, "g4_review_substep_check": review_check,
               "cases": {}}
    for ck in ("Q2", "Q5"):
        p1 = pair_lookup[(ck, 4, 5)]
        p2 = pair_lookup[(ck, 5, 6)]
        p3 = pair_lookup[(ck, 6, 7)]
        g6_ok = bool(p1["primary_pass"] and p2["primary_pass"] and trend_ok(p1, p2))
        g7_ok = bool(p2["primary_pass"] and p3["primary_pass"] and trend_ok(p2, p3))
        ref_g = 7 if g7_ok else (6 if g6_ok else None)
        verdict["cases"][ck] = dict(
            pair_primary={r["pair"]: r["primary_pass"] for r in (p1, p2, p3)},
            pair_trend={"%s->%s" % (p1["pair"], p2["pair"]): trend_ok(p1, p2) if p2["runs_present"] and p1["runs_present"] else False,
                        "%s->%s" % (p2["pair"], p3["pair"]): trend_ok(p2, p3) if p3["runs_present"] and p2["runs_present"] else False},
            g6_candidate_pass=g6_ok, g7_candidate_pass=g7_ok,
            provisional_reference_grid=ref_g,
            status="REFERENCE_ESTABLISHED" if ref_g is not None else "NO_PROVISIONAL_REFERENCE")
    # Write CSVs and JSON
    def dump_csv(name, rows):
        if not rows:
            return
        path = ROOT / "data" / name
        with open(path, "w", newline="", encoding="ascii") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
            w.writeheader()
            for r in rows:
                w.writerow(r)

    dump_csv("refinement_metrics.csv", metric_rows)
    dump_csv("refinement_pairs.csv", pair_rows)
    dump_csv("event_dissipation_summary.csv", ev_rows)
    with open(ROOT / "data" / "reference_verdict.json", "w", encoding="ascii") as fh:
        json.dump(verdict, fh, indent=2)

    # SVG convergence plots: early and full plain RMS of w vs grid
    figdir = ROOT / "data" / "figures"
    figdir.mkdir(exist_ok=True)
    for ck in ("Q2", "Q5"):
        series_plots = []
        for wname2, color2, lbl in (("early", "#b2182b", "early plain RMS w"), ("full", "#2166ac", "full plain RMS w")):
                xs2, ys2 = [], []
                for r in pair_rows:
                    if r["case"] == ck and r["runs_present"]:
                        cand = [m for m in metric_rows if m["case"] == ck and m["pair"] == r["pair"] and m["field"] == "w" and m["window"] == wname2]
                        xs2.append(float(r["gb"]))
                        ys2.append(cand[0]["plain_rms"])
                series_plots.append(dict(label=lbl + " (at finer grid)", xs=xs2, ys=ys2, color=color2))
        svgplot.write_plot(figdir / ("fig_%s_spin_convergence.svg" % ck),
                           "%s w plain RMS vs refinement grid (scheme C)" % ck, "finer grid level",
                           "RMS w (rad/s)", series_plots, logy=True, hlines=[(1e-2, "tolerance w = 0.01")])

    q2s = verdict["cases"]["Q2"]
    q5s = verdict["cases"]["Q5"]
    print("L3_ANALYSIS Q2", q2s["status"], q2s["provisional_reference_grid"], "Q5", q5s["status"], q5s["provisional_reference_grid"])
    print("PAIRS", [(r["case"], r["pair"], r["primary_pass"], r["failed_fields"], r["ratio_early_w_plain"]) for r in pair_rows])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
