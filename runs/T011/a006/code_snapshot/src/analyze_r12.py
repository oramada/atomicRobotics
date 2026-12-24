"""T011 a006 R1/R2 analysis: Section 9 metrics, Section 10 net-drive credibility."""
import sys
sys.dont_write_bytecode = True

import csv
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import physicsN as pn  # noqa: E402
import svgplot  # noqa: E402
from struct_metrics import geom_metrics, kabsch_rms, PAIRS  # noqa: E402

EPS = 2.220446049250313e-16

NET_METRICS = [
    "mean_edge", "V", "V_abs", "A_base", "H", "H_over_base_edge", "scale",
    "e01", "e23", "e01_minus_e23", "e_SD_mean", "edge_rel_spread", "edge_cv",
    "shape_dev_norm", "mean_z", "z_spread", "mean_r_delta",
    "z0", "z1", "z2", "z3", "dr0", "dr1", "dr2", "dr3", "D_resp", "W_drive"
]

SCALE_REF = {
    "V": 1.25e-4, "V_abs": 1.25e-4, "A_base": 2.5e-3,
    "D_resp": 1e-4, "W_drive": 1e-4,
}

WINDOWS = [
    ("w5ms", 0.0, 0.005),
    ("w20ms", 0.0, 0.02),
    ("w50ms", 0.0, 0.05),
    ("full_run", None, None),
    ("post50ms", 0.05, None),
]

SIG_COLORS = {"pos_const": "#d62728", "neg_const": "#1f77b4", "off": "#555555"}
GRID_COLORS = {1: "#1f77b4", 2: "#ff7f0e", 3: "#2ca02c", 4: "#9467bd"}


def read_cols(path, keys):
    with open(path, newline="", encoding="ascii") as fh:
        rd = csv.reader(fh)
        header = next(rd)
        idx = []
        for k in keys:
            if k not in header:
                raise KeyError("missing column %s in %s" % (k, path))
            idx.append(header.index(k))
        cols = [[] for _ in keys]
        for row in rd:
            for j, ii in enumerate(idx):
                cols[j].append(float(row[ii]))
    return {k: np.array(v, float) for k, v in zip(keys, cols)}


def load_nom(path):
    keys = (["t", "E_tot"]
            + ["x%d_%d" % (i, k) for i in range(4) for k in range(3)]
            + ["v%d_%d" % (i, k) for i in range(4) for k in range(3)]
            + ["w%d_%d" % (i, k) for i in range(4) for k in range(3)]
            + ["z%d" % i for i in range(4)])
    c = read_cols(path, keys)
    n = len(c["t"])
    return dict(t=c["t"], E=c["E_tot"],
                x=np.stack([np.stack([c["x%d_%d" % (i, k)] for k in range(3)], axis=1) for i in range(4)], axis=1),
                v=np.stack([np.stack([c["v%d_%d" % (i, k)] for k in range(3)], axis=1) for i in range(4)], axis=1),
                w=np.stack([np.stack([c["w%d_%d" % (i, k)] for k in range(3)], axis=1) for i in range(4)], axis=1),
                z=np.stack([c["z%d" % i] for i in range(4)], axis=1))


def trapz_mean(t, y):
    if len(t) < 2 or t[-1] <= t[0]:
        return float(y[0]) if len(y) else 0.0
    return float(np.trapezoid(y, t) / (t[-1] - t[0]))


def win_slice(t, t0, t1):
    lo = -1e15 if t0 is None else t0 - 1e-12
    hi = 1e15 if t1 is None else t1 + 1e-12
    m = (t >= lo) & (t <= hi)
    return np.nonzero(m)[0]


def stat_of(t_sub, y_sub, stat):
    if len(y_sub) == 0:
        return float("nan"), float("nan")
    if stat == "end":
        return float(y_sub[-1]), float(t_sub[-1])
    if stat == "peak_abs":
        j = int(np.argmax(np.abs(y_sub)))
        return float(y_sub[j]), float(t_sub[j])
    if stat == "tw_mean":
        return trapz_mean(t_sub, y_sub), float(t_sub[-1])
    raise ValueError(stat)


def dump_csv(path, rows, fields):
    with open(path, "w", newline="", encoding="ascii") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def main():
    P4 = json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))
    RC = json.loads((ROOT / "params" / "r12_params.json").read_text(encoding="ascii"))
    p = P4["physics"]
    m = pn.particle_mass(p)
    I = pn.particle_inertia(p)
    h = float(p["h"])
    X0 = np.array(RC["X0"], float).reshape(4, 3)
    Xu_ref = (X0 - X0.mean(axis=0, keepdims=True)) / 0.05

    idx_rows = list(csv.DictReader(open(ROOT / "data" / "r12_runs_index.csv", newline="", encoding="ascii")))
    comp_rows = [r for r in idx_rows if r["status"] == "COMPLETED"]
    comp_map = {(r["stage"], r["comp"], r["signal"], int(r["grid"])): r for r in comp_rows}

    run_data = {}
    run_summary_rows = []
    ledger_max_gap = 0.0
    cum_check_max_diff = 0.0

    wkeys = ["W_drive"] + ["W_drive_%d" % i for i in range(4)] + ["D_resp"] + \
            ["D_resp_%d" % i for i in range(4)] + ["D_contact_n", "D_contact_t"]

    for r in comp_rows:
        rid = r["run_id"]
        d = load_nom(ROOT / "data" / "runs" / (rid + "_nominal_states.csv"))
        x, z = d["x"], d["z"]
        t = d["t"]
        n = len(t)
        g = geom_metrics(x, z, d["v"], d["w"], p, m, I)
        met = dict(g)
        met["V_abs"] = np.abs(g["V"])
        met["H_over_base_edge"] = g["H"] / ((g["e12"] + g["e13"] + g["e23"]) / 3.0)
        met["edge_cv"] = np.std(np.stack([g["e" + s] for s in ("01", "02", "03", "12", "13", "23")], axis=1), axis=1) / g["mean_edge"]
        met["e_SD_mean"] = (g["e02"] + g["e03"] + g["e12"] + g["e13"]) / 4.0
        met["dr0"] = g["r0"] - h
        met["dr1"] = g["r1"] - h
        met["dr2"] = g["r2"] - h
        met["dr3"] = g["r3"] - h
        sdev = np.array([kabsch_rms((x[i] - x[i].mean(axis=0)) / g["mean_edge"][i], Xu_ref) for i in range(n)])
        met["shape_dev_norm"] = sdev
        met["shape_dev_um"] = sdev * g["mean_edge"][0] * 1e6
        met["e_SD_spread"] = np.max(np.stack([g["e02"], g["e03"], g["e12"], g["e13"]], axis=1), axis=1) - \
                             np.min(np.stack([g["e02"], g["e03"], g["e12"], g["e13"]], axis=1), axis=1)

        subs = read_cols(ROOT / "data" / "runs" / (rid + "_substeps.csv"), ["t_end"] + wkeys)
        # Cumulative sums aligned to nominal times via searchsorted on sorted t_end
        t_end = subs["t_end"]
        pos = np.searchsorted(t_end, t + 1e-12, side="right")
        cum = {}
        for k in wkeys:
            cs = np.concatenate([[0.0], np.cumsum(subs[k])])
            cum[k] = cs[pos]
        met["W_drive"] = cum["W_drive"]
        met["D_resp"] = cum["D_resp"]
        met["D_contact_n"] = cum["D_contact_n"]
        met["D_contact_t"] = cum["D_contact_t"]
        sj = json.loads((ROOT / "data" / "runs" / (rid + "_summary_core.json")).read_text(encoding="ascii"))
        lt = sj["ledger_totals"]
        ledger_max_gap = max(ledger_max_gap, abs(float(sj["ledger_identity_gap"])))
        cum_check_max_diff = max(cum_check_max_diff,
                                 abs(cum["W_drive"][-1] - float(lt["W_drive"])),
                                 abs(cum["D_resp"][-1] - float(lt["D_resp"])))

        run_data[rid] = dict(r=r, t=t, met=met, E=d["E"])

        m5 = win_slice(t, 0.0, 0.005)
        rs_extra = {}
        for pi in range(4):
            rs_extra["W_drive_%d_end" % pi] = float(cum["W_drive_%d" % pi][-1])
            rs_extra["D_resp_%d_end" % pi] = float(cum["D_resp_%d" % pi][-1])
            rs_extra["z%d_end" % pi] = float(z[-1, pi])
            rs_extra["dr%d_end_um" % pi] = float(met["dr%d" % pi][-1] * 1e6)
        rs_extra["z_pair_diff_S"] = float(abs(z[-1, 0] - z[-1, 1]))
        rs_extra["z_pair_diff_D"] = float(abs(z[-1, 2] - z[-1, 3]))
        run_summary_rows.append(dict(
            **rs_extra,
            run_id=rid, stage=r["stage"], comp=r["comp"], signal=r["signal"], grid=int(r["grid"]),
            T=float(r["T"]), n_nodes=n, mean_edge_0=float(g["mean_edge"][0]),
            mean_edge_end=float(g["mean_edge"][-1]), mean_edge_rel_end=float(g["mean_edge"][-1] / g["mean_edge"][0] - 1.0),
            scale_end=float(g["scale"][-1]), V_ratio_end=float(g["V"][-1] / g["V"][0]),
            H_over_base_0=float(met["H_over_base_edge"][0]), H_over_base_end=float(met["H_over_base_edge"][-1]),
            shape_dev_um_end=float(met["shape_dev_um"][-1]), shape_dev_um_max=float(np.max(met["shape_dev_um"])),
            shape_dev_um_w5ms_max=float(np.max(met["shape_dev_um"][m5])),
            e01_minus_e23_end_um=float(g["e01_minus_e23"][-1] * 1e6),
            e_SD_spread_max_um=float(np.max(met["e_SD_spread"]) * 1e6),
            mean_r_delta_end_um=float(g["mean_r_delta"][-1] * 1e6),
            P_norm_max=float(np.max(g["P_norm"])), L_norm_max=float(np.max(g["L_norm"])),
            E_drift_end=float(d["E"][-1] - d["E"][0]),
            W_drive_end=float(cum["W_drive"][-1]), D_resp_end=float(cum["D_resp"][-1]),
            D_cn_end=float(cum["D_contact_n"][-1]), D_ct_end=float(cum["D_contact_t"][-1]),
            q_min_all=float(np.min(g["q_min"])), q_max_all=float(np.max(g["q_max"])),
            max_newton_scaled_resid=float(sj["max_newton_scaled_resid"])))

    run_sum_fields = list(run_summary_rows[0].keys()) if run_summary_rows else ["run_id"]
    dump_csv(ROOT / "data" / "r12_run_metrics.csv", run_summary_rows, run_sum_fields)

    # Net drive time series and long summary rows
    net_ts_rows = []
    net_long = []  # internal dicts for credibility
    net_long_csv = []

    # Group stage A under horizon label "A_50ms" (full_run = 0.05) and stage B under "B_medium"
    groups = []
    for r in comp_rows:
        grp = "A_50ms" if r["stage"] == "A" else "B_medium"
        key = (grp, float(r["T"]))
        if key not in groups:
            groups.append(key)

    for (grp, Trun) in groups:
        for comp in ("4S", "2S2D"):
            stage = "A" if grp == "A_50ms" else "B"
            for sig in ("pos_const", "neg_const"):
                for gnum in (1, 2, 3):
                    ro = comp_map.get((stage, comp, "off", gnum))
                    rn = comp_map.get((stage, comp, sig, gnum))
                    if ro is None or rn is None:
                        continue
                    do = run_data[ro["run_id"]]
                    dn = run_data[rn["run_id"]]
                    t = dn["t"]
                    if len(t) != len(do["t"]) or float(np.max(np.abs(t - do["t"]))) > 1e-15:
                        raise RuntimeError("on/off nominal time mismatch for %s" % rn["run_id"])
                    t0 = float(t[0])
                    # Off drift reference (max |Y_off(t) - Y_off(t0)| on window)
                    for mname in NET_METRICS:
                        ynet = dn["met"][mname] - do["met"][mname]
                        yoff = do["met"][mname]
                        yon = dn["met"][mname]
                        if mname in ("mean_edge", "V", "scale", "e01_minus_e23", "e_SD_mean",
                                     "shape_dev_norm", "mean_r_delta", "edge_rel_spread"):
                            step_ts = max(1, len(t) // 2000)
                            for ti, vn in zip(t[::step_ts], ynet[::step_ts]):
                                net_ts_rows.append(dict(comp=comp, signal=sig, grid=gnum, metric=mname,
                                                        t=float(ti), net=float(vn)))
                        for wname, t0w, t1w in WINDOWS:
                            idxw = win_slice(t, t0w, t1w)
                            if len(idxw) == 0:
                                continue
                            # For post50ms on short runs, skip if window end <= 0.05 + 1e-9
                            if wname == "post50ms" and t[idxw[-1]] <= 0.05 + 1e-9:
                                continue
                            tw = t[idxw]
                            yw = ynet[idxw]
                            offw = yoff[idxw]
                            onw = yon[idxw]
                            e_off_w = float(np.max(np.abs(offw - offw[0])))
                            for stat in ("end", "peak_abs", "tw_mean"):
                                val, ta = stat_of(tw, yw, stat)
                                onval, _ = stat_of(tw, onw, stat)
                                net_long.append(dict(group=grp, comp=comp, signal=sig, grid=gnum,
                                                     metric=mname, window=wname, stat=stat,
                                                     value=val, t_at=ta, off_drift=e_off_w, on_val=onval))
            # Positive + negative odd-symmetry residual on same grids
            for gnum in (1, 2, 3):
                rp = comp_map.get((stage, comp, "pos_const", gnum))
                rn = comp_map.get((stage, comp, "neg_const", gnum))
                if rp is None or rn is None:
                    continue
                tp = run_data[rp["run_id"]]["t"]
                tn = run_data[rn["run_id"]]["t"]
                if len(tp) != len(tn):
                    continue
                for mname in NET_METRICS:
                    for wname, t0w, t1w in WINDOWS:
                        idxw = win_slice(tp, t0w, t1w)
                        if len(idxw) == 0 or (wname == "post50ms" and tp[idxw[-1]] <= 0.05 + 1e-9):
                            continue
                        yp = run_data[rp["run_id"]]["met"][mname] - run_data[comp_map[(stage, comp, "off", gnum)]["run_id"]]["met"][mname]
                        yn = run_data[rn["run_id"]]["met"][mname] - run_data[comp_map[(stage, comp, "off", gnum)]["run_id"]]["met"][mname]
                        for stat in ("end", "tw_mean"):
                            vp, _ = stat_of(tp[idxw], yp[idxw], stat)
                            vn, _ = stat_of(tn[idxw], yn[idxw], stat)
                            net_long_csv.append(dict(group=grp, comp=comp, signal="pm_odd_residual", grid=gnum,
                                                     metric=mname, window=wname, stat=stat, value=vp + vn,
                                                     abs_half_diff=0.5 * abs(vp - vn), odd_ratio=abs(vp + vn) / max(abs(vp) + abs(vn), 1e-30)))

    # Credibility table for pos_const and neg_const (3-grid requirement)
    cred_rows = []
    lookup = {}
    for d in net_long:
        lookup[(d["group"], d["comp"], d["signal"], d["metric"], d["window"], d["stat"], d["grid"])] = d
        net_long_csv.append(dict(group=d["group"], comp=d["comp"], signal=d["signal"], grid=d["grid"],
                                 metric=d["metric"], window=d["window"], stat=d["stat"], value=d["value"],
                                 abs_half_diff="", odd_ratio=""))

    seen_keys = sorted(set((d["group"], d["comp"], d["signal"], d["metric"], d["window"], d["stat"]) for d in net_long))
    for (grp, comp, sig, mname, wname, stat) in seen_keys:
        d1 = lookup.get((grp, comp, sig, mname, wname, stat, 1))
        d2 = lookup.get((grp, comp, sig, mname, wname, stat, 2))
        d3 = lookup.get((grp, comp, sig, mname, wname, stat, 3))
        base = dict(group=grp, comp=comp, signal=sig, metric=mname, window=wname, stat=stat)
        if d1 is None or d2 is None or d3 is None:
            r = dict(base)
            r.update(net_g1="", net_g2="", net_g3="", t_peak_g3="", E_grid21="", E_grid32="",
                     conv_ratio="", E_off="", E_fp="", U_num="", raw_on_diff_g32="",
                     sign_fine_ok="", credible_net="", screen_10x="",
                     verdict="UNOBSERVED_MISSING_GRID")
            cred_rows.append(r)
            continue
        n1, n2, n3 = d1["value"], d2["value"], d3["value"]
        e21 = abs(n2 - n1)
        e32 = abs(n3 - n2)
        e_off = max(d2["off_drift"], d3["off_drift"])
        sref = SCALE_REF.get(mname, 0.05)
        e_fp = 64.0 * EPS * sref
        u_num = max(e32, e_off, e_fp)
        sfine = bool(n3 * n2 > 0.0)
        above = bool(abs(n3) > u_num)
        cred = bool(sfine and above)
        s10 = bool(abs(n3) > 10.0 * u_num)
        if cred:
            verdict = "RESOLVED_SIGN_AND_ABOVE_UNC"
        elif not sfine:
            verdict = "UNRESOLVED_SIGN_FLIP"
        else:
            verdict = "UNRESOLVED_WITHIN_UNC"
        raw_diff = abs(d3["on_val"] - d2["on_val"]) if stat != "peak_abs" else float("nan")
        r = dict(base)
        r.update(net_g1=n1, net_g2=n2, net_g3=n3, t_peak_g3=d3["t_at"], E_grid21=e21, E_grid32=e32,
                 conv_ratio=(e32 / e21 if e21 > 0.0 else ""), E_off=e_off, E_fp=e_fp, U_num=u_num,
                 raw_on_diff_g32=raw_diff, sign_fine_ok=sfine, credible_net=cred, screen_10x=s10,
                 verdict=verdict)
        cred_rows.append(r)

    # Prefix check Stage B vs Stage A on common 0..0.05 s nominal nodes (positions and z)
    pref_rows = []
    for r in comp_rows:
        if r["stage"] != "B":
            continue
        ra = comp_map.get(("A", r["comp"], r["signal"], int(r["grid"])))
        if ra is None:
            continue
        da = load_nom(ROOT / "data" / "runs" / (ra["run_id"] + "_nominal_states.csv"))
        db = load_nom(ROOT / "data" / "runs" / (r["run_id"] + "_nominal_states.csv"))
        nb = len(da["t"])
        if len(db["t"]) >= nb and float(np.max(np.abs(db["t"][:nb] - da["t"]))) <= 1e-15:
            pref_rows.append(dict(run_b=r["run_id"], run_a=ra["run_id"], n_common=nb,
                                  max_x_diff=float(np.max(np.abs(db["x"][:nb] - da["x"]))),
                                  max_z_diff=float(np.max(np.abs(db["z"][:nb] - da["z"])))))

    # Save CSVs
    ts_fields = ["comp", "signal", "grid", "metric", "t", "net"]
    dump_csv(ROOT / "data" / "r12_net_timeseries.csv", net_ts_rows, ts_fields)
    dump_csv(ROOT / "data" / "r12_net_long.csv",
             [{k: row.get(k, "") for k in ("group", "comp", "signal", "grid", "metric", "window", "stat", "value", "abs_half_diff", "odd_ratio")} for row in net_long_csv],
             ["group", "comp", "signal", "grid", "metric", "window", "stat", "value", "abs_half_diff", "odd_ratio"])
    cred_fields = ["group", "comp", "signal", "metric", "window", "stat", "net_g1", "net_g2", "net_g3",
                   "t_peak_g3", "E_grid21", "E_grid32", "conv_ratio", "E_off", "E_fp", "U_num",
                   "raw_on_diff_g32", "sign_fine_ok", "credible_net", "screen_10x", "verdict"]
    dump_csv(ROOT / "data" / "r12_net_credibility.csv", cred_rows, cred_fields)
    dump_csv(ROOT / "data" / "r12_prefix_check.csv", pref_rows,
             ["run_b", "run_a", "n_common", "max_x_diff", "max_z_diff"] if pref_rows else ["run_b", "run_a", "n_common", "max_x_diff", "max_z_diff"])

    # Summary statistics for R1/R2 physics questions
    def get_rs(stage, comp, sig, gnum):
        r = comp_map.get((stage, comp, sig, gnum))
        return run_data[r["run_id"]] if r is not None else None

    focus_metrics = ["mean_edge", "scale", "V", "shape_dev_norm", "e01_minus_e23", "e_SD_mean", "mean_r_delta"]
    key_cred = [r for r in cred_rows if r["metric"] in focus_metrics and r["stat"] in ("end", "tw_mean")
                and r["window"] in ("w5ms", "w50ms", "full_run", "post50ms")]

    status_counts = {}
    for r in idx_rows:
        status_counts[r["status"]] = status_counts.get(r["status"], 0) + 1

    summary = dict(
        status_counts=status_counts,
        stageB_selection=json.loads((ROOT / "data" / "stage_b_selection.json").read_text(encoding="ascii")),
        ledger_identity_gap_max=ledger_max_gap,
        cum_vs_ledger_max_diff=cum_check_max_diff,
        n_net_rows=len(cred_rows),
        verdict_counts={},
        credible_examples=[],
        unresolved_examples=[])
    for r in cred_rows:
        summary["verdict_counts"][r["verdict"]] = summary["verdict_counts"].get(r["verdict"], 0) + 1

    for r in cred_rows:
        if r["metric"] == "mean_edge" and r["stat"] == "end" and r["window"] in ("w5ms", "w50ms", "full_run", "post50ms"):
            summary.setdefault("mean_edge_net_end_table", []).append(r)
        if r["metric"] in ("mean_edge", "shape_dev_norm", "e01_minus_e23", "scale") and r["stat"] == "end" and r["window"] == "full_run":
            if r["credible_net"] is True and len(summary["credible_examples"]) < 12:
                summary["credible_examples"].append({k: r[k] for k in ("group", "comp", "signal", "metric", "window", "net_g1", "net_g2", "net_g3", "E_grid32", "E_off", "U_num")})

    (ROOT / "data" / "r12_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="ascii", newline="\n")

    # Diagnostic SVG figures
    figdir = ROOT / "data" / "figures"
    figdir.mkdir(exist_ok=True)
    for grp in ("A_50ms", "B_medium"):
        stage = "A" if grp == "A_50ms" else "B"
        for comp in ("4S", "2S2D"):
            for mname, unit, fname in [
                ("mean_edge", "net mean edge (m)", "net_mean_edge"),
                ("shape_dev_norm", "net shape deviation after scale/rot removal (-)", "net_shape_dev"),
                ("e01_minus_e23", "net e01 - e23 (m)", "net_e01_minus_e23"),
            ]:
                ser = []
                for sig in ("pos_const", "neg_const"):
                    for gnum in (1, 2, 3):
                        r = comp_map.get((stage, comp, "off", gnum)), comp_map.get((stage, comp, sig, gnum))
                        if r[0] is None or r[1] is None:
                            continue
                        dn = run_data[r[1]["run_id"]]
                        do = run_data[r[0]["run_id"]]
                        y = dn["met"][mname] - do["met"][mname]
                        xs = dn["t"]
                        # subsample for SVG size if many points
                        step = max(1, len(xs) // 1500)
                        ser.append(dict(label="%s G%d" % (sig, gnum), xs=xs[::step].tolist(),
                                        ys=y[::step].tolist(), color=GRID_COLORS[gnum]))
                if ser:
                    svgplot.write_plot(figdir / ("fig_%s_%s_%s.svg" % (grp.lower(), comp, fname)),
                                       "%s %s: %s net (on - off)" % (grp, comp, mname), "time t (s)",
                                       unit, ser, width=960, height=540, hlines=[(0.0, "zero")])
            # Raw radius / center scale separation figure: mean_r_delta vs mean_edge - mean_edge(0)
            for sig in ("pos_const", "neg_const"):
                ser = []
                for gnum in (1, 2, 3):
                    rr = comp_map.get((stage, comp, sig, gnum))
                    if rr is None:
                        continue
                    dd = run_data[rr["run_id"]]
                    ser.append(dict(label="dr G%d (m)" % gnum, xs=dd["t"].tolist(), ys=dd["met"]["mean_r_delta"].tolist(), color=GRID_COLORS[gnum]))
                if ser:
                    svgplot.write_plot(figdir / ("fig_%s_%s_radius_%s.svg" % (grp.lower(), comp, sig)),
                                       "%s %s %s mean radius change r-h (m)" % (grp, comp, sig), "time t (s)",
                                       "r - h (m)", ser, width=960, height=540)

    print("R12_ANALYSIS completed %d/%d verdicts %s prefix_checks %d" % (
        len(comp_rows), len(idx_rows), summary["verdict_counts"], len(pref_rows)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
