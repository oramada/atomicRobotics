"""T011 a007 analysis: Section 9 metrics, Section 10 credibility, staged horizons, partial diagnostics.

Never relaxes tolerances and never treats WALL_TIMEOUT_ABORT or FAILED runs as completed.
All non-3-grid horizons are reported with explicit UNOBSERVED_MISSING_GRID on 3-grid net
credibility plus separate 1/2-grid descriptive net tables. Pure ASCII.
"""
import sys
sys.dont_write_bytecode = True

import csv
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import physicsN as pn  # noqa: E402
import svgplot  # noqa: E402
from struct_metrics import PAIRS  # noqa: E402
import t011_metrics as tm  # noqa: E402

WINDOWS_BY_GROUP = {
    "A": [("w5ms", 0.0, 0.005), ("w20ms", 0.0, 0.02), ("w50ms", 0.0, 0.05), ("full_run", None, None)],
    "H02": [("w5ms", 0.0, 0.005), ("w50ms", 0.0, 0.05), ("w200ms", 0.0, 0.2), ("full_run", None, None)],
    "H12": [("w5ms", 0.0, 0.005), ("w50ms", 0.0, 0.05), ("w200ms", 0.0, 0.2),
            ("w600ms", 0.0, 0.6), ("full_run", None, None)],
}


def main():
    P4 = json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))
    P = json.loads((ROOT / "params" / "a007_params.json").read_text(encoding="ascii"))
    p = P4["physics"]
    m = pn.particle_mass(p)
    I = pn.particle_inertia(p)
    h = float(p["h"])
    runs_dir = ROOT / "data" / "runs"

    idx_rows = list(csv.DictReader(open(ROOT / "data" / "a007_runs_index.csv", newline="", encoding="ascii")))
    comp_rows = [r for r in idx_rows if r["status"] == "COMPLETED"]
    # Exclude any non-X0 geometry from Stage A map (all a007 runs are X0)
    comp_map = {(r["stage"], r["comp"], r["signal"], int(r["grid"])): r for r in comp_rows}

    run_data = {}
    run_sum_rows = []
    particle_rows = []
    ledger_max_gap = 0.0
    cum_max_diff = 0.0
    off_dx_max = 0.0

    for r in comp_rows:
        rd = tm.load_run_metrics(r, runs_dir, p, m, I)
        run_data[r["run_id"]] = rd
        ledger_max_gap = max(ledger_max_gap, float(rd["rs"]["ledger_identity_gap"]))
        cum_max_diff = max(cum_max_diff, float(rd["rs"]["cum_vs_ledger_diff"]))
        row = dict(rd["rs"])
        m5 = tm.win_slice(rd["t"], 0.0, 0.005)
        row["shape_dev_um_w5ms_max"] = float(np.max(rd["met"]["shape_dev_um"][m5])) if len(m5) else ""
        row["off_max_dx_from_start"] = float(np.max(np.linalg.norm(rd["x"] - rd["x"][0][None, :, :], axis=2)))
        if r["signal"] == "off":
            off_dx_max = max(off_dx_max, row["off_max_dx_from_start"])
        run_sum_rows.append(row)
        for i in range(4):
            particle_rows.append(dict(
                run_id=r["run_id"], comp=r["comp"], signal=r["signal"], stage=r["stage"], grid=int(r["grid"]),
                particle=i, z_end=float(rd["z"][-1, i]), dr_end_um=float(rd["met"]["dr%d" % i][-1] * 1e6),
                W_drive_i_end=rd["extra_end"]["W_drive_%d_end" % i],
                D_resp_i_end=rd["extra_end"]["D_resp_%d_end" % i]))

    tm.dump_csv(ROOT / "data" / "a007_run_metrics.csv", run_sum_rows,
                list(run_sum_rows[0].keys()) if run_sum_rows else ["run_id"])
    tm.dump_csv(ROOT / "data" / "a007_particle_work_z.csv", particle_rows,
                ["run_id", "comp", "signal", "stage", "grid", "particle", "z_end", "dr_end_um",
                 "W_drive_i_end", "D_resp_i_end"])

    # Partial diagnostics for non-completed slots (explicitly NOT mechanical results)
    part_rows = []
    for r in idx_rows:
        if r["status"] == "COMPLETED":
            continue
        rid = r["run_id"]
        sub_p = runs_dir / (rid + "_substeps.csv")
        info = dict(run_id=rid, group=r["group"], comp=r["comp"], signal=r["signal"],
                    grid=int(r["grid"]), status=r["status"], failure_reason=r["failure_reason"][:300],
                    harness_wall_s=float(r["harness_wall_s"]), wall_cap_s=float(r["wall_cap_s"]),
                    partial_substeps_rows=0, partial_t_last="", partial_k_min="", partial_nf_depth_max="",
                    partial_q_min="", partial_q_max="", partial_d_min="", partial_summary_core_exists=0)
        sc_p = runs_dir / (rid + "_summary_core.json")
        info["partial_summary_core_exists"] = int(sc_p.is_file())
        if sub_p.is_file() and sub_p.stat().st_size > 0:
            try:
                with open(sub_p, newline="", encoding="ascii") as fh:
                    rd_csv = csv.DictReader(fh)
                    ts, ks, nfs, qs, ds = [], [], [], [], []
                    for row in rd_csv:
                        if row.get("t_end") not in (None, ""):
                            ts.append(float(row["t_end"]))
                        if row.get("k") not in (None, ""):
                            ks.append(float(row["k"]))
                        if row.get("nf_depth") not in (None, ""):
                            nfs.append(int(float(row["nf_depth"])))
                        if row.get("q_post_min") not in (None, ""):
                            qs.append(float(row["q_post_min"]))
                        if row.get("d_post_min") not in (None, ""):
                            ds.append(float(row["d_post_min"]))
                    info["partial_substeps_rows"] = len(ts)
                    if ts:
                        info["partial_t_last"] = max(ts)
                    if ks:
                        info["partial_k_min"] = min(ks)
                    if nfs:
                        info["partial_nf_depth_max"] = max(nfs)
                    if qs:
                        info["partial_q_min"] = min(qs)
                        info["partial_q_max"] = max(qs)
                    if ds:
                        info["partial_d_min"] = min(ds)
            except Exception as exc:
                info["failure_reason"] += "|diag_read_exc:" + str(exc)[:80]
        part_rows.append(info)
    tm.dump_csv(ROOT / "data" / "a007_noncompleted_diagnostics.csv", part_rows,
                list(part_rows[0].keys()) if part_rows else ["run_id", "status"])

    # Net series and Section 10 credibility across all expected combinations (never omit unobserved)
    net_long_lookup = {}
    net_ts_rows = []
    for grp, wins in WINDOWS_BY_GROUP.items():
        for comp in ("4S", "2S2D"):
            for sig in ("pos_const", "neg_const"):
                for gnum in (1, 2, 3):
                    ro = comp_map.get((grp, comp, "off", gnum))
                    rn = comp_map.get((grp, comp, sig, gnum))
                    if ro is None or rn is None:
                        continue
                    do = run_data[ro["run_id"]]
                    dn = run_data[rn["run_id"]]
                    t = dn["t"]
                    if len(t) != len(do["t"]) or float(np.max(np.abs(t - do["t"]))) > 1e-15:
                        raise RuntimeError("on/off nominal time mismatch for %s" % rn["run_id"])
                    for mname in tm.NET_METRICS:
                        ynet = dn["met"][mname] - do["met"][mname]
                        yoff = do["met"][mname]
                        yon = dn["met"][mname]
                        if mname in ("mean_edge", "V", "scale", "e01_minus_e23", "e_SD_mean",
                                     "shape_dev_norm", "mean_r_delta", "edge_rel_spread", "H", "A_base"):
                            step_ts = max(1, len(t) // 1500)
                            for ti, vn in zip(t[::step_ts], ynet[::step_ts]):
                                net_ts_rows.append(dict(group=grp, comp=comp, signal=sig, grid=gnum,
                                                        metric=mname, t=float(ti), net=float(vn)))
                        for wname, t0w, t1w in wins:
                            idxw = tm.win_slice(t, t0w, t1w)
                            if len(idxw) == 0:
                                continue
                            tw = t[idxw]
                            yw = ynet[idxw]
                            offw = yoff[idxw]
                            onw = yon[idxw]
                            e_off_w = float(np.max(np.abs(offw - offw[0])))
                            for stat in ("end", "peak_abs", "tw_mean"):
                                val, ta = tm.stat_of(tw, yw, stat)
                                onval, _ = tm.stat_of(tw, onw, stat)
                                net_long_lookup[(grp, comp, sig, mname, wname, stat, gnum)] = dict(
                                    value=val, t_at=ta, off_drift=e_off_w, on_val=onval)

    cred_rows = []
    horizon_net_rows = []
    for grp, wins in WINDOWS_BY_GROUP.items():
        for comp in ("4S", "2S2D"):
            for sig in ("pos_const", "neg_const"):
                for mname in tm.NET_METRICS:
                    for wname, _, _ in wins:
                        for stat in ("end", "peak_abs", "tw_mean"):
                            d_by_g = {g: net_long_lookup.get((grp, comp, sig, mname, wname, stat, g))
                                      for g in (1, 2, 3)}
                            cr = tm.credibility_row(grp, comp, sig, mname, wname, stat, d_by_g)
                            cred_rows.append(cr)
                            present = [g for g in (1, 2, 3) if d_by_g[g] is not None]
                            if present:
                                n1 = d_by_g[1]["value"] if d_by_g[1] is not None else ""
                                n2 = d_by_g[2]["value"] if d_by_g[2] is not None else ""
                                n3 = d_by_g[3]["value"] if d_by_g[3] is not None else ""
                                e21 = abs(d_by_g[2]["value"] - d_by_g[1]["value"]) if (d_by_g[1] is not None and d_by_g[2] is not None) else ""
                                horizon_net_rows.append(dict(
                                    group=grp, comp=comp, signal=sig, metric=mname, window=wname, stat=stat,
                                    n_grids_observed=len(present), net_g1=n1, net_g2=n2, net_g3=n3,
                                    E_grid21=e21, credibility_3grid_verdict=cr["verdict"],
                                    credibility_3grid_value=cr["credible_net"]))

    # Positive/negative odd-symmetry residual on grids where both completed
    odd_rows = []
    for grp, wins in WINDOWS_BY_GROUP.items():
        for comp in ("4S", "2S2D"):
            for gnum in (1, 2, 3):
                if not all(k in comp_map for k in [(grp, comp, "off", gnum), (grp, comp, "pos_const", gnum), (grp, comp, "neg_const", gnum)]):
                    continue
                do = run_data[comp_map[(grp, comp, "off", gnum)]["run_id"]]
                dp = run_data[comp_map[(grp, comp, "pos_const", gnum)]["run_id"]]
                dn = run_data[comp_map[(grp, comp, "neg_const", gnum)]["run_id"]]
                if len(dp["t"]) != len(dn["t"]):
                    continue
                for mname in ("mean_edge", "scale", "V", "mean_r_delta", "e01_minus_e23", "shape_dev_norm"):
                    for wname, t0w, t1w in wins:
                        idxw = tm.win_slice(dp["t"], t0w, t1w)
                        if not len(idxw):
                            continue
                        yp = dp["met"][mname] - do["met"][mname]
                        yn = dn["met"][mname] - do["met"][mname]
                        for stat in ("end", "tw_mean"):
                            vp, _ = tm.stat_of(dp["t"][idxw], yp[idxw], stat)
                            vn, _ = tm.stat_of(dn["t"][idxw], yn[idxw], stat)
                            odd_rows.append(dict(group=grp, comp=comp, grid=gnum, metric=mname, window=wname,
                                                 stat=stat, net_pos=vp, net_neg=vn, sum_pos_neg=vp + vn,
                                                 odd_ratio=abs(vp + vn) / max(abs(vp) + abs(vn), 1e-30)))
    tm.dump_csv(ROOT / "data" / "a007_odd_symmetry_residual.csv", odd_rows,
                ["group", "comp", "grid", "metric", "window", "stat", "net_pos", "net_neg", "sum_pos_neg", "odd_ratio"])

    # Prefix consistency across horizons A (0.05 s) vs H02 (0.2 s) and H12 (1.2 s)
    pref_rows = []
    for r in comp_rows:
        if r["stage"] == "A":
            continue
        ra = comp_map.get(("A", r["comp"], r["signal"], int(r["grid"])))
        if ra is None:
            continue
        da = tm.load_nom(runs_dir / (ra["run_id"] + "_nominal_states.csv"))
        db = tm.load_nom(runs_dir / (r["run_id"] + "_nominal_states.csv"))
        ncommon = int(np.sum(da["t"] <= db["t"][-1] + 1e-12))
        ncommon = min(ncommon, len(da["t"]), len(db["t"]))
        if ncommon > 0:
            pref_rows.append(dict(run_long=r["run_id"], run_short=ra["run_id"], n_common=ncommon,
                                  t_last_common=float(da["t"][ncommon - 1]),
                                  max_x_diff=float(np.max(np.abs(db["x"][:ncommon] - da["x"][:ncommon]))),
                                  max_z_diff=float(np.max(np.abs(db["z"][:ncommon] - da["z"][:ncommon])))))

    tm.dump_csv(ROOT / "data" / "a007_net_timeseries.csv", net_ts_rows, ["group", "comp", "signal", "grid", "metric", "t", "net"])
    tm.dump_csv(ROOT / "data" / "a007_net_credibility.csv", cred_rows, tm.CRED_FIELDS)
    tm.dump_csv(ROOT / "data" / "a007_multi_horizon_net.csv", horizon_net_rows,
                ["group", "comp", "signal", "metric", "window", "stat", "n_grids_observed",
                 "net_g1", "net_g2", "net_g3", "E_grid21", "credibility_3grid_verdict", "credibility_3grid_value"])
    tm.dump_csv(ROOT / "data" / "a007_prefix_check.csv", pref_rows,
                ["run_long", "run_short", "n_common", "t_last_common", "max_x_diff", "max_z_diff"])

    # Key Section 9/10 summary for mean_edge, scale, mean_r_delta, shape_dev_norm at window endpoints
    key_end_rows = [c for c in cred_rows if c["stat"] == "end" and c["metric"] in (
        "mean_edge", "scale", "mean_r_delta", "shape_dev_norm", "V", "H_over_base_edge", "e01_minus_e23", "edge_rel_spread")
        and c["window"] in ("w5ms", "w20ms", "w50ms", "w200ms", "full_run")]
    verdict_counts = {}
    for c in cred_rows:
        verdict_counts[c["verdict"]] = verdict_counts.get(c["verdict"], 0) + 1
    a_counts = {}
    for c in cred_rows:
        if c["group"] == "A":
            a_counts[c["verdict"]] = a_counts.get(c["verdict"], 0) + 1

    run_sum_lookup = {row["run_id"]: row for row in run_sum_rows}
    summary = dict(
        status_counts={},
        w_cum_harness_s=json.loads((ROOT / "data" / "run_summary.json").read_text(encoding="ascii"))["w_cum_harness_s"] if (ROOT / "data" / "run_summary.json").is_file() else "",
        B_cap=float(P["B_cap"]),
        ledger_identity_gap_max=ledger_max_gap, cum_vs_ledger_max_diff=cum_max_diff,
        off_max_dx_from_start_max=off_dx_max,
        credibility_verdict_counts_all_groups=verdict_counts,
        credibility_verdict_counts_A=a_counts,
        key_end_rows=key_end_rows,
        prefix_max_x_diff=max([p["max_x_diff"] for p in pref_rows], default=""),
        prefix_max_z_diff=max([p["max_z_diff"] for p in pref_rows], default=""),
        run_metrics_by_id=run_sum_lookup,
    )
    for r in idx_rows:
        summary["status_counts"][r["status"]] = summary["status_counts"].get(r["status"], 0) + 1
    (ROOT / "data" / "a007_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="ascii", newline="\n")

    # SVG figures from real completed trajectories
    figdir = ROOT / "data" / "figures"
    figdir.mkdir(exist_ok=True)
    grid_cols = {1: "#1f77b4", 2: "#ff7f0e", 3: "#2ca02c"}
    for grp in ("A", "H02", "H12"):
        for comp in ("4S", "2S2D"):
            for mname, unit, tag in [("mean_edge", "net mean edge (m)", "net_mean_edge"),
                                     ("mean_r_delta", "net mean radius delta (m)", "net_mean_radius"),
                                     ("shape_dev_norm", "net post-scale shape dev (-)", "net_shape_dev")]:
                ser = []
                for sig, dash_tag in (("pos_const", "pos"), ("neg_const", "neg")):
                    for gnum in (1, 2, 3):
                        ro = comp_map.get((grp, comp, "off", gnum))
                        rn = comp_map.get((grp, comp, sig, gnum))
                        if ro is None or rn is None:
                            continue
                        dn = run_data[rn["run_id"]]
                        do = run_data[ro["run_id"]]
                        y = dn["met"][mname] - do["met"][mname]
                        st = max(1, len(dn["t"]) // 1200)
                        ser.append(dict(label="%s G%d" % (dash_tag, gnum), xs=dn["t"][::st].tolist(),
                                        ys=y[::st].tolist(), color=grid_cols[gnum]))
                if ser:
                    svgplot.write_plot(figdir / ("a007_%s_%s_%s.svg" % (grp.lower(), comp, tag)),
                                       "%s %s %s net (on - off), scheme C" % (grp, comp, mname),
                                       "time t (s)", unit, ser, width=960, height=540, hlines=[(0.0, "zero")])
            # Raw mean radius delta and scale on long horizons (G1/G2 available)
            ser = []
            for sig in ("pos_const", "neg_const"):
                for gnum in (1, 2, 3):
                    rr = comp_map.get((grp, comp, sig, gnum))
                    if rr is None:
                        continue
                    dd = run_data[rr["run_id"]]
                    st = max(1, len(dd["t"]) // 1200)
                    ser.append(dict(label="%s r-h G%d (m)" % (sig, gnum), xs=dd["t"][::st].tolist(),
                                    ys=dd["met"]["mean_r_delta"][::st].tolist(), color=grid_cols[gnum]))
            if ser:
                svgplot.write_plot(figdir / ("a007_%s_%s_raw_radius_delta.svg" % (grp.lower(), comp)),
                                   "%s %s raw mean radius change (r - h)" % (grp, comp),
                                   "time t (s)", "mean r - h (m)", ser, width=960, height=540)

    print("A007_ANALYSIS_OK completed %d/%d verdicts_A %s" % (len(comp_rows), len(idx_rows), a_counts))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
