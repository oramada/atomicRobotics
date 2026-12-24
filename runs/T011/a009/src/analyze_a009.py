"""T011 a009 frozen analysis: R4 compositions, R3 symmetry/axial response, waveforms.

All Section 10 credibility rules identical to sealed a006 / a008 t011_metrics.py.
Missing grids or non-COMPLETED slots always yield UNOBSERVED_MISSING_GRID on 3-grid net
credibility; descriptive values from completed grids are reported alongside explicitly.
Pure ASCII.
"""
import sys
sys.dont_write_bytecode = True

import csv
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
REPO = ROOT.parents[2]
sys.path.insert(0, str(ROOT / "src"))

import physicsN as pn  # noqa: E402
import svgplot  # noqa: E402
import t011_metrics as tm  # noqa: E402

WIN_R4 = [("w5ms", 0.0, 0.005), ("w20ms", 0.0, 0.02), ("w50ms", 0.0, 0.05), ("full_run", None, None)]
WIN_WP04 = [("w_drive", 0.0, 0.15), ("w_on_full", 0.0, 0.20),
            ("w_rec_0p1", 0.20, 0.30), ("w_rec_all", 0.20, None), ("full_run", None, None)]
WIN_WP12 = [("w_drive", 0.0, 0.15), ("w_rec_0p1", 0.20, 0.30),
            ("w_rec_full_long", 0.20, None), ("full_run", None, None)]


def stat_of_with_fallback(t, y, stat):
    return tm.stat_of(t, y, stat)


def main():
    P4 = json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))
    P = json.loads((ROOT / "params" / "a009_params.json").read_text(encoding="ascii"))
    p = P4["physics"]
    m = pn.particle_mass(p)
    I = pn.particle_inertia(p)
    X0 = np.array(P["X0"], float)
    C0 = X0.mean(axis=0)
    R_sym = np.array(P["r3_meta"]["R_sym"], float)
    perm = P["perm_label_indices"]
    runs_dir = ROOT / "data" / "runs"

    idx_rows = list(csv.DictReader(open(ROOT / "data" / "a009_runs_index.csv", newline="", encoding="ascii")))
    comp_rows = [r for r in idx_rows if r["status"] == "COMPLETED"]
    run_data = {}
    run_sum_rows = []
    particle_rows = []
    for r in comp_rows:
        rd = tm.load_run_metrics(r, runs_dir, p, m, I)
        run_data[r["run_id"]] = rd
        rs = dict(rd["rs"])
        rs["stage"] = r["stage"]
        rs["u_type"] = r["u_type"]
        rs["exec_mode"] = r["exec_mode"]
        run_sum_rows.append(rs)
        for i in range(4):
            particle_rows.append(dict(
                run_id=r["run_id"], comp=r["comp"], signal=r["signal"], stage=r["stage"], geometry=r["geometry"],
                grid=int(r["grid"]), particle=i, z_end=float(rd["z"][-1, i]),
                dr_end_um=float(rd["met"]["dr%d" % i][-1] * 1e6),
                W_drive_i_end=rd["extra_end"]["W_drive_%d_end" % i],
                D_resp_i_end=rd["extra_end"]["D_resp_%d_end" % i]))
    tm.dump_csv(ROOT / "data" / "a009_run_metrics.csv", run_sum_rows,
                list(run_sum_rows[0].keys()) if run_sum_rows else ["run_id"])
    tm.dump_csv(ROOT / "data" / "a009_particle_work_z.csv", particle_rows,
                ["run_id", "comp", "signal", "stage", "geometry", "grid", "particle", "z_end",
                 "dr_end_um", "W_drive_i_end", "D_resp_i_end"])

    # Non-completed diagnostics
    part_rows = []
    for r in idx_rows:
        if r["status"] == "COMPLETED":
            continue
        rid = r["run_id"]
        sub_p = runs_dir / (rid + "_substeps.csv")
        info = dict(run_id=rid, group=r["group"], comp=r["comp"], signal=r["signal"], geometry=r["geometry"],
                    grid=int(r["grid"]), status=r["status"], failure_reason=r["failure_reason"][:300],
                    harness_wall_s=float(r["harness_wall_s"]), wall_cap_s=float(r["wall_cap_s"]),
                    partial_substeps_rows=0, partial_t_last="", partial_k_min="", partial_nf_depth_max="",
                    partial_q_min="", partial_q_max="", partial_d_min="", summary_core_exists=int((runs_dir / (rid + "_summary_core.json")).is_file()))
        if sub_p.is_file() and sub_p.stat().st_size > 0:
            try:
                with open(sub_p, newline="", encoding="ascii") as fh:
                    ts, ks, nfs, qs, ds = [], [], [], [], []
                    for row in csv.DictReader(fh):
                        if row.get("t_end") not in (None, ""): ts.append(float(row["t_end"]))
                        if row.get("k") not in (None, ""): ks.append(float(row["k"]))
                        if row.get("nf_depth") not in (None, ""): nfs.append(int(float(row["nf_depth"])))
                        if row.get("q_post_min") not in (None, ""): qs.append(float(row["q_post_min"]))
                        if row.get("d_post_min") not in (None, ""): ds.append(float(row["d_post_min"]))
                    info["partial_substeps_rows"] = len(ts)
                    if ts: info["partial_t_last"] = max(ts)
                    if ks: info["partial_k_min"] = min(ks)
                    if nfs: info["partial_nf_depth_max"] = max(nfs)
                    if qs:
                        info["partial_q_min"] = min(qs); info["partial_q_max"] = max(qs)
                    if ds: info["partial_d_min"] = min(ds)
            except Exception as exc:
                info["failure_reason"] += "|diag_exc:" + str(exc)[:60]
        part_rows.append(info)
    part_fields = ["run_id", "group", "comp", "signal", "geometry", "grid", "status", "failure_reason",
                   "harness_wall_s", "wall_cap_s", "partial_substeps_rows", "partial_t_last", "partial_k_min",
                   "partial_nf_depth_max", "partial_q_min", "partial_q_max", "partial_d_min", "summary_core_exists"]
    tm.dump_csv(ROOT / "data" / "a009_noncompleted_diagnostics.csv", part_rows, part_fields)

    # Lookups by (stage, geometry, comp, signal, grid)
    cmap = {}
    for r in comp_rows:
        cmap[(r["stage"], r["geometry"], r["comp"], r["signal"], int(r["grid"]))] = r

    def get_pair(stage, geom, comp, sig, gnum):
        ro = cmap.get((stage, geom, comp, "off", gnum))
        rn = cmap.get((stage, geom, comp, sig, gnum))
        if ro is None or rn is None:
            return None, None
        do, dn = run_data[ro["run_id"]], run_data[rn["run_id"]]
        if len(dn["t"]) != len(do["t"]) or (len(dn["t"]) and float(np.max(np.abs(dn["t"] - do["t"]))) > 1e-15):
            raise RuntimeError("on/off time mismatch %s" % rn["run_id"])
        return do, dn

    # Section 10 net credibility for R4 (5 comps) and WP04 / WP12 pulse
    cred_rows = []
    net_ts_rows = []
    cred_lookup = {}
    spec_groups = [
        ("R4", "R4", "X0", list(P["comps"].keys()), ["pos_const"], WIN_R4, (1, 2, 3)),
        ("WP04", "WP04", "X0", ["4S", "2S2D"], ["pulse_pos"], WIN_WP04, (1, 2, 3)),
        ("WP12", "WP12", "X0", ["4S"], ["pulse_pos"], WIN_WP12, (1, 2, 3)),
    ]
    for label, stage, geom, comps, sigs, wins, grids in spec_groups:
        for comp in comps:
            for sig in sigs:
                for mname in tm.NET_METRICS:
                    for gnum in grids:
                        do, dn = get_pair(stage, geom, comp, sig, gnum)
                        if do is None or dn is None or mname not in dn["met"]:
                            continue
                        ynet = dn["met"][mname] - do["met"][mname]
                        t = dn["t"]
                        if mname in ("mean_edge", "scale", "mean_r_delta", "shape_dev_norm", "e01_minus_e23", "H", "V"):
                            st = max(1, len(t) // 1200)
                            for ti, vn in zip(t[::st], ynet[::st]):
                                net_ts_rows.append(dict(group=label, comp=comp, signal=sig, grid=gnum,
                                                        metric=mname, t=float(ti), net=float(vn)))
                    for wname, t0w, t1w in wins:
                        vals = {}
                        for gnum in grids:
                            do, dn = get_pair(stage, geom, comp, sig, gnum)
                            if do is None or dn is None:
                                continue
                            t = dn["t"]
                            idxw = tm.win_slice(t, t0w, t1w)
                            if len(idxw) == 0:
                                continue
                            yw = (dn["met"][mname] - do["met"][mname])[idxw]
                            offw = do["met"][mname][idxw]
                            onw = dn["met"][mname][idxw]
                            eoff = float(np.max(np.abs(offw - offw[0])))
                            for stat in ("end", "peak_abs", "tw_mean"):
                                v, ta = tm.stat_of(t[idxw], yw, stat)
                                ov, _ = tm.stat_of(t[idxw], onw, stat)
                                vals[(gnum, stat)] = dict(value=v, t_at=ta, off_drift=eoff, on_val=ov)
                        for stat in ("end", "peak_abs", "tw_mean"):
                            d_by_g = {g: vals.get((g, stat)) for g in (1, 2, 3)}
                            cr = tm.credibility_row(label, comp, sig, mname, wname, stat, d_by_g)
                            cred_rows.append(cr)
                            cred_lookup[(label, comp, sig, mname, wname, stat)] = cr
    tm.dump_csv(ROOT / "data" / "a009_net_credibility.csv", cred_rows, tm.CRED_FIELDS)
    tm.dump_csv(ROOT / "data" / "a009_net_timeseries.csv", net_ts_rows,
                ["group", "comp", "signal", "grid", "metric", "t", "net"])

    # R4 summary table (on vs off net and Section 10 credibility for mean_edge, e01-e23, H, shape)
    r4_sum = []
    r4_sum_fields = ["comp", "window", "metric", "net_g1", "net_g2", "net_g3", "E_grid32", "U_num",
                     "sign_fine_ok", "credible_net", "screen_10x", "verdict", "on_g3_value"]
    for comp in P["comp_order_r4"]:
        for wname in ("w5ms", "w50ms", "full_run"):
            for mname in ("mean_edge", "scale", "mean_r_delta", "V", "e01_minus_e23", "H", "A_base",
                          "shape_dev_norm", "H_over_base_edge", "edge_rel_spread"):
                cr = cred_lookup.get(("R4", comp, "pos_const", mname, wname, "end"))
                if cr is None:
                    continue
                on_g3 = ""
                if cr["net_g3"] != "" and wname in ("w5ms", "w50ms", "full_run"):
                    # Retrieve on-value from G3 pair at window end
                    do, dn = get_pair("R4", "X0", comp, "pos_const", 3)
                    if dn is not None:
                        t0w, t1w = dict((w[0], (w[1], w[2])) for w in WIN_R4)[wname]
                        idxw = tm.win_slice(dn["t"], t0w, t1w)
                        if len(idxw):
                            on_g3 = float(dn["met"][mname][idxw][-1])
                row = {k: cr[k] for k in ("comp", "metric", "net_g1", "net_g2", "net_g3", "E_grid32",
                                          "U_num", "sign_fine_ok", "credible_net", "screen_10x", "verdict")}
                row["window"] = wname
                row["on_g3_value"] = on_g3
                r4_sum.append(row)
    tm.dump_csv(ROOT / "data" / "a009_r4_net_summary.csv", r4_sum, r4_sum_fields)

    # R3 axial and base/lateral symmetry metrics on canonical 3S1D (from R4 stage)
    r3_rows = []
    r3_fields = ["quantity", "unit", "on_g1", "on_g2", "on_g3", "net_g1", "net_g2", "net_g3", "window"]
    r3_quant = [
        ("H", "m", lambda rd: rd["met"]["H"]),
        ("A_base", "m^2", lambda rd: rd["met"]["A_base"]),
        ("base_edge_mean", "m", lambda rd: rd["met"]["base_edge_mean"]),
        ("base_edge_rel_spread", "-", lambda rd: rd["met"]["base_edge_rel_spread"]),
        ("lat_edge_mean", "m", lambda rd: rd["met"]["lat_edge_mean"]),
        ("lat_edge_rel_spread", "-", lambda rd: rd["met"]["lat_edge_rel_spread"]),
        ("L_apb_apex_to_basecentroid", "m", lambda rd: rd["met"]["L_apb"]),
        ("axis_proj_on_initial_axis", "m", lambda rd: rd["met"]["axis_proj"]),
        ("axis_cos_to_initial_u0", "-", lambda rd: rd["met"]["axis_cos_to_u0"]),
        ("dr_apex_particle0_m", "m", lambda rd: rd["met"]["dr0"]),
        ("dr_base_mean_S_m", "m", lambda rd: (rd["met"]["dr1"] + rd["met"]["dr2"] + rd["met"]["dr3"]) / 3.0),
        ("shape_dev_um", "um", lambda rd: rd["met"]["shape_dev_um"]),
    ]
    for wname, t0w, t1w in [("w5ms", 0.0, 0.005), ("w50ms", 0.0, 0.05), ("full_run", None, None)]:
        for qname, unit, fn in r3_quant:
            row = dict(quantity=qname, unit=unit, window=wname)
            for g in (1, 2, 3):
                do, dn = get_pair("R4", "X0", "3S1D", "pos_const", g)
                onv, netv = "", ""
                if dn is not None and do is not None:
                    idxw = tm.win_slice(dn["t"], t0w, t1w)
                    if len(idxw):
                        ya = fn(dn)[idxw]
                        yb = fn(do)[idxw]
                        onv = float(ya[-1])
                        netv = float(ya[-1] - yb[-1])
                row["on_g%d" % g] = onv
                row["net_g%d" % g] = netv
            r3_rows.append(row)
    tm.dump_csv(ROOT / "data" / "a009_r3_axial_symmetry.csv", r3_rows, r3_fields)

    # R3 equivariance and label-permutation symmetry checks (program symmetry, NOT new mechanical design)
    equiv_rows = []
    equiv_fields = ["check_type", "grid", "T", "max_pos_err_m", "max_net_pos_err_m", "peak_net_disp_can_m",
                    "pass_threshold_m", "equiv_pass", "net_H_abs_diff_max_m", "net_A_base_abs_diff_max_m",
                    "note"]
    for g in (1, 2, 3):
        do_c, dn_c = get_pair("R4", "X0", "3S1D", "pos_const", g)
        do_r, dn_r = get_pair("R3S", "Xrot", "3S1D", "pos_const", g)
        if dn_c is not None and dn_r is not None:
            tc, tr = dn_c["t"], dn_r["t"]
            n = min(len(tc), len(tr))
            tmatch = (n == len(tc) == len(tr)) and float(np.max(np.abs(tc - tr))) <= 1e-12
            if n > 0 and float(np.max(np.abs(tc[:n] - tr[:n]))) <= 1e-12:
                xc = dn_c["x"][:n] - C0  # centered positions
                xr = dn_r["x"][:n] - C0
                # Rotate canonical by R_sym: (R @ v) for v row vector = R @ v^T -> in numpy (v @ R.T)
                pred_xr = xc @ R_sym.T
                pos_err = float(np.max(np.linalg.norm(xr - pred_xr, axis=2)))
                nc = (dn_c["x"][:n] - do_c["x"][:n]) if do_c is not None else None
                nr = (dn_r["x"][:n] - do_r["x"][:n]) if do_r is not None else None
                net_err, net_h_d, net_a_d, peak_net = "", "", "", ""
                if nc is not None and nr is not None:
                    net_err = float(np.max(np.linalg.norm(nr - (nc @ R_sym.T), axis=2)))
                    peak_net = float(np.max(np.linalg.norm(nc, axis=2)))
                    nh_c = (dn_c["met"]["H"][:n] - do_c["met"]["H"][:n])
                    nh_r = (dn_r["met"]["H"][:n] - do_r["met"]["H"][:n])
                    na_c = (dn_c["met"]["A_base"][:n] - do_c["met"]["A_base"][:n])
                    na_r = (dn_r["met"]["A_base"][:n] - do_r["met"]["A_base"][:n])
                    net_h_d = float(np.max(np.abs(nh_r - nh_c)))
                    net_a_d = float(np.max(np.abs(na_r - na_c)))
                thresh = max(1e-10, 0.02 * peak_net) if net_err != "" else 1e-10
                equiv_rows.append(dict(
                    check_type="spatial_rotation_R_sym_D_vertex0_to_vertex1", grid=g, T=0.05,
                    max_pos_err_m=pos_err, max_net_pos_err_m=net_err, peak_net_disp_can_m=peak_net,
                    pass_threshold_m=thresh, equiv_pass=bool(pos_err <= thresh),
                    net_H_abs_diff_max_m=net_h_d, net_A_base_abs_diff_max_m=net_a_d,
                    note="same particle labels in rotated geometry; time vectors identical to 1e-12" if tmatch else "prefix compared"))

    for g in (1, 2):
        do_c, dn_c = get_pair("R4", "X0", "3S1D", "pos_const", g)
        do_p, dn_p = get_pair("R3S", "Xperm_pos", "3S1D", "pos_const", g)
        if dn_c is not None and dn_p is not None:
            n = min(len(dn_c["t"]), len(dn_p["t"]))
            if n > 0 and float(np.max(np.abs(dn_c["t"][:n] - dn_p["t"][:n]))) <= 1e-12:
                # Row i of perm run starts at X0[perm[i]], so expect x_perm(t, i) = x_can(t, perm[i])
                pos_err = float(np.max(np.linalg.norm(dn_p["x"][:n] - dn_c["x"][:n][:, perm, :], axis=2)))
                net_err, peak_net, net_h_d, net_a_d = "", "", "", ""
                if do_c is not None and do_p is not None:
                    nc = dn_c["x"][:n] - do_c["x"][:n]
                    np_run = dn_p["x"][:n] - do_p["x"][:n]
                    net_err = float(np.max(np.linalg.norm(np_run - nc[:, perm, :], axis=2)))
                    peak_net = float(np.max(np.linalg.norm(nc, axis=2)))
                    net_h_d = float(np.max(np.abs((dn_p["met"]["H"][:n] - do_p["met"]["H"][:n]) - (dn_c["met"]["H"][:n] - do_c["met"]["H"][:n]))))
                    net_a_d = float(np.max(np.abs((dn_p["met"]["A_base"][:n] - do_p["met"]["A_base"][:n]) - (dn_c["met"]["A_base"][:n] - do_c["met"]["A_base"][:n]))))
                thresh = max(1e-10, 0.02 * peak_net) if net_err != "" else 1e-10
                equiv_rows.append(dict(
                    check_type="label_permutation_swap_0_2_pos_only", grid=g, T=0.05,
                    max_pos_err_m=pos_err, max_net_pos_err_m=net_err, peak_net_disp_can_m=peak_net,
                    pass_threshold_m=thresh, equiv_pass=bool(pos_err <= thresh),
                    net_H_abs_diff_max_m=net_h_d, net_A_base_abs_diff_max_m=net_a_d,
                    note="positions row-permuted by [2,1,0,3] with materials by particle row unchanged; exact relabelling expected"))
    tm.dump_csv(ROOT / "data" / "a009_r3_equivariance.csv", equiv_rows, equiv_fields)

    # Cross-attempt determinism check vs sealed a006 (fresh 4S runs in a009 vs sealed a006 runs)
    det_rows = []
    for sig in ("off", "pos_const"):
        for g in (1, 2, 3):
            rr = cmap.get(("R4", "X0", "4S", sig, g))
            if rr is None:
                continue
            a6_base = REPO / "runs" / "T011" / "a006" / "data" / "runs" / ("b0_4S_%s_g%d" % (sig, g))
            a6_sc = json.loads((a6_base.parent / (a6_base.name + "_summary_core.json")).read_text(encoding="ascii"))
            if a6_sc.get("status") != "COMPLETED":
                continue
            da6 = tm.load_nom(a6_base.parent / (a6_base.name + "_nominal_states.csv"))
            da9 = tm.load_nom(runs_dir / (rr["run_id"] + "_nominal_states.csv"))
            n = min(len(da6["t"]), len(da9["t"]))
            det_rows.append(dict(run_a009=rr["run_id"], run_a006="b0_4S_%s_g%d" % (sig, g),
                                 n_a009=len(da9["t"]), n_a006=len(da6["t"]), n_common=n,
                                 max_x_diff=float(np.max(np.abs(da9["x"][:n] - da6["x"][:n]))),
                                 max_z_diff=float(np.max(np.abs(da9["z"][:n] - da6["z"][:n]))),
                                 bit_identical=bool(len(da9["t"]) == len(da6["t"]) and
                                                    np.array_equal(da9["x"][:n], da6["x"][:n]) and
                                                    np.array_equal(da9["z"][:n], da6["z"][:n]))))
    tm.dump_csv(ROOT / "data" / "a009_determinism_check.csv", det_rows,
                ["run_a009", "run_a006", "n_a009", "n_a006", "n_common", "max_x_diff", "max_z_diff", "bit_identical"])

    # Pulse recovery table (only from real completed pulse runs)
    pulse_rows = []
    for stage, label, comps, wins, t_long in [
        ("WP04", "WP04", ("4S", "2S2D"), WIN_WP04, 0.4),
        ("WP12", "WP12", ("4S",), WIN_WP12, 1.2),
    ]:
        for comp in comps:
            for g in (1, 2, 3):
                do, dn = get_pair(stage, "X0", comp, "pulse_pos", g)
                if do is None or dn is None:
                    continue
                t = dn["t"]
                t_end = float(t[-1])
                idx_020 = tm.win_slice(t, None, 0.20)
                if not len(idx_020):
                    continue
                i20 = int(idx_020[-1])
                mlist = ["mean_edge", "mean_r_delta", "scale", "V"]
                for mname in mlist:
                    ynet = dn["met"][mname] - do["met"][mname]
                    v0 = float(ynet[i20])
                    vend = float(ynet[-1])
                    i30 = tm.win_slice(t, None, 0.30)
                    v03 = float(ynet[i30[-1]]) if len(i30) else ""
                    dt_rec = max(0.0, t_end - 0.20)
                    half_dt = ""
                    after = np.nonzero(np.abs(ynet[i20:]) <= 0.5 * abs(v0))[0] if v0 != 0.0 else np.array([], int)
                    if len(after):
                        half_dt = float(t[i20 + int(after[0])] - 0.20)
                    cr_rec = cred_lookup.get((label, comp, "pulse_pos", mname,
                                              "w_rec_all" if stage == "WP04" else "w_rec_full_long", "end"))
                    idx_plat = tm.win_slice(t, P["pulse_plateau_start_s"], 0.15)
                    peak_plat = float(np.max(np.abs(ynet[idx_plat]))) if len(idx_plat) else ""
                    pulse_rows.append(dict(
                        group=label, comp=comp, grid=g, metric=mname, T=t_end, t_off_complete=0.20,
                        net_at_0p15=float(ynet[idx_plat[-1]]) if len(idx_plat) else "",
                        net_peak_abs_plateau_0p05_0p15=peak_plat,
                        net_at_switch_off_0p20=v0, net_at_end=vend, net_at_0p30=v03,
                        recovery_frac_abs_end=(1.0 - abs(vend) / abs(v0) if v0 != 0.0 else ""),
                        recovery_frac_signed_end=((v0 - vend) / v0 if v0 != 0.0 else ""),
                        recovery_frac_abs_at_0p30=(1.0 - abs(v03) / abs(v0) if (v03 != "" and v0 != 0.0) else ""),
                        half_net_decay_time_after_0p20_s=half_dt,
                        dt_recovery_observed_s=dt_rec,
                        isolated_z_recovery_frac_tauS=1.0 - math.exp(-dt_rec / float(P["tau_S_s"])),
                        isolated_z_recovery_frac_tauD=1.0 - math.exp(-dt_rec / float(P["tau_D_s"])),
                        three_grid_mean_edge_verdict=(cr_rec["verdict"] if mname == "mean_edge" else ""),
                        section10_end_verdict=(cr_rec["verdict"] if cr_rec else "")))
    tm.dump_csv(ROOT / "data" / "a009_pulse_recovery.csv", pulse_rows,
                ["group", "comp", "grid", "metric", "T", "t_off_complete", "net_at_0p15",
                 "net_peak_abs_plateau_0p05_0p15", "net_at_switch_off_0p20", "net_at_end", "net_at_0p30",
                 "recovery_frac_abs_end", "recovery_frac_signed_end", "recovery_frac_abs_at_0p30",
                 "half_net_decay_time_after_0p20_s", "dt_recovery_observed_s",
                 "isolated_z_recovery_frac_tauS", "isolated_z_recovery_frac_tauD",
                 "three_grid_mean_edge_verdict", "section10_end_verdict"])

    # Single-grid long horizon descriptive table (explicitly NOT 3-grid credible)
    sg_rows = []
    for wname, t0w, t1w in WIN_WP12:
        for mname in ("mean_edge", "scale", "mean_r_delta", "shape_dev_norm", "V", "H", "A_base"):
            cr = cred_lookup.get(("WP12", "4S", "pulse_pos", mname, wname, "end"))
            if cr is not None:
                sg_rows.append(dict(scope="G1_only_long_horizon_exploratory", T=1.2, window=wname, stat="end",
                                    metric=mname, net_g1=cr["net_g1"], three_grid_verdict=cr["verdict"]))
    tm.dump_csv(ROOT / "data" / "a009_single_grid_long.csv", sg_rows,
                ["scope", "T", "window", "stat", "metric", "net_g1", "three_grid_verdict"])

    # Periodic sine cycle repeatability on exact 64-phase grid
    cyc_rows = []
    phase_curve_rows = []
    N_phase = int(P["sine_n_phase"])
    P_sig = float(P["sine_period_s"])
    for comp, g in (("4S", 1), ("4S", 2), ("2S2D", 1), ("2S2D", 2)):
        do, dn = get_pair("WS06", "X0", comp, "periodic_sine", g)
        if do is None or dn is None:
            continue
        t = dn["t"]
        k = float(dn["r"]["k_cell"])
        # Precompute index grids for cycles 0, 1, 2
        idx_cyc = []
        max_phase_err = 0.0
        for c in range(3):
            idxs = []
            for j in range(N_phase):
                t_target = c * P_sig + j * (P_sig / N_phase)
                ii = int(round(t_target / k))
                ii = min(max(ii, 0), len(t) - 1)
                max_phase_err = max(max_phase_err, abs(float(t[ii]) - t_target))
                idxs.append(ii)
            idx_cyc.append(np.array(idxs, int))
        for mname in ("mean_edge", "mean_r_delta", "scale", "mean_z"):
            ynet = dn["met"][mname] - do["met"][mname]
            ys = [ynet[idx_cyc[c]] for c in range(3)]
            means = [float(np.mean(y)) for y in ys]
            acs = [y - np.mean(y) for y in ys]
            rms_ac = [float(np.sqrt(np.mean(a * a))) for a in acs]
            rms_d12 = float(np.sqrt(np.mean((acs[1] - acs[0]) ** 2)))
            rms_d23 = float(np.sqrt(np.mean((acs[2] - acs[1]) ** 2)))
            cyc_rows.append(dict(
                comp=comp, grid=g, metric=mname, n_cycles=3, n_phase=N_phase, period_s=P_sig,
                max_phase_time_err_s=max_phase_err,
                cyc_mean_0=means[0], cyc_mean_1=means[1], cyc_mean_2=means[2],
                cyc_mean_drift_0_1=means[1] - means[0], cyc_mean_drift_1_2=means[2] - means[1],
                ac_rms_0=rms_ac[0], ac_rms_1=rms_ac[1], ac_rms_2=rms_ac[2],
                abs_rms_diff_c1_c2=rms_d12, abs_rms_diff_c2_c3=rms_d23,
                rel_shape_diff_c1_c2=(rms_d12 / rms_ac[1] if rms_ac[1] > 0 else ""),
                rel_shape_diff_c2_c3=(rms_d23 / rms_ac[2] if rms_ac[2] > 0 else ""),
                three_grid_note="UNOBSERVED_MISSING_GRID (G3 not run at T=0.6 s)" if int(g) in (1, 2) else ""))
            for c in range(3):
                for j in range(N_phase):
                    ii = int(idx_cyc[c][j])
                    phase_curve_rows.append(dict(comp=comp, grid=g, metric=mname, cycle=c, phase_index=j,
                                                 t=float(t[ii]), net=float(ynet[ii])))
    tm.dump_csv(ROOT / "data" / "a009_periodic_cycles.csv", cyc_rows,
                ["comp", "grid", "metric", "n_cycles", "n_phase", "period_s", "max_phase_time_err_s",
                 "cyc_mean_0", "cyc_mean_1", "cyc_mean_2", "cyc_mean_drift_0_1", "cyc_mean_drift_1_2",
                 "ac_rms_0", "ac_rms_1", "ac_rms_2", "abs_rms_diff_c1_c2", "abs_rms_diff_c2_c3",
                 "rel_shape_diff_c1_c2", "rel_shape_diff_c2_c3", "three_grid_note"])
    tm.dump_csv(ROOT / "data" / "a009_periodic_phase_curves.csv", phase_curve_rows,
                ["comp", "grid", "metric", "cycle", "phase_index", "t", "net"])

    # Summary JSON
    vcounts = {}
    for cr in cred_rows:
        key = cr["group"] + ":" + cr["verdict"]
        vcounts[key] = vcounts.get(key, 0) + 1
    status_counts = {}
    for r in idx_rows:
        status_counts[r["status"]] = status_counts.get(r["status"], 0) + 1
    run_sum = json.loads((ROOT / "data" / "run_summary.json").read_text(encoding="ascii")) if (ROOT / "data" / "run_summary.json").is_file() else {}
    summary = dict(
        status_counts=status_counts, w_cum_harness_s=run_sum.get("w_cum_harness_s", ""),
        budget_stopped=run_sum.get("budget_stopped", ""), B_cap=float(P["B_cap"]),
        credibility_verdict_counts=vcounts,
        r4_mean_edge_net_end_summary=[r for r in r4_sum if r["metric"] == "mean_edge" and r["window"] in ("w5ms", "w50ms")],
        r3_equivariance=equiv_rows,
        determinism_vs_a006=det_rows,
        pulse_recovery_mean_edge=[r for r in pulse_rows if r["metric"] == "mean_edge"],
        pulse_recovery_radius=[r for r in pulse_rows if r["metric"] == "mean_r_delta"],
        periodic_cycles_mean_edge=[r for r in cyc_rows if r["metric"] == "mean_edge"],
        ledger_identity_gap_max=max([float(rd["rs"]["ledger_identity_gap"]) for rd in run_data.values()], default=0.0),
    )
    (ROOT / "data" / "a009_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="ascii", newline="\n")

    # SVG plots from real completed trajectories
    figdir = ROOT / "data" / "figures"
    figdir.mkdir(exist_ok=True)
    gc = {1: "#1f77b4", 2: "#ff7f0e", 3: "#2ca02c"}
    for comp in P["comp_order_r4"]:
        for mname, unit, tag in [("mean_edge", "net mean edge (m)", "net_mean_edge"),
                                 ("e01_minus_e23", "net e01 - e23 (m)", "net_e01_e23")]:
            ser = []
            for g in (1, 2, 3):
                do, dn = get_pair("R4", "X0", comp, "pos_const", g)
                if do is None or dn is None:
                    continue
                y = dn["met"][mname] - do["met"][mname]
                st = max(1, len(dn["t"]) // 1200)
                ser.append(dict(label="G%d" % g, xs=dn["t"][::st].tolist(), ys=y[::st].tolist(), color=gc[g]))
            if ser:
                svgplot.write_plot(figdir / ("a009_r4_%s_%s.svg" % (comp, tag)),
                                   "R4 %s pos_const %s net (on - off)" % (comp, mname), "time t (s)", unit,
                                   ser, width=960, height=540, hlines=[(0.0, "zero")])
    for mname, tag in [("H", "net_H"), ("L_apb", "net_L_apb")]:
        ser = []
        for g in (1, 2, 3):
            do, dn = get_pair("R4", "X0", "3S1D", "pos_const", g)
            if do is not None and dn is not None:
                y = dn["met"][mname] - do["met"][mname]
                ser.append(dict(label="canon G%d" % g, xs=dn["t"].tolist(), ys=y.tolist(), color=gc[g]))
        for g in (1, 2):
            do, dn = get_pair("R3S", "Xrot", "3S1D", "pos_const", g)
            if do is not None and dn is not None and g <= 2:
                y = dn["met"][mname] - do["met"][mname]
                ser.append(dict(label="rot G%d" % g, xs=dn["t"].tolist(), ys=y.tolist(), color="#9467bd" if g == 1 else "#d62728"))
        if ser:
            svgplot.write_plot(figdir / ("a009_r3_%s.svg" % tag), "R3 3S1D canonical vs rotated net %s" % mname,
                               "time t (s)", mname + " net (m)", ser, width=960, height=540, hlines=[(0.0, "zero")])
    for stage, comp, tag, sig in [("WP04", "4S", "pulse_4S", "pulse_pos"), ("WP04", "2S2D", "pulse_2S2D", "pulse_pos"),
                                  ("WP12", "4S", "pulse_long_4S", "pulse_pos")]:
        ser = []
        for g in (1, 2, 3):
            do, dn = get_pair(stage, "X0", comp, sig, g)
            if do is None or dn is None:
                continue
            y = dn["met"]["mean_edge"] - do["met"]["mean_edge"]
            st = max(1, len(dn["t"]) // 1500)
            ser.append(dict(label="G%d" % g, xs=dn["t"][::st].tolist(), ys=y[::st].tolist(), color=gc[g]))
        if ser:
            svgplot.write_plot(figdir / ("a009_%s_net_mean_edge.svg" % tag), "%s %s net mean edge (pulse off ramp ends 0.20 s)" % (comp, sig),
                               "time t (s)", "net mean edge (m)", ser, width=960, height=540, hlines=[(0.0, "zero")])
        ser2 = []
        for g in (1, 2, 3):
            do, dn = get_pair(stage, "X0", comp, sig, g)
            if do is None or dn is None:
                continue
            y = dn["met"]["mean_r_delta"] - do["met"]["mean_r_delta"]
            st = max(1, len(dn["t"]) // 1500)
            ser2.append(dict(label="G%d" % g, xs=dn["t"][::st].tolist(), ys=y[::st].tolist(), color=gc[g]))
        if ser2:
            svgplot.write_plot(figdir / ("a009_%s_net_radius_delta.svg" % tag), "%s %s net mean radius change" % (comp, sig),
                               "time t (s)", "net (r - h) (m)", ser2, width=960, height=540, hlines=[(0.0, "zero")])
    for comp in ("4S", "2S2D"):
        ser = []
        for g in (1, 2):
            do, dn = get_pair("WS06", "X0", comp, "periodic_sine", g)
            if do is None or dn is None:
                continue
            y = dn["met"]["mean_edge"] - do["met"]["mean_edge"]
            ser.append(dict(label="sine G%d" % g, xs=dn["t"].tolist(), ys=y.tolist(), color=gc[g]))
        if ser:
            svgplot.write_plot(figdir / ("a009_sine_%s_net_mean_edge.svg" % comp),
                               "Periodic sine u=0.15 sin(2 pi 5 t) %s net mean edge (cycles 0.2 s)" % comp,
                               "time t (s)", "net mean edge (m)", ser, width=960, height=540, hlines=[(0.0, "zero")])

    print("A009_ANALYSIS_OK completed %d/%d verdicts %s" % (len(comp_rows), len(idx_rows), vcounts))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
