"""T010 a006 analysis-only: F-A..F-D friction refinement vs g6/g7 and each other.

Reads only sealed outputs. Writes all tables, figures and summaries under the
attempt directory with exclusive-create helpers.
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
sys.path.insert(0, str(ROOT / "src"))
from common_t008 import write_csv_x, write_json_x, sha256_file  # noqa: E402
import tw_rms  # noqa: E402
import svgplot  # noqa: E402

A002 = REPO / "runs" / "T009" / "a002"
A010 = REPO / "runs" / "T009" / "a010"
A005 = REPO / "runs" / "T010" / "a005"

FIELDS = ("x", "v", "w", "z")
TOL = dict(x=1e-5, v=1e-3, w=1e-2, z=1e-5)
T_END = 0.005
T_EARLY = 0.0003125
PAIR_IDS = ("01", "02", "12")

RUN_CFG = [
    dict(label="F_A", method="T009-C", grid=3, lim=1.0, dir=A010 / "data" / "runs",
         rid="c_g3", src="T009 a010"),
    dict(label="C_g4", method="T009-C", grid=4, lim=1.0, dir=A010 / "data" / "runs",
         rid="c_g4", src="T009 a010"),
    dict(label="F_B", method="T009-C", grid=3, lim=0.5, dir=A005 / "data" / "runs",
         rid="f_b", src="T010 a005"),
    dict(label="F_C", method="T009-C", grid=3, lim=0.25, dir=A005 / "data" / "runs",
         rid="f_c", src="T010 a005"),
    dict(label="F_D", method="T009-C", grid=4, lim=0.5, dir=A005 / "data" / "runs",
         rid="f_d", src="T010 a005"),
    dict(label="g6", method="T009-A", grid=6, lim=0.0, dir=A002 / "data" / "runs",
         rid="p1_exp5_g6", src="T009 a002"),
    dict(label="g7", method="T009-A", grid=7, lim=0.0, dir=A002 / "data" / "runs",
         rid="p1_exp5_g7", src="T009 a002"),
]

COMPARISONS = [
    ("F_A", "g7", "vs_ref_g7"), ("F_B", "g7", "vs_ref_g7"),
    ("F_C", "g7", "vs_ref_g7"), ("F_D", "g7", "vs_ref_g7"),
    ("F_A", "g6", "vs_ref_g6"), ("F_B", "g6", "vs_ref_g6"),
    ("F_C", "g6", "vs_ref_g6"), ("F_D", "g6", "vs_ref_g6"),
    ("F_A", "F_B", "self_lim"), ("F_B", "F_C", "self_lim"),
    ("F_A", "F_C", "self_lim"),
    ("F_B", "F_D", "self_grid"),
    ("g6", "g7", "ref_self"),
    ("C_g4", "F_A", "schemeC_grid"),
]


def read_csv(path):
    with open(path, "r", encoding="ascii", newline="") as fh:
        return list(csv.DictReader(fh))


def load_series(path):
    rows = read_csv(path)
    n = len(rows)
    t = np.empty(n)
    x = np.empty((n, 3, 3))
    v = np.empty((n, 3, 3))
    w = np.empty((n, 3, 3))
    z = np.empty((n, 3))
    for ri, r in enumerate(rows):
        t[ri] = float(r["t"])
        for i in range(3):
            for k in range(3):
                x[ri, i, k] = float(r["x%d_%d" % (i, k)])
                v[ri, i, k] = float(r["v%d_%d" % (i, k)])
                w[ri, i, k] = float(r["w%d_%d" % (i, k)])
            z[ri, i] = float(r["z%d" % i])
    return dict(t=t, x=x, v=v, w=w, z=z, n=n)


def load_run(cfg):
    d = cfg["dir"]
    rid = cfg["rid"]
    nom = load_series(d / (rid + "_nominal_states.csv"))
    trj = load_series(d / (rid + "_trajectory.csv"))
    if abs(nom["t"][0]) > 0.0:
        raise ValueError("nominal first time not zero: " + rid)
    # extend trajectory with t=0 node from nominal row 0
    ext = dict(t=np.concatenate([[0.0], trj["t"]]))
    for f in FIELDS:
        ext[f] = np.concatenate([nom[f][0:1], trj[f]], axis=0)
    if abs(ext["t"][-1] - T_END) > 1e-12:
        raise ValueError("trajectory does not end at T_END: " + rid)
    if not np.all(np.diff(ext["t"]) > 0.0):
        raise ValueError("trajectory time not strictly increasing: " + rid)
    for f in FIELDS:
        if not np.all(np.isfinite(ext[f])) or not np.all(np.isfinite(nom[f])):
            raise ValueError("non-finite state value: " + rid)
    sm = json.loads((d / (rid + "_summary_core.json")).read_text(encoding="ascii"))
    ev = json.loads((d / (rid + "_events.json")).read_text(encoding="ascii"))
    out = dict(cfg)
    out.update(nom=nom, trj=trj, ext=ext, sm=sm, ev=ev)
    return out


def interp_run(run, tgrid, key="ext"):
    arrs = run[key]
    out = {}
    for f in FIELDS:
        a = arrs[f]
        flat = a.reshape(a.shape[0], -1)
        vals = np.empty((len(tgrid), flat.shape[1]))
        for j in range(flat.shape[1]):
            vals[:, j] = np.interp(tgrid, arrs["t"], flat[:, j])
        out[f] = vals.reshape((len(tgrid),) + a.shape[1:])
    return out


def flatten(A):
    return A.reshape(A.shape[0], -1)


def metrics(ta, Da, Db):
    D = Da - Db
    rms = tw_rms.plain_rms(D)
    tw = tw_rms.tw_rms_trap(ta, D)
    ad = np.abs(D)
    idx = np.unravel_index(int(np.argmax(ad)), ad.shape)
    return dict(n=int(len(ta)), rms=float(rms), rms_tw=float(tw),
                max_abs=float(ad[idx]), max_abs_t=float(ta[idx[0]]))


def main():
    # ---------------- load ----------------
    runs = {}
    for cfg in RUN_CFG:
        runs[cfg["label"]] = load_run(cfg)

    nom_t = runs["F_A"]["nom"]["t"]
    n_nom = len(nom_t)
    if n_nom != 65 or abs(nom_t[-1] - T_END) > 1e-12:
        raise ValueError("unexpected F_A nominal grid")
    # align every run's nominal grid to the 65 F_A times
    for lab, r in runs.items():
        tn = r["nom"]["t"]
        idx = []
        for tt in nom_t:
            j = int(np.argmin(np.abs(tn - tt)))
            if abs(tn[j] - tt) > 1e-12:
                raise ValueError("nominal grid mismatch for %s at t=%r" % (lab, float(tt)))
            idx.append(j)
        r["nom_idx"] = np.array(idx, dtype=int)

    fine_t = runs["g7"]["nom"]["t"]
    n_fine = len(fine_t)
    if n_fine != 1025 or abs(fine_t[-1] - T_END) > 1e-12:
        raise ValueError("unexpected g7 fine grid")
    for lab, r in runs.items():
        full_ext = r["ext"]["t"]
        if full_ext[0] > 0.0 or full_ext[-1] < T_END - 1e-15:
            raise ValueError("trajectory does not cover [0,T] for " + lab)
        r["fine"] = interp_run(r, fine_t, "ext")

    # ---------------- comparison table ----------------
    cmp_rows = []
    by = {}
    for la, lb, kind in COMPARISONS:
        A, B = runs[la], runs[lb]
        for gmode in ("nominal", "fine"):
            if gmode == "nominal":
                tg = nom_t
                fa = {f: flatten(A["nom"][f][A["nom_idx"]]) for f in FIELDS}
                fb = {f: flatten(B["nom"][f][B["nom_idx"]]) for f in FIELDS}
            else:
                tg = fine_t
                fa = {f: flatten(A["fine"][f]) for f in FIELDS}
                fb = {f: flatten(B["fine"][f]) for f in FIELDS}
            mask_e = tg <= T_EARLY + 1e-15
            for f in FIELDS:
                mf = metrics(tg, fa[f], fb[f])
                me = metrics(tg[mask_e], fa[f][mask_e], fb[f][mask_e])
                row = dict(pair=la + "_vs_" + lb, comparison=kind, a=la, b=lb,
                           grid_mode=gmode, field=f,
                           full_n=mf["n"], rms=mf["rms"], rms_tw=mf["rms_tw"],
                           max_abs=mf["max_abs"], max_abs_t=mf["max_abs_t"],
                           early_n=me["n"], early_rms=me["rms"],
                           early_rms_tw=me["rms_tw"],
                           early_max_abs=me["max_abs"], early_max_abs_t=me["max_abs_t"],
                           tol=TOL[f],
                           pass_full=bool(mf["rms"] <= TOL[f]),
                           pass_tw=bool(mf["rms_tw"] <= TOL[f]),
                           pass_early=bool(me["rms"] <= TOL[f]),
                           pass_maxabs=bool(mf["max_abs"] <= TOL[f]))
                cmp_rows.append(row)
                by[(la + "_vs_" + lb, gmode, f)] = row
    write_csv_x("data/f_compare.csv", list(cmp_rows[0].keys()), cmp_rows)

    # ---------------- verdict ----------------
    def fine(pair, f, key):
        return by[(pair, "fine", f)][key]

    r_mag_detail = {}
    r_mag = True
    for pair in ("F_B_vs_F_C", "F_B_vs_F_D"):
        for f in FIELDS:
            ok = bool(fine(pair, f, "pass_full") and fine(pair, f, "pass_tw")
                      and fine(pair, f, "pass_early"))
            r_mag_detail[pair + "_" + f] = ok
            r_mag = r_mag and ok
    r_trend_detail = {}
    r_trend = True
    for f in FIELDS:
        d_ab = fine("F_A_vs_F_B", f, "rms")
        d_bc = fine("F_B_vs_F_C", f, "rms")
        ratio = d_bc / d_ab if d_ab > 0.0 else float("inf")
        ok = bool(d_bc <= 0.6 * d_ab)
        r_trend_detail[f] = dict(rms_AB=d_ab, rms_BC=d_bc, ratio=float(ratio), ok=ok)
        r_trend = r_trend and ok
    r_ref_detail = {}
    r_ref = True
    for f in FIELDS:
        ok = bool(fine("F_B_vs_g7", f, "pass_full") and fine("F_B_vs_g7", f, "pass_early"))
        r_ref_detail[f] = ok
        r_ref = r_ref and ok
    if r_mag and r_trend and r_ref:
        verdict = "SELF_CONVERGED_AGREES_G7"
    elif r_mag and r_trend:
        verdict = "SELF_CONVERGED_DISAGREES_G7"
    else:
        verdict = "NOT_CONVERGED"
    # additional descriptive: F-C vs g7 and F-D vs g7 pass counts
    extra = {}
    for pair in ("F_A_vs_g7", "F_B_vs_g7", "F_C_vs_g7", "F_D_vs_g7",
                 "F_B_vs_F_C", "F_B_vs_F_D", "F_C_vs_g7"):
        extra[pair] = {f: dict(rms=fine(pair, f, "rms"), rms_tw=fine(pair, f, "rms_tw"),
                               early_rms=fine(pair, f, "early_rms"),
                               pass_full=fine(pair, f, "pass_full"),
                               pass_early=fine(pair, f, "pass_early"),
                               pass_tw=fine(pair, f, "pass_tw"))
                       for f in FIELDS}
    write_json_x("data/f_verdict.json", dict(
        verdict=verdict, R_mag=r_mag, R_trend=r_trend, R_ref=r_ref,
        R_mag_detail=r_mag_detail, R_trend_detail=r_trend_detail,
        R_ref_detail=r_ref_detail, fine_summary=extra))

    # ---------------- final state diff ----------------
    final_pairs = [("F_A", "g7"), ("F_B", "g7"), ("F_C", "g7"), ("F_D", "g7"),
                   ("F_A", "g6"), ("F_B", "g6"),
                   ("F_A", "F_B"), ("F_B", "F_C"), ("F_A", "F_C"),
                   ("F_B", "F_D"), ("F_C", "F_D"), ("g6", "g7"),
                   ("C_g4", "F_A"), ("C_g4", "F_B")]
    fs_rows = []
    for la, lb in final_pairs:
        A, B = runs[la], runs[lb]
        row = dict(a=la, b=lb)
        for f in FIELDS:
            d = A["nom"][f][-1] - B["nom"][f][-1]
            row["max_abs_" + f] = float(np.max(np.abs(d)))
            row["max_abs_" + f + "_over_tol"] = float(np.max(np.abs(d)) / TOL[f])
        fs_rows.append(row)
    write_csv_x("data/f_state_diff_final.csv", list(fs_rows[0].keys()), fs_rows)

    # ---------------- peaks ----------------
    pk_rows = []

    def add_peak(lab, window, var, val, t):
        pk_rows.append(dict(run=lab, window=window, variable=var, value=float(val),
                            t=float(t)))

    for lab, r in runs.items():
        ext = r["ext"]
        t = ext["t"]
        speed = np.max(np.linalg.norm(ext["v"], axis=2), axis=1)
        spin = np.max(np.linalg.norm(ext["w"], axis=2), axis=1)
        zabs = np.max(np.abs(ext["z"]), axis=1)
        for window, lim in (("full", T_END + 1e-15), ("early", T_EARLY + 1e-15)):
            m = t <= lim
            if not np.any(m):
                raise ValueError("empty peak window")
            for var, arr in (("speed", speed), ("spin", spin), ("z_abs", zabs)):
                idx = int(np.argmax(arr[m]))
                add_peak(lab, window, var, arr[m][idx], t[m][idx])
        sub_path = r["dir"] / (r["rid"] + "_substeps.csv")
        srows = read_csv(sub_path)
        ts = np.array([float(x["t_end"]) for x in srows])
        slip = np.max(np.array([[float(x["wt_norm_stage_" + p]) for p in PAIR_IDS]
                                for x in srows]), axis=1)
        wna = np.max(np.abs(np.array([[float(x["wn_stage_" + p]) for p in PAIR_IDS]
                                      for x in srows])), axis=1)
        for window, lim in (("full", T_END + 1e-15), ("early", T_EARLY + 1e-15)):
            m = ts <= lim
            for var, arr in (("slip_stage", slip), ("wn_stage_abs", wna)):
                idx = int(np.argmax(arr[m]))
                add_peak(lab, window, var, arr[m][idx], ts[m][idx])
    write_csv_x("data/f_peaks.csv", list(pk_rows[0].keys()), pk_rows)

    # ---------------- events ----------------
    ev_rows = []
    for lab, r in runs.items():
        for e in r["ev"]["events"]:
            ev_rows.append(dict(
                run=lab, event_index=int(e.get("event_index", 0)),
                event_type=e.get("event_type", ""), pair_id=e.get("pair_id", ""),
                threshold=float(e.get("threshold", 0.0)),
                threshold_kind=e.get("threshold_kind", ""),
                t_left=float(e.get("t_left", 0.0)), t_right=float(e.get("t_right", 0.0)),
                t_est=float(e.get("t_est", 0.0)),
                bracket_width=float(e.get("bracket_width", 0.0)),
                k_leaf=float(e.get("k_leaf", 0.0)),
                leaf_ev_depth=int(e.get("leaf_ev_depth", 0)),
                simultaneous_event_pairs=";".join(e.get("simultaneous_event_pairs", []))))
    write_csv_x("data/f_events.csv", list(ev_rows[0].keys()), ev_rows)

    # ---------------- pair dissipation ----------------
    pd_rows = []
    for lab, r in runs.items():
        pt = r["sm"]["pair_totals"]
        for pid in PAIR_IDS:
            p = pt[pid]
            pd_rows.append(dict(
                run=lab, pair=pid, D_cn=float(p["D_cn"]), D_ct=float(p["D_ct"]),
                D_total=float(p["D_cn"]) + float(p["D_ct"]),
                contact_steps=int(p["contact_steps"]),
                friction_steps=int(p["friction_steps"]),
                contact_entries=int(p["contact_entries"]),
                contact_exits=int(p["contact_exits"]),
                cutoff_entries=int(p["cutoff_entries"]),
                cutoff_exits=int(p["cutoff_exits"]),
                min_q=float(p["min_q"]), max_wt_slip=float(p["max_wt_slip"]),
                max_wn_abs=float(p["max_wn_abs"])))
    write_csv_x("data/f_pair_dissipation.csv", list(pd_rows[0].keys()), pd_rows)

    # ---------------- near-zero slip and binding ----------------
    nz_rows = []
    for lab in ("F_A", "C_g4", "F_B", "F_C", "F_D"):
        r = runs[lab]
        srows = read_csv(r["dir"] / (r["rid"] + "_substeps.csv"))
        rrows = read_csv(r["dir"] / (r["rid"] + "_rejected.csv"))
        k_cell = float(r["sm"]["k_cell"])
        lim = float(r["cfg_lim"]) if "cfg_lim" in r else None
        # lim from RUN_CFG
        lim = [c["lim"] for c in RUN_CFG if c["label"] == lab][0]
        n_sub = len(srows)
        ks = np.array([float(x["k"]) for x in srows])
        ts = np.array([float(x["t_start"]) for x in srows])
        qs = np.min(np.array([[float(x["q_stage_" + p]) for p in PAIR_IDS]
                              for x in srows]), axis=1)
        wt = np.max(np.array([[float(x["wt_norm_stage_" + p]) for p in PAIR_IDS]
                              for x in srows]), axis=1)
        dct = np.array([float(x["D_contact_t"]) for x in srows])
        kfr = np.array([float(x["k_fr_stage"]) for x in srows])
        contact = qs < 1.0
        nz = contact & (wt < 1e-4)
        nz_ts = ts[nz]
        n_fr_rej = 0
        n_fr_rej_nz = 0
        for x in rrows:
            det = x.get("detail", "") or ""
            if "k_fr" in det or det.startswith("k_fr_pre"):
                n_fr_rej += 1
                if len(nz_ts):
                    t0 = float(x["t_start"])
                    if float(np.min(np.abs(nz_ts - t0))) <= 1e-15:
                        n_fr_rej_nz += 1
        grid_cap = ks >= k_cell * (1.0 - 1e-9)
        fr_bind = (kfr > 0.0) & (kfr >= 0.99 * lim)
        other = ~(grid_cap | fr_bind)
        st = r["sm"].get("stats", {})
        nz_rows.append(dict(
            run=lab, lim_friction=lim, k_cell=k_cell, n_substeps=n_sub,
            n_contact_steps=int(np.sum(contact)),
            n_nz_slip_steps=int(np.sum(nz)),
            nz_frac_all=float(np.sum(nz)) / max(1, n_sub),
            nz_frac_contact=float(np.sum(nz)) / max(1, int(np.sum(contact))),
            nz_D_ct=float(np.sum(dct[nz])),
            D_ct_total=float(np.sum(dct)),
            nz_D_ct_frac=float(np.sum(dct[nz])) / max(1e-300, float(np.sum(dct))),
            nz_max_k_fr=float(np.max(kfr[nz])) if np.any(nz) else 0.0,
            nz_t_first=float(nz_ts[0]) if len(nz_ts) else float("nan"),
            nz_t_last=float(nz_ts[-1]) if len(nz_ts) else float("nan"),
            n_fr_detail_rejects=n_fr_rej, n_fr_detail_rejects_in_nz=n_fr_rej_nz,
            n_friction_pre_stat=int(st.get("n_friction_pre_rejects", 0)),
            n_friction_post_stat=int(st.get("n_friction_post_rejects", 0)),
            n_grid_capped=int(np.sum(grid_cap)),
            n_friction_binding=int(np.sum(fr_bind)),
            n_other=int(np.sum(other)),
            max_k_fr=float(np.max(kfr)) if len(kfr) else 0.0))
    write_csv_x("data/f_near_zero_slip.csv", list(nz_rows[0].keys()), nz_rows)

    # ---------------- cost ----------------
    idx_rows = {}
    for x in read_csv(A005 / "data" / "f_runs_index.csv"):
        idx_rows[x["run_id"]] = x
    cost_rows = []
    ref_sub = None
    ref_wall = None
    for lab in ("F_A", "C_g4", "F_B", "F_C", "F_D", "g6", "g7"):
        r = runs[lab]
        sm = r["sm"]
        st = sm.get("stats", {})
        srows = read_csv(r["dir"] / (r["rid"] + "_substeps.csv"))
        ks = np.array([float(x["k"]) for x in srows])
        rid = r["rid"]
        if rid in idx_rows:
            ir = idx_rows[rid]
            row = dict(
                run=lab, source=r["src"], grid=int(r["grid"]), lim_friction=float(r["lim"]),
                n_substeps=int(ir["n_substeps"]), n_splits=int(ir["n_splits"]),
                n_solve_calls=int(ir["n_solve_calls"]),
                n_newton_iters_all=int(ir["n_newton_iters_all"]),
                n_newton_iters_accepted=int(ir["n_newton_iters_acc"]),
                n_newton_fail=int(ir["n_newton_fail"]),
                n_pre_rejects=int(ir["n_pre_rejects"]),
                n_post_rejects=int(ir["n_post_rejects"]),
                n_friction_pre=int(ir["n_friction_pre"]),
                n_friction_post=int(ir["n_friction_post"]),
                n_friction_splits=int(ir["n_friction_splits"]),
                n_screen_splits=int(ir["n_screen_splits"]),
                max_nf_depth=int(ir["max_nf_depth"]),
                max_ev_depth=int(ir["max_ev_depth"]),
                max_scr_depth=int(ir["max_scr_depth"]),
                min_accepted_k=float(ir["min_accepted_k"]),
                max_newton_scaled_resid=float(ir["max_newton_scaled_resid"]),
                wall_time_s=float(ir["wall_time_s"]),
                process_time_s=float(ir["process_time_s"]))
        else:
            row = dict(
                run=lab, source=r["src"], grid=int(r["grid"]), lim_friction=float(r["lim"]),
                n_substeps=int(sm["n_substeps"]), n_splits=int(sm["n_splits"]),
                n_solve_calls=int(st.get("n_solve_calls", 0)),
                n_newton_iters_all=int(st.get("n_newton_iters_all_calls", 0)),
                n_newton_iters_accepted=int(st.get("n_newton_iters_accepted", 0)),
                n_newton_fail=int(st.get("n_newton_fail_candidates", 0)),
                n_pre_rejects=int(st.get("n_pre_screen_rejects", 0)),
                n_post_rejects=int(st.get("n_post_screen_rejects", 0)),
                n_friction_pre=int(st.get("n_friction_pre_rejects", 0)),
                n_friction_post=int(st.get("n_friction_post_rejects", 0)),
                n_friction_splits=int(st.get("n_friction_splits", 0)),
                n_screen_splits=int(st.get("n_screen_splits", 0)),
                max_nf_depth=int(st.get("max_nf_depth_attempted", 0)),
                max_ev_depth=int(st.get("max_ev_depth_attempted", 0)),
                max_scr_depth=int(st.get("max_scr_depth_attempted", 0)),
                min_accepted_k=float(st.get("min_accepted_k", float("nan"))),
                max_newton_scaled_resid=float(sm.get("max_newton_scaled_resid", float("nan"))),
                wall_time_s=float(sm["wall_time_s"]),
                process_time_s=float(sm["process_time_s"]))
        row["mean_accepted_k"] = float(np.mean(ks))
        row["median_accepted_k"] = float(np.median(ks))
        row["max_accepted_k"] = float(np.max(ks))
        row["wall_per_sim_s"] = row["wall_time_s"] / T_END
        if lab == "F_A":
            ref_sub = row["n_substeps"]
            ref_wall = row["wall_time_s"]
        row["ratio_sub_vs_FA"] = row["n_substeps"] / float(ref_sub)
        row["ratio_wall_vs_FA"] = row["wall_time_s"] / float(ref_wall)
        cost_rows.append(row)
    write_csv_x("data/f_cost.csv", list(cost_rows[0].keys()), cost_rows)

    # ---------------- interpolation bias ----------------
    ib_rows = []
    exact = {f: flatten(runs["g7"]["nom"][f]) for f in FIELDS}
    for stride in (2, 4, 8, 16, 32):
        nodes = np.arange(0, n_fine, stride)
        if nodes[-1] != n_fine - 1:
            raise ValueError("stride does not include endpoint")
        spacing = float(fine_t[stride] - fine_t[0])
        mask_e = fine_t <= T_EARLY + 1e-15
        for f in FIELDS:
            flat = exact[f]
            vals = np.empty_like(flat)
            for j in range(flat.shape[1]):
                vals[:, j] = np.interp(fine_t, fine_t[nodes], flat[nodes, j])
            mf = metrics(fine_t, vals, flat)
            me = metrics(fine_t[mask_e], vals[mask_e], flat[mask_e])
            ib_rows.append(dict(stride=int(stride), spacing=spacing, field=f,
                                full_rms=mf["rms"], full_max_abs=mf["max_abs"],
                                early_rms=me["rms"], early_max_abs=me["max_abs"]))
    write_csv_x("data/f_interp_bias.csv", list(ib_rows[0].keys()), ib_rows)

    # ---------------- figures ----------------
    figs = []
    for f in FIELDS:
        ser = []
        for lab in ("F_A", "F_B", "F_C", "F_D"):
            D = flatten(runs[lab]["fine"][f]) - flatten(runs["g7"]["fine"][f])
            s = np.sqrt(np.mean(D * D, axis=1))
            ser.append(dict(label=lab + " vs g7", xs=fine_t.tolist(), ys=s.tolist()))
        p = "data/figures/fig_f_diff_%s_vs_g7_fine.svg" % f
        svgplot.write_plot(p,
                           "T010 a006: spatial RMS of %s difference vs g7 (fine grid)" % f,
                           "t (s)", "spatial RMS of %s difference" % f, ser,
                           logy=True, xlim=(0.0, T_END))
        figs.append(p)

    # self-convergence envelope normalized by tolerance
    ser = []
    for pair in ("F_A_vs_F_B", "F_B_vs_F_C", "F_B_vs_F_D"):
        la, lb = pair.split("_vs_")
        env = np.zeros(n_fine)
        for f in FIELDS:
            D = flatten(runs[la]["fine"][f]) - flatten(runs[lb]["fine"][f])
            s = np.sqrt(np.mean(D * D, axis=1)) / TOL[f]
            env = np.maximum(env, s)
        ser.append(dict(label=pair, xs=fine_t.tolist(), ys=env.tolist()))
    p = "data/figures/fig_f_selfconv_envelope.svg"
    svgplot.write_plot(p,
                       "T010 a006: self-convergence envelope max_f RMS_f/tol_f (fine grid)",
                       "t (s)", "max over fields of spatial RMS / tolerance", ser,
                       logy=True, xlim=(0.0, T_END), hlines=[1.0])
    figs.append(p)

    # accepted step size vs time
    ser = []
    for lab in ("F_A", "F_B", "F_C", "F_D"):
        r = runs[lab]
        srows = read_csv(r["dir"] / (r["rid"] + "_substeps.csv"))
        ts = [float(x["t_end"]) for x in srows]
        ks = [float(x["k"]) for x in srows]
        ser.append(dict(label=lab, xs=ts, ys=ks))
    p = "data/figures/fig_f_accepted_step.svg"
    svgplot.write_plot(p, "T010 a006: accepted step k vs time (F-A..F-D)",
                       "t (s)", "k (s)", ser, logy=True, xlim=(0.0, T_END))
    figs.append(p)

    # cumulative tangential dissipation
    ser = []
    for lab in ("F_A", "F_B", "F_C", "F_D", "g7"):
        r = runs[lab]
        srows = read_csv(r["dir"] / (r["rid"] + "_substeps.csv"))
        ts = [float(x["t_end"]) for x in srows]
        cum = np.cumsum([float(x["D_contact_t"]) for x in srows]).tolist()
        ser.append(dict(label=lab, xs=ts, ys=cum))
    p = "data/figures/fig_f_cum_tangential_dissipation.svg"
    svgplot.write_plot(p, "T010 a006: cumulative tangential contact dissipation",
                       "t (s)", "cumulative D_ct (J)", ser, xlim=(0.0, T_END))
    figs.append(p)

    # ---------------- summary json ----------------
    summ = dict(
        task="T010", attempt="a006", kind="analysis_only",
        inputs_sealed=dict(
            F_A="T009/a010 c_g3", C_g4="T009/a010 c_g4",
            F_B="T010/a005 f_b", F_C="T010/a005 f_c", F_D="T010/a005 f_d",
            g6="T009/a002 p1_exp5_g6", g7="T009/a002 p1_exp5_g7"),
        tolerances=TOL, t_end=T_END, t_early=T_EARLY,
        n_comparison_rows=len(cmp_rows), verdict=verdict,
        files=["data/f_compare.csv", "data/f_verdict.json", "data/f_state_diff_final.csv",
               "data/f_peaks.csv", "data/f_events.csv", "data/f_pair_dissipation.csv",
               "data/f_near_zero_slip.csv", "data/f_cost.csv", "data/f_interp_bias.csv"]
              + figs)
    write_json_x("data/f_summary.json", summ)

    # ---------------- console ----------------
    print("F_ANALYSIS_DONE comparisons", len(COMPARISONS), "rows", len(cmp_rows),
          "figs", len(figs))
    for pair in ("F_A_vs_g7", "F_B_vs_g7", "F_C_vs_g7", "F_D_vs_g7",
                 "F_B_vs_F_C", "F_B_vs_F_D", "F_A_vs_F_B", "F_A_vs_F_C"):
        msg = "RMS %-12s" % pair
        for f in FIELDS:
            r = by[(pair, "fine", f)]
            msg += " %s %.3e/%.3e/%.3e" % (f, r["rms"], r["rms_tw"], r["early_rms"])
        print(msg)
    print("VERDICT", verdict, "R_mag", r_mag, "R_trend", r_trend, "R_ref", r_ref)
    for f in FIELDS:
        rd = r_trend_detail[f]
        print("TREND %s rms_AB %.3e rms_BC %.3e ratio %.3f ok %s" % (
            f, rd["rms_AB"], rd["rms_BC"], rd["ratio"], rd["ok"]))
    for row in nz_rows:
        print("NZ %-4s sub %5d contact %5d nz %5d frac_contact %.4f Dct_frac %.4f "
              "max_kfr_nz %.4f fr_rej %d in_nz %d grid %d frbind %d other %d" % (
                  row["run"], row["n_substeps"], row["n_contact_steps"],
                  row["n_nz_slip_steps"], row["nz_frac_contact"], row["nz_D_ct_frac"],
                  row["nz_max_k_fr"], row["n_fr_detail_rejects"],
                  row["n_fr_detail_rejects_in_nz"], row["n_grid_capped"],
                  row["n_friction_binding"], row["n_other"]))
    for row in cost_rows:
        print("COST %-4s sub %5d solve %5d newton %5d wall %7.2f ratio_sub %.2f "
              "ratio_wall %.2f mean_k %.3e" % (
                  row["run"], row["n_substeps"], row["n_solve_calls"],
                  row["n_newton_iters_all"], row["wall_time_s"],
                  row["ratio_sub_vs_FA"], row["ratio_wall_vs_FA"],
                  row["mean_accepted_k"]))
    for row in ib_rows:
        if row["field"] in ("x", "v"):
            print("INTERP stride %2d spacing %.2e field %s full_rms %.3e early_rms %.3e" % (
                row["stride"], row["spacing"], row["field"], row["full_rms"],
                row["early_rms"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
