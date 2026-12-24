"""Shared Section 9/10 metric and credibility helpers for T011 (pure ASCII).

Metric and Section 10 formulas match sealed a006 src/analyze_r12.py verbatim where
applicable, plus R3-specific base/lateral/axial geometry terms. Credibility estimates
U_num are explicitly NOT strict error bounds; 10x screen is exploratory only.
"""
import sys
sys.dont_write_bytecode = True

import csv
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from struct_metrics import geom_metrics, kabsch_rms  # noqa: E402

EPS = 2.220446049250313e-16

NET_METRICS = [
    "mean_edge", "V", "V_abs", "A_base", "H", "H_over_base_edge", "scale",
    "e01", "e23", "e01_minus_e23", "e_SD_mean", "edge_rel_spread", "edge_cv",
    "shape_dev_norm", "mean_z", "z_spread", "mean_r_delta",
    "z0", "z1", "z2", "z3", "dr0", "dr1", "dr2", "dr3", "D_resp", "W_drive",
    "L_apb", "base_edge_mean", "base_edge_rel_spread", "lat_edge_mean", "lat_edge_rel_spread",
]

SCALE_REF = {
    "V": 1.25e-4, "V_abs": 1.25e-4, "A_base": 2.5e-3,
    "D_resp": 1e-4, "W_drive": 1e-4,
}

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
    return dict(
        t=c["t"], E=c["E_tot"],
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
            w.writerow({k: r.get(k, "") for k in fields})


def load_run_metrics(run_row, runs_dir, p, m, I):
    rid = run_row["run_id"]
    # Reference normalized shape for post-scale Kabsch deviation is the run's own initial shape.
    d = load_nom(runs_dir / (rid + "_nominal_states.csv"))
    x, z, t = d["x"], d["z"], d["t"]
    g = geom_metrics(x, z, d["v"], d["w"], p, m, I)
    met = dict(g)
    h = float(p["h"])
    met["V_abs"] = np.abs(g["V"])
    base_edges = np.stack([g["e12"], g["e13"], g["e23"]], axis=1)
    lat_edges = np.stack([g["e01"], g["e02"], g["e03"]], axis=1)
    met["base_edge_mean"] = base_edges.mean(axis=1)
    met["base_edge_rel_spread"] = (base_edges.max(axis=1) - base_edges.min(axis=1)) / met["base_edge_mean"]
    met["lat_edge_mean"] = lat_edges.mean(axis=1)
    met["lat_edge_rel_spread"] = (lat_edges.max(axis=1) - lat_edges.min(axis=1)) / met["lat_edge_mean"]
    met["H_over_base_edge"] = g["H"] / met["base_edge_mean"]
    met["edge_cv"] = np.std(np.stack([g["e" + s] for s in ("01", "02", "03", "12", "13", "23")], axis=1), axis=1) / g["mean_edge"]
    met["e_SD_mean"] = (g["e02"] + g["e03"] + g["e12"] + g["e13"]) / 4.0
    for i in range(4):
        met["dr%d" % i] = g["r%d" % i] - h
    Xu_ref = (x[0] - x[0].mean(axis=0, keepdims=True)) / float(np.mean(g["mean_edge"][0]))
    sdev = np.array([kabsch_rms((x[i] - x[i].mean(axis=0)) / g["mean_edge"][i], Xu_ref) for i in range(len(t))])
    met["shape_dev_norm"] = sdev
    met["shape_dev_um"] = sdev * g["mean_edge"][0] * 1e6
    met["e_SD_spread"] = (np.max(np.stack([g["e02"], g["e03"], g["e12"], g["e13"]], axis=1), axis=1)
                          - np.min(np.stack([g["e02"], g["e03"], g["e12"], g["e13"]], axis=1), axis=1))
    # R3 axial vectors: special vertex p0 to base centroid (p1,p2,p3)
    base_cent = x[:, 1:4, :].mean(axis=1)
    apb_vec = x[:, 0, :] - base_cent
    met["L_apb"] = np.linalg.norm(apb_vec, axis=1)
    ax0 = x[0, 0, :] - x[0, 1:4, :].mean(axis=0)
    ax0 = ax0 / np.linalg.norm(ax0)
    met["axis_u0_x"] = np.full(len(t), float(ax0[0]))
    met["axis_u0_y"] = np.full(len(t), float(ax0[1]))
    met["axis_u0_z"] = np.full(len(t), float(ax0[2]))
    met["axis_proj"] = apb_vec[:, 0] * ax0[0] + apb_vec[:, 1] * ax0[1] + apb_vec[:, 2] * ax0[2]
    # Projection of net apex-to-basecentroid vector change onto fixed initial axis:
    # axis_unit_t vector alignment with initial axis (cosine of apex axis rotation)
    u_now = apb_vec / met["L_apb"][:, None]
    met["axis_cos_to_u0"] = (u_now[:, 0] * ax0[0] + u_now[:, 1] * ax0[1] + u_now[:, 2] * ax0[2])

    wkeys = ["W_drive"] + ["W_drive_%d" % i for i in range(4)] + ["D_resp"] + \
            ["D_resp_%d" % i for i in range(4)] + ["D_contact_n", "D_contact_t"]
    subs = read_cols(runs_dir / (rid + "_substeps.csv"), ["t_end"] + wkeys)
    t_end = subs["t_end"]
    pos = np.searchsorted(t_end, t + 1e-12, side="right")
    cum = {}
    for k in wkeys:
        cs = np.concatenate([[0.0], np.cumsum(subs[k])])
        cum[k] = cs[pos]
    for k in wkeys:
        met[k] = cum[k]
    sj = json.loads((runs_dir / (rid + "_summary_core.json")).read_text(encoding="ascii"))
    lt = sj["ledger_totals"]
    ledger_gap = abs(float(sj["ledger_identity_gap"]))
    cum_diff = max(abs(cum["W_drive"][-1] - float(lt["W_drive"])),
                   abs(cum["D_resp"][-1] - float(lt["D_resp"])))
    # Per-particle work and dissipation at final node
    extra_end = {}
    for i in range(4):
        extra_end["W_drive_%d_end" % i] = float(cum["W_drive_%d" % i][-1])
        extra_end["D_resp_%d_end" % i] = float(cum["D_resp_%d" % i][-1])
        extra_end["z%d_end" % i] = float(z[-1, i])
        extra_end["dr%d_end_um" % i] = float(met["dr%d" % i][-1] * 1e6)
    rs = dict(
        extra_end,
        run_id=rid, group=run_row["group"], comp=run_row["comp"], signal=run_row["signal"],
        geometry=run_row.get("geometry", "X0"), grid=int(run_row["grid"]), T=float(run_row["T"]),
        source_attempt=run_row.get("source_attempt", "") or "self",
        n_nodes=len(t), mean_edge_0=float(g["mean_edge"][0]), mean_edge_end=float(g["mean_edge"][-1]),
        mean_edge_rel_end=float(g["mean_edge"][-1] / g["mean_edge"][0] - 1.0),
        scale_end=float(g["scale"][-1]), V_ratio_end=float(g["V"][-1] / g["V"][0]),
        H_end=float(g["H"][-1]), H_over_base_0=float(met["H_over_base_edge"][0]),
        H_over_base_end=float(met["H_over_base_edge"][-1]),
        A_base_end=float(g["A_base"][-1]),
        base_edge_rel_spread_end=float(met["base_edge_rel_spread"][-1]),
        lat_edge_rel_spread_end=float(met["lat_edge_rel_spread"][-1]),
        L_apb_end=float(met["L_apb"][-1]),
        shape_dev_um_end=float(met["shape_dev_um"][-1]), shape_dev_um_max=float(np.max(met["shape_dev_um"])),
        e01_minus_e23_end_um=float(g["e01_minus_e23"][-1] * 1e6),
        mean_r_delta_end_um=float(g["mean_r_delta"][-1] * 1e6),
        P_norm_max=float(np.max(g["P_norm"])), L_norm_max=float(np.max(g["L_norm"])),
        E_drift_end=float(d["E"][-1] - d["E"][0]),
        W_drive_end=float(cum["W_drive"][-1]), D_resp_end=float(cum["D_resp"][-1]),
        D_cn_end=float(cum["D_contact_n"][-1]), D_ct_end=float(cum["D_contact_t"][-1]),
        q_min_all=float(np.min(g["q_min"])), q_max_all=float(np.max(g["q_max"])),
        ledger_identity_gap=ledger_gap, cum_vs_ledger_diff=cum_diff,
        max_newton_scaled_resid=float(sj["max_newton_scaled_resid"]))
    return dict(r=run_row, t=t, x=x, z=z, met=met, E=d["E"], rs=rs, extra_end=extra_end)


def credibility_row(grp, comp, sig, mname, wname, stat, d_by_g):
    base = dict(group=grp, comp=comp, signal=sig, metric=mname, window=wname, stat=stat)
    d1, d2, d3 = d_by_g.get(1), d_by_g.get(2), d_by_g.get(3)
    r = dict(base)
    r.update(net_g1="" if d1 is None else d1["value"],
             net_g2="" if d2 is None else d2["value"],
             net_g3="" if d3 is None else d3["value"],
             t_peak_g3=("" if d3 is None else d3["t_at"]),
             E_grid21="", E_grid32="", conv_ratio="", E_off="", E_fp="", U_num="",
             raw_on_diff_g32="", sign_fine_ok="", credible_net="", screen_10x="",
             verdict="UNOBSERVED_MISSING_GRID")
    if d1 is None or d2 is None or d3 is None:
        return r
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
    raw_diff = abs(d3["on_val"] - d2["on_val"]) if stat != "peak_abs" else ""
    r.update(E_grid21=e21, E_grid32=e32,
             conv_ratio=(e32 / e21 if e21 > 0.0 else ""), E_off=e_off, E_fp=e_fp, U_num=u_num,
             raw_on_diff_g32=raw_diff, sign_fine_ok=sfine, credible_net=cred, screen_10x=s10,
             verdict=verdict)
    return r


CRED_FIELDS = [
    "group", "comp", "signal", "metric", "window", "stat", "net_g1", "net_g2", "net_g3",
    "t_peak_g3", "E_grid21", "E_grid32", "conv_ratio", "E_off", "E_fp", "U_num",
    "raw_on_diff_g32", "sign_fine_ok", "credible_net", "screen_10x", "verdict",
]
