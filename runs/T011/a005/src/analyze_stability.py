"""T011 a005 analysis of static equilibrium and perturbation stability runs."""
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
from struct_metrics import geom_metrics, kabsch_rms, cumsum_at_nominal  # noqa: E402

STATE_COLS = []
for nm in ("x", "v", "w"):
    for pi in range(4):
        for k in range(3):
            STATE_COLS.append("%s%d_%d" % (nm, pi, k))


def load_nom(path):
    rows = list(csv.DictReader(open(path, newline="", encoding="ascii")))
    t = np.array([float(r["t"]) for r in rows], float)
    E = np.array([float(r["E_tot"]) for r in rows], float)
    x = np.array([[float(r["x%d_%d" % (i, k)]) for i in range(4) for k in range(3)] for r in rows]).reshape(len(rows), 4, 3)
    v = np.array([[float(r["v%d_%d" % (i, k)]) for i in range(4) for k in range(3)] for r in rows]).reshape(len(rows), 4, 3)
    w = np.array([[float(r["w%d_%d" % (i, k)]) for i in range(4) for k in range(3)] for r in rows]).reshape(len(rows), 4, 3)
    z = np.array([[float(r["z%d" % i]) for i in range(4)] for r in rows])
    return dict(t=t, E=E, x=x, v=v, w=w, z=z)


def main():
    P4 = json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))
    SP = json.loads((ROOT / "params" / "stab_params.json").read_text(encoding="ascii"))
    p = P4["physics"]
    m = pn.particle_mass(p)
    I = pn.particle_inertia(p)
    X0 = np.array(SP["X0"], float).reshape(4, 3)

    idx_rows = list(csv.DictReader(open(ROOT / "data" / "stab_runs_index.csv", newline="", encoding="ascii")))
    comp = {r["run_id"]: r for r in idx_rows if r["status"] == "COMPLETED"}
    nom_cache = {}

    def get_nom(rid):
        if rid not in nom_cache:
            nom_cache[rid] = load_nom(ROOT / "data" / "runs" / (rid + "_nominal_states.csv"))
        return nom_cache[rid]

    cls_rows = []
    ts_rows = []
    cache_metrics = {}
    cls_keys = ["run_id", "group", "pert_type", "amp_c", "material_set", "grid", "T", "status",
                "control_run_id", "y0", "y_max", "y_final", "late_mean", "last10_mean",
                "d_eq_max", "d_eq_final", "d_eq_late_mean", "d_ctrl_max", "z_rms_max",
                "z_rms_final", "z_abs_max", "mean_edge_final", "scale_final", "V_ratio_final",
                "H_ratio_final", "q_min_all", "q_max_all", "q_min_final", "min_d_all",
                "P_norm_max", "L_norm_max", "com_drift_max", "E_drift_max", "W_drive_end",
                "D_resp_end", "D_cn_end", "D_ct_end", "n_peaks", "peak_ratio_med",
                "peak_times", "peak_vals", "noise_caveat", "label"]

    for r in idx_rows:
        rid = r["run_id"]
        if r["status"] != "COMPLETED":
            er = {k: "" for k in cls_keys}
            er.update(run_id=rid, group=int(r["group"]), pert_type=r["pert_type"],
                      amp_c=float(r["amp_c"]), material_set=r["material_set"], grid=int(r["grid"]),
                      T=float(r["T"]), status=r["status"], label="NOT_RUN", noise_caveat="")
            cls_rows.append(er)
            continue
        d = get_nom(rid)
        n = len(d["t"])
        x, v, w, z = d["x"], d["v"], d["w"], d["z"]
        g = geom_metrics(x, z, v, w, p, m, I)
        deq = np.array([kabsch_rms(x[i], X0) for i in range(n)])
        zrms = np.sqrt(np.mean(z * z, axis=1))
        sub_path = ROOT / "data" / "runs" / (rid + "_substeps.csv")
        subs = list(csv.DictReader(open(sub_path, newline="", encoding="ascii")))
        cum = cumsum_at_nominal(subs, ["W_drive", "D_resp", "D_contact_n", "D_contact_t"], d["t"])
        sj = json.loads((ROOT / "data" / "runs" / (rid + "_summary_core.json")).read_text(encoding="ascii"))

        crid = r["control_run_id"]
        if crid in comp and crid != rid:
            dc = get_nom(crid)
            nmin = min(n, len(dc["t"]))
            tdiff = float(np.max(np.abs(d["t"][:nmin] - dc["t"][:nmin])))
            if tdiff > 1e-12:
                raise RuntimeError("control time mismatch %s" % rid)
            dctrl = np.array([kabsch_rms(x[i], dc["x"][i]) for i in range(nmin)])
            if nmin < n:
                dctrl = np.concatenate([dctrl, np.full(n - nmin, np.nan)])
            ctrl_deq_max = float(np.max(np.array([kabsch_rms(dc["x"][i], X0) for i in range(nmin)])))
        else:
            dctrl = np.zeros(n)
            ctrl_deq_max = float(np.max(deq))

        ptype = r["pert_type"]
        is_z = ptype.startswith("z_")
        yrec = zrms if is_z else deq
        y0 = float(yrec[0])
        T = float(r["T"])
        t = d["t"]
        late = t >= 0.8 * T - 1e-15
        last10 = t >= 0.9 * T - 1e-15
        late_mean = float(np.mean(yrec[late]))
        last10_mean = float(np.mean(yrec[last10]))
        late_deq_mean = float(np.mean(deq[late]))
        max_y = float(np.max(yrec))
        max_deq = float(np.max(deq))
        max_zabs = float(np.max(np.abs(z)))
        qmin_final = float(g["q_min"][-1])
        peaks = []
        for i in range(1, n - 1):
            if t[i] >= 0.05 * T and yrec[i] >= yrec[i - 1] and yrec[i] > yrec[i + 1]:
                peaks.append((float(t[i]), float(yrec[i])))
        ratios = [peaks[k + 1][1] / peaks[k][1] for k in range(len(peaks) - 1) if peaks[k][1] > 0.0]
        pr_med = float(np.median(ratios)) if ratios else float("nan")

        if ptype == "off":
            label = "1_EXACT_STATIC" if (max_deq <= 1e-9 and max_zabs <= 1e-10) else "5_STABILITY_NOT_ESTABLISHED"
        else:
            sep_grow = (qmin_final > 1.2) or (max_deq > 0.01) or (max_y > 5.0 * y0)
            rec = (late_mean <= 0.2 * y0) and (last10_mean <= 1.05 * late_mean) and (late_deq_mean <= max(2.0 * y0, 1e-7))
            neut = (len(peaks) >= 2 and np.isfinite(pr_med) and pr_med >= 0.90
                    and late_mean >= 0.3 * y0 and max_y <= 3.0 * y0)
            if sep_grow:
                label = "5_STABILITY_NOT_ESTABLISHED"
            elif rec:
                label = "3_ASYMPTOTIC_RECOVERY_CANDIDATE"
            elif neut:
                label = "4_NEUTRAL_OR_SUSTAINED_OSCILLATION"
            else:
                label = "2_BOUNDED_RESPONSE"

        noise_cav = bool(y0 < 10.0 * ctrl_deq_max) if ptype != "off" else False
        lt = sj["ledger_totals"]
        row = dict(run_id=rid, group=int(r["group"]), pert_type=ptype, amp_c=float(r["amp_c"]),
                   material_set=r["material_set"], grid=int(r["grid"]), T=T, status=r["status"],
                   control_run_id=crid, y0=y0, y_max=max_y, y_final=float(yrec[-1]),
                   late_mean=late_mean, last10_mean=last10_mean,
                   d_eq_max=max_deq, d_eq_final=float(deq[-1]), d_eq_late_mean=late_deq_mean,
                   d_ctrl_max=float(np.nanmax(dctrl)), z_rms_max=float(np.max(zrms)),
                   z_rms_final=float(zrms[-1]), z_abs_max=max_zabs,
                   mean_edge_final=float(g["mean_edge"][-1]), scale_final=float(g["scale"][-1]),
                   V_ratio_final=float(g["V"][-1] / g["V"][0]), H_ratio_final=float(g["H"][-1] / g["H"][0]),
                   q_min_all=float(np.min(g["q_min"])), q_max_all=float(np.max(g["q_max"])),
                   q_min_final=qmin_final, min_d_all=float(np.min(g["d_min"])),
                   P_norm_max=float(np.max(g["P_norm"])), L_norm_max=float(np.max(g["L_norm"])),
                   com_drift_max=float(np.max(np.sqrt(np.sum((np.stack([g["comx"], g["comy"], g["comz"]], axis=1)
                                                              - np.array([[g["comx"][0], g["comy"][0], g["comz"][0]]])) ** 2, axis=1)))),
                   E_drift_max=float(np.max(d["E"] - d["E"][0])),
                   W_drive_end=float(lt["W_drive"]), D_resp_end=float(lt["D_resp"]),
                   D_cn_end=float(lt["D_contact_n"]), D_ct_end=float(lt["D_contact_t"]),
                   n_peaks=len(peaks), peak_ratio_med=pr_med,
                   peak_times=";".join("%.6g" % pt for pt, _ in peaks[:20]),
                   peak_vals=";".join("%.6g" % pv for _, pv in peaks[:20]),
                   noise_caveat=noise_cav, label=label)
        cls_rows.append(row)
        cache_metrics[rid] = dict(d_eq=deq, yrec=yrec, t=t, x=x, z=z, mean_edge=g["mean_edge"])

        for i in range(n):
            ts_rows.append(dict(run_id=rid, t=float(t[i]), y_rec=float(yrec[i]), d_eq_rms=float(deq[i]),
                                d_ctrl_rms=float(dctrl[i]), z_rms=float(zrms[i]),
                                mean_edge=float(g["mean_edge"][i]), mean_z=float(g["mean_z"][i]),
                                V=float(g["V"][i]), H=float(g["H"][i]), scale=float(g["scale"][i]),
                                q_min=float(g["q_min"][i]), q_max=float(g["q_max"][i]),
                                P_norm=float(g["P_norm"][i]), L_norm=float(g["L_norm"][i]),
                                E_tot=float(d["E"][i]), W_drive=float(cum["W_drive"][i]),
                                D_resp=float(cum["D_resp"][i])))

    # Cross-check summary: G2 vs G3 labels on cross runs and label counts
    label_counts = {}
    for r in cls_rows:
        label_counts[r["label"]] = label_counts.get(r["label"], 0) + 1

    g2g3_pairs = [
        ("off_g2_vs_g3", "g0_off_g2", "g2_cross_off_g3"),
        ("comp1e-3_g2_vs_g3", "g1_compression_c1e-3", "g2_cross_compression_c1e-3"),
        ("stretch1e-3_g2_vs_g3", "g1_stretch_c1e-3", "g2_cross_stretch_c1e-3"),
        ("asym1e-4_g2_vs_g3", "g1_asymmetric_spatial_c1e-4", "g2_cross_asymmetric_spatial_c1e-4"),
    ]
    cross_rows = []
    cls_map = {r["run_id"]: r for r in cls_rows if "label" in r}
    for nm, a, b in g2g3_pairs:
        if a in cls_map and b in cls_map:
            ra, rb = cls_map[a], cls_map[b]
            cross_rows.append(dict(pair=nm, run_g2=a, run_g3=b, label_g2=ra["label"], label_g3=rb["label"],
                                   same_label=ra["label"] == rb["label"],
                                   max_deq_g2=ra.get("d_eq_max"), max_deq_g3=rb.get("d_eq_max")))
        else:
            cross_rows.append(dict(pair=nm, run_g2=a, run_g3=b, label_g2="MISSING", label_g3="MISSING",
                                   same_label=False, max_deq_g2="", max_deq_g3=""))

    unpert = [r for r in cls_rows if r.get("pert_type") == "off" and r["status"] == "COMPLETED"]
    unpert_all_pass = all(r["label"] == "1_EXACT_STATIC" for r in unpert) and len(unpert) >= 2

    summary = dict(
        n_index_rows=len(idx_rows), n_completed=len(comp),
        n_budget_skipped=sum(1 for r in idx_rows if r["status"] == "NOT_RUN_BUDGET"),
        label_counts=label_counts, unperturbed_all_exact_static=unpert_all_pass,
        cross_g2_g3=cross_rows,
        max_newton_scaled_resid_over_runs=max((float(r["max_newton_scaled_resid"]) for r in idx_rows if r["status"] == "COMPLETED"), default=None),
        min_d_overall=min((float(r["min_d_nodes"]) for r in idx_rows if r["status"] == "COMPLETED"), default=None))

    def dump_csv(name, rows, fieldnames=None):
        path = ROOT / "data" / name
        fn = fieldnames or (list(rows[0].keys()) if rows else [])
        with open(path, "w", newline="", encoding="ascii") as fh:
            w = csv.DictWriter(fh, fieldnames=fn, lineterminator="\n")
            w.writeheader()
            for r in rows:
                w.writerow(r)

    dump_csv("stab_classification.csv", cls_rows, fieldnames=cls_keys)
    dump_csv("stab_timeseries.csv", ts_rows)
    dump_csv("stab_cross_grid.csv", cross_rows)
    with open(ROOT / "data" / "stab_summary.json", "w", encoding="ascii") as fh:
        json.dump(summary, fh, indent=2)

    # Figures (pure stdlib SVG)
    figdir = ROOT / "data" / "figures"
    figdir.mkdir(exist_ok=True)

    def plot_sel(fname, title, ylabel, ykey, ids, logy=False):
        ser = []
        for rid in ids:
            if rid in cache_metrics:
                cm = cache_metrics[rid]
                ser.append(dict(label=rid, xs=cm["t"].tolist(), ys=cm[ykey].tolist()))
        if ser:
            svgplot.write_plot(figdir / fname, title, "time t (s)", ylabel, ser, logy=logy, width=960, height=540)

    plot_sel("fig_g0_equilibrium_drift.svg", "Unperturbed TET(0.05) drift vs exact equilibrium shape",
             "shape RMS deviation from equilibrium X0 (m)", "d_eq",
             ["g0_off_g1", "g0_off_g2", "g0_off_g3", "g3_off_T03"], logy=False)
    plot_sel("fig_stageA_comp_stretch.svg", "Stage A compression and stretch shape deviation (c=1e-4 and 1e-3)",
             "d_eq_rms (m)", "d_eq",
             [r for r in cache_metrics if r.startswith("g1_compression") or r.startswith("g1_stretch")], logy=True)
    plot_sel("fig_stageA_vertex_asym.svg", "Stage A vertex offset and asymmetric perturbation (c=1e-3)",
             "d_eq_rms (m)", "d_eq",
             [r for r in cache_metrics if r.startswith("g1_vertex_offset") or r.startswith("g1_asymmetric_spatial")], logy=True)
    plot_sel("fig_stageA_z_rms.svg", "Stage A internal z perturbations: z RMS deviation from 0",
             "z_rms", "yrec",
             [r for r in cache_metrics if r.startswith("g1_z_")], logy=True)
    plot_sel("fig_stageB_yrec.svg", "Stage B 0.3 s window perturbation recovery coordinate",
             "y_rec (d_eq_rms for pos, z_rms for z)", "yrec",
             [r for r in cache_metrics if r.startswith("g3_") and r != "g3_off_T03"], logy=True)

    print("STAB_ANALYSIS completed %d skipped %d labels %s unpert_pass %s" % (
        len(comp), summary["n_budget_skipped"], label_counts, unpert_all_pass))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
