"""T010 a004: independent audit of actual accepted time grids for T009-C and baselines.

Reads T009 a002 (g3..g7) and a010 (c_g3, c_g4) read-only.  Reconstructs the friction
rate contributions per pair/particle from stored substep columns, checks the
reconstruction against stored fr_rate_stage, and attributes split triggers.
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
A002 = T009 / "a002"
A010 = T009 / "a010"
sys.path.insert(0, str(ROOT / "src"))
import svgplot  # noqa: E402

PAIRS = ((0, 1), (0, 2), (1, 2))
PAIR_IDS = ("01", "02", "12")
CUTOFFS = (7.8125e-5, 0.0003125, 0.005)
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


def load_run(folder, run_id):
    base = folder / "data" / "runs" / run_id
    sub = read_csv(str(base) + "_substeps.csv")
    traj = read_csv(str(base) + "_trajectory.csv")
    summ = json.loads(Path(str(base) + "_summary_core.json").read_text(encoding="ascii"))
    rej = read_csv(str(base) + "_rejected.csv")
    spl = json.loads(Path(str(base) + "_splits.json").read_text(encoding="ascii"))
    ev = json.loads(Path(str(base) + "_events.json").read_text(encoding="ascii"))
    return dict(sub=sub, traj=traj, summ=summ, rej=rej, spl=spl, ev=ev)


def intervals(sub, cutoff):
    out = []
    for r in sub:
        te = float(r["t_end"])
        if te <= cutoff + 1e-14:
            out.append((round(float(r["t_start"]), 14), round(float(r["t_end"]), 14)))
    out.sort()
    return out


def overlap_stats(A, B, cutoff):
    ia = intervals(A, cutoff)
    ib = intervals(B, cutoff)
    sa, sb = set(ia), set(ib)
    common = sa & sb
    dur_common = float(sum(e - s for s, e in common))
    ta = float(ia[-1][1] - ia[0][0]) if ia else 0.0
    tb = float(ib[-1][1] - ib[0][0]) if ib else 0.0
    n = min(len(ia), len(ib))
    prefix_same = bool(ia[:n] == ib[:n]) if n > 0 else False
    first_diff_t = None
    for i in range(n):
        if ia[i] != ib[i]:
            first_diff_t = float(max(ia[i][0], ib[i][0]))
            break
    return dict(n_a=len(ia), n_b=len(ib), n_common=len(common),
                frac_common_of_a=len(common) / len(ia) if ia else None,
                frac_common_of_b=len(common) / len(ib) if ib else None,
                common_duration_s=dur_common,
                common_duration_frac_of_a=dur_common / ta if ta > 0 else None,
                common_duration_frac_of_b=dur_common / tb if tb > 0 else None,
                distinct_a=len(sa), distinct_b=len(sb),
                prefix_rows_same=prefix_same, first_diff_t=first_diff_t)


def step_distribution(sub, k_cell, run_id):
    ks = np.array([float(r["k"]) for r in sub])
    depths = [int(round(math.log2(k_cell / k))) for k in ks]
    rows = []
    base = dict(run_id=run_id, n_steps=len(ks), k_cell=k_cell,
                k_min=float(np.min(ks)), k_mean=float(np.mean(ks)),
                k_median=float(np.median(ks)), k_q05=float(np.quantile(ks, 0.05)),
                k_q25=float(np.quantile(ks, 0.25)), k_q75=float(np.quantile(ks, 0.75)),
                k_q95=float(np.quantile(ks, 0.95)), k_max=float(np.max(ks)),
                n_depth0=int(sum(1 for d in depths if d == 0)))
    for d in range(0, max(depths) + 1):
        cnt = sum(1 for x in depths if x == d)
        base["n_depth_%d" % d] = cnt
    rows.append(base)
    hist = []
    for d in range(0, max(depths) + 1):
        ks_d = [float(k) for k, x in zip(ks, depths) if x == d]
        hist.append(dict(run_id=run_id, depth=d, k=ks_d[0] if ks_d else None, count=len(ks_d),
                         duration_s=float(sum(ks_d))))
    return rows, hist


def segment_of(t):
    if t <= BOUNDS[1] + 1e-15:
        return 0
    if t <= BOUNDS[2] + 1e-15:
        return 1
    if t <= BOUNDS[3] + 1e-15:
        return 2
    return 3


def parse_detail(detail, key):
    for part in str(detail).split(";"):
        if part.startswith(key + "="):
            try:
                return float(part.split("=", 1)[1])
            except ValueError:
                return None
    return None


def trigger_table(run_id, run, lims):
    lim_fr = float(lims["lim_friction"])
    lim_om = float(lims["lim_omega"])
    lim_la = float(lims["lim_lambda"])
    lim_rel = float(lims["lim_rel_motion"])
    rows = []
    counts = {}
    for stage in ("pre_screen", "post_screen"):
        sub_rows = [r for r in run["rej"] if r["reject_stage"] == stage]
        c = dict(run_id=run_id, stage=stage, n=len(sub_rows),
                 friction_only=0, original_only=0, both=0, neither=0)
        for r in sub_rows:
            fr_bad = False
            if stage == "pre_screen":
                kfr = parse_detail(r["detail"], "k_fr_pre")
                if kfr is not None and lim_fr > 0:
                    fr_bad = kfr > lim_fr
            else:
                kfr = parse_detail(r["detail"], "k_fr_post")
                if kfr is not None and lim_fr > 0:
                    fr_bad = kfr > lim_fr
            try:
                ro = float(r["ratio_omega"])
                rl = float(r["ratio_lambda"])
                rr = float(r["ratio_rel_motion"])
            except ValueError:
                ro = rl = rr = 0.0
            orig_bad = (ro > 1.0) or (rl > 1.0) or (rr >= 1.0)
            if fr_bad and orig_bad:
                c["both"] += 1
            elif fr_bad:
                c["friction_only"] += 1
            elif orig_bad:
                c["original_only"] += 1
            else:
                c["neither"] += 1
        rows.append(c)
    n_fr_split = sum(1 for s in run["spl"]["splits"] if s.get("friction_split"))
    rows.append(dict(run_id=run_id, stage="split_records", n=len(run["spl"]["splits"]),
                     friction_only=n_fr_split, original_only=0, both=0, neither=0))
    return rows


def friction_reconstruction(run, case, ph, run_id, tol_abs=0.0):
    h = ph["h"]
    lam = ph["lambda"]
    K = ph["K"]
    rho = ph["rho"]
    mu = ph["mu"]
    eps = ph["epsilon"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    m = rho * vol
    I = 0.4 * m * h * h
    cn = 0.5 * h * h * math.sqrt(rho * K)
    z0 = [float(v) for v in case["initial_state"]["z"]]
    zs = [None] * (len(run["traj"]) + 1)
    zs[0] = z0
    for i, tr in enumerate(run["traj"]):
        zs[i + 1] = [float(tr["z0"]), float(tr["z1"]), float(tr["z2"])]
    rec_rows = []
    check_err = []
    for idx, r in enumerate(run["sub"]):
        sub_no = int(r["sub_index"])
        zprev = zs[sub_no - 1]
        zpost = zs[sub_no]
        zmid = [0.5 * (a + b) for a, b in zip(zprev, zpost)]
        ri_full = [h * math.exp(lam * z) for z in zmid]
        inc = [0.0, 0.0, 0.0]
        pair_rates = {}
        for (i, j), pid in zip(PAIRS, PAIR_IDS):
            q = float(r["q_stage_" + pid])
            d = float(r["d_stage_" + pid])
            wt = float(r["wt_norm_stage_" + pid])
            wn = float(r["wn_stage_" + pid])
            if q >= 1.0:
                pair_rates[pid] = 0.0
                continue
            s = d / q
            wsum = ri_full[i] + ri_full[j]
            ri = s * ri_full[i] / wsum
            rj = s - ri
            N = K * h ** 3 * (1.0 - q) / (q ** 3 * s)
            kf = mu * N / math.sqrt(wt * wt + eps * eps)
            kappa = 2.0 / m + (ri * q) ** 2 / I + (rj * q) ** 2 / I
            cnd = cn if wn < 0.0 else 0.0
            rate = kf * kappa + cnd * (2.0 / m)
            pair_rates[pid] = rate
            inc[i] += rate
            inc[j] += rate
        rec = max(inc)
        stored = float(r["fr_rate_stage"])
        denom = max(1.0, abs(stored), abs(rec))
        check_err.append(abs(rec - stored) / denom)
        rec_rows.append(dict(run_id=run_id, sub_index=sub_no, t_start=float(r["t_start"]),
                             t_end=float(r["t_end"]), k=float(r["k"]),
                             fr_stored=stored, fr_reconstructed=rec,
                             rate_01=pair_rates["01"], rate_02=pair_rates["02"],
                             rate_12=pair_rates["12"],
                             inc_0=inc[0], inc_1=inc[1], inc_2=inc[2],
                             k_fr_stage=float(r["k_fr_stage"]),
                             k_fr_post_max=float(r["k_fr_post_max"]),
                             k_omega=float(r["k_omega"]), k_lambda=float(r["k_lambda"]),
                             k_omega_post=float(r["k_omega_post"]),
                             k_lambda_post=float(r["k_lambda_post"]),
                             pred_rel=float(r["pred_rel_motion"]),
                             actual_rel=float(r["actual_rel_motion"]),
                             q_min=float(r["q_stage_min"]),
                             D_ct_01=float(r["D_ct_01"]), D_ct_02=float(r["D_ct_02"]),
                             D_ct_12=float(r["D_ct_12"]),
                             D_cn_01=float(r["D_cn_01"]), D_cn_02=float(r["D_cn_02"]),
                             D_cn_12=float(r["D_cn_12"])))
    return rec_rows, check_err


def main():
    ph = json.loads((A002 / "params" / "p1_params.json").read_text(encoding="ascii"))
    physics = ph["physics"]
    case = ph["case"]
    grids = {int(g["grid"]): g for g in ph["grids"]}
    lims = {
        "p1_exp5_g3": dict(lim_friction=0.0, lim_omega=grids[3]["lim_omega"],
                           lim_lambda=grids[3]["lim_lambda"],
                           lim_rel_motion=grids[3]["lim_rel_motion"], k_cell=grids[3]["k_max"]),
        "p1_exp5_g4": dict(lim_friction=0.0, lim_omega=grids[4]["lim_omega"],
                           lim_lambda=grids[4]["lim_lambda"],
                           lim_rel_motion=grids[4]["lim_rel_motion"], k_cell=grids[4]["k_max"]),
        "p1_exp5_g7": dict(lim_friction=0.0, lim_omega=grids[7]["lim_omega"],
                           lim_lambda=grids[7]["lim_lambda"],
                           lim_rel_motion=grids[7]["lim_rel_motion"], k_cell=grids[7]["k_max"]),
        "c_g3": dict(lim_friction=1.0, lim_omega=grids[3]["lim_omega"],
                     lim_lambda=grids[3]["lim_lambda"],
                     lim_rel_motion=grids[3]["lim_rel_motion"], k_cell=grids[3]["k_max"]),
        "c_g4": dict(lim_friction=1.0, lim_omega=grids[4]["lim_omega"],
                     lim_lambda=grids[4]["lim_lambda"],
                     lim_rel_motion=grids[4]["lim_rel_motion"], k_cell=grids[4]["k_max"]),
    }
    folders = {"p1_exp5_g3": A002, "p1_exp5_g4": A002, "p1_exp5_g7": A002,
               "c_g3": A010, "c_g4": A010}
    runs = {}
    for rid in lims:
        runs[rid] = load_run(folders[rid], rid)
        st = runs[rid]["summ"]
        print("LOAD %-12s status %s n_sub %d n_splits %d n_rej %d events %d" % (
            rid, st["status"], st["n_substeps"], st["n_splits"], len(runs[rid]["rej"]),
            runs[rid]["ev"]["n_events"]))

    # ---------------- 1. overlap ----------------
    overlap_rows = []
    for a, b, label in (("c_g3", "c_g4", "T009-C c_g3 vs c_g4"),
                        ("p1_exp5_g3", "p1_exp5_g4", "original scheme C g3 vs g4"),
                        ("p1_exp5_g3", "p1_exp5_g7", "original scheme C g3 vs g7")):
        for cut in CUTOFFS:
            st = overlap_stats(runs[a]["sub"], runs[b]["sub"], cut)
            overlap_rows.append(dict(comparison=label, run_a=a, run_b=b, cutoff_s=cut, **st))
            print("OVERLAP %-34s cut %.7g n_a %d n_b %d common %d dur_common %.9g frac_a %.4f frac_b %.4f prefix_same %s first_diff %s" % (
                label, cut, st["n_a"], st["n_b"], st["n_common"], st["common_duration_s"],
                st["frac_common_of_a"] or 0, st["frac_common_of_b"] or 0,
                st["prefix_rows_same"], st["first_diff_t"]))
    write_csv_x("data/step_overlap.csv",
                ["comparison", "run_a", "run_b", "cutoff_s", "n_a", "n_b", "n_common",
                 "frac_common_of_a", "frac_common_of_b", "common_duration_s",
                 "common_duration_frac_of_a", "common_duration_frac_of_b",
                 "distinct_a", "distinct_b", "prefix_rows_same", "first_diff_t"],
                overlap_rows)

    # ---------------- 2. step distribution ----------------
    dist_rows = []
    hist_rows = []
    for rid, lim in lims.items():
        r, h = step_distribution(runs[rid]["sub"], lim["k_cell"], rid)
        dist_rows.extend(r)
        hist_rows.extend(h)
    all_depths = sorted(set(h["depth"] for h in hist_rows))
    base_fields = ["run_id", "n_steps", "k_cell", "k_min", "k_mean", "k_median", "k_q05",
                   "k_q25", "k_q75", "k_q95", "k_max", "n_depth0"] + \
                  ["n_depth_%d" % d for d in all_depths]
    write_csv_x("data/step_distribution.csv", base_fields, dist_rows)
    write_csv_x("data/step_histogram.csv",
                ["run_id", "depth", "k", "count", "duration_s"], hist_rows)
    for r in dist_rows:
        print("DIST %-12s n %d kmin %.3e kmed %.3e kmean %.3e k95 %.3e depth0 %d" % (
            r["run_id"], r["n_steps"], r["k_min"], r["k_median"], r["k_mean"], r["k_q95"],
            r["n_depth0"]))

    # ---------------- 3. triggers ----------------
    trig_rows = []
    for rid in ("c_g3", "c_g4"):
        rows = trigger_table(rid, runs[rid], lims[rid])
        for r in rows:
            r["lim_friction"] = lims[rid]["lim_friction"]
        trig_rows.extend(rows)
        for r in rows:
            print("TRIG %-6s %-15s n %5d fr_only %5d orig_only %4d both %4d neither %3d" % (
                rid, r["stage"], r["n"], r["friction_only"], r["original_only"],
                r["both"], r["neither"]))
    write_csv_x("data/split_triggers.csv",
                ["run_id", "lim_friction", "stage", "n", "friction_only", "original_only",
                 "both", "neither"], trig_rows)

    # ---------------- 4. friction reconstruction, attribution, binding ----------------
    rec_all = []
    contrib_pair_rows = []
    contrib_part_rows = []
    binding_rows = []
    for rid in ("c_g3", "c_g4"):
        rec, err = friction_reconstruction(runs[rid], case, physics, rid)
        rec_all.extend(rec)
        emax = float(np.max(err))
        emed = float(np.median(err))
        print("RECONSTRUCT %s max_rel_err %.3e median %.3e" % (rid, emax, emed))
        # attribution subsets: all, high-rate (k_fr_stage>lim), S1
        lim_fr = lims[rid]["lim_friction"]
        subsets = dict(all=rec,
                       high_kfr=[r for r in rec if r["k_fr_stage"] > lim_fr],
                       S1=[r for r in rec if r["t_end"] <= BOUNDS[1] + 1e-15])
        for sname, rows in subsets.items():
            if not rows:
                contrib_pair_rows.append(dict(run_id=rid, subset=sname, pair=pid, n=0))
                continue
            for pid in PAIR_IDS:
                vals = np.array([r["rate_" + pid] for r in rows])
                tot = np.array([r["fr_stored"] for r in rows])
                share = np.where(tot > 0, vals / np.maximum(tot, 1e-300), 0.0)
                dom = sum(1 for r in rows if r["rate_" + pid] >=
                          max(r["rate_01"], r["rate_02"], r["rate_12"]) - 1e-300
                          and r["rate_" + pid] > 0)
                contrib_pair_rows.append(dict(
                    run_id=rid, subset=sname, pair=pid, n=len(rows),
                    mean_rate=float(np.mean(vals)), max_rate=float(np.max(vals)),
                    mean_share=float(np.mean(share)), max_share=float(np.max(share)),
                    frac_dominant=dom / len(rows)))
            for p in range(3):
                vals = np.array([r["inc_%d" % p] for r in rows])
                tot = np.array([r["fr_stored"] for r in rows])
                share = np.where(tot > 0, vals / np.maximum(tot, 1e-300), 0.0)
                dom = sum(1 for r in rows if max(r["inc_0"], r["inc_1"], r["inc_2"]) > 0 and
                          int(np.argmax([r["inc_0"], r["inc_1"], r["inc_2"]])) == p)
                contrib_part_rows.append(dict(
                    run_id=rid, subset=sname, particle=p, n=len(rows),
                    mean_inc=float(np.mean(vals)), max_inc=float(np.max(vals)),
                    mean_share=float(np.mean(share)), frac_dominant=dom / len(rows)))
        # binding constraint by segment
        lim_om = lims[rid]["lim_omega"]
        lim_la = lims[rid]["lim_lambda"]
        lim_rel = lims[rid]["lim_rel_motion"]
        for si in range(4):
            rows = [r for r in rec if segment_of(0.5 * (r["t_start"] + r["t_end"])) == si]
            if not rows:
                continue
            cls = dict(friction=0, omega=0, lambda_=0, rel=0, grid_cap=0)
            rfr, rom, rla, rrel = [], [], [], []
            n_depth0 = 0
            for r in rows:
                rf = max(r["k_fr_stage"], r["k_fr_post_max"]) / lim_fr if lim_fr > 0 else 0.0
                ro = max(r["k_omega"], r["k_omega_post"]) / lim_om
                rl = max(r["k_lambda"], r["k_lambda_post"]) / lim_la
                rr = max(r["pred_rel"], r["actual_rel"]) / lim_rel
                rfr.append(rf)
                rom.append(ro)
                rla.append(rl)
                rrel.append(rr)
                if r["k"] >= lims[rid]["k_cell"] * (1.0 - 1e-12):
                    cls["grid_cap"] += 1
                    n_depth0 += 1
                else:
                    best = max(("friction", rf), ("omega", ro), ("lambda_", rl), ("rel", rr),
                               key=lambda kv: kv[1])[0]
                    cls[best] += 1
            binding_rows.append(dict(
                run_id=rid, segment=SEG_LABELS[si], n_steps=len(rows),
                n_grid_cap=cls["grid_cap"], n_friction=cls["friction"], n_omega=cls["omega"],
                n_lambda=cls["lambda_"], n_rel=cls["rel"],
                frac_friction=cls["friction"] / len(rows),
                frac_grid_cap=cls["grid_cap"] / len(rows),
                median_r_fr=float(np.median(rfr)), max_r_fr=float(np.max(rfr)),
                median_r_om=float(np.median(rom)), median_r_la=float(np.median(rla)),
                median_r_rel=float(np.median(rrel)),
                frac_r_fr_gt_half=float(np.mean(np.array(rfr) > 0.5))))
            print("BIND %-6s %-18s n %4d gridcap %4d fr %4d om %4d la %4d rel %4d med_rfr %.3g max_rfr %.2f" % (
                rid, SEG_LABELS[si], len(rows), cls["grid_cap"], cls["friction"],
                cls["omega"], cls["lambda_"], cls["rel"], float(np.median(rfr)),
                float(np.max(rfr))))
    write_csv_x("data/friction_reconstruction.csv", list(rec_all[0].keys()), rec_all)
    write_csv_x("data/friction_contrib_by_pair.csv",
                ["run_id", "subset", "pair", "n", "mean_rate", "max_rate", "mean_share",
                 "max_share", "frac_dominant"], contrib_pair_rows)
    write_csv_x("data/friction_contrib_by_particle.csv",
                ["run_id", "subset", "particle", "n", "mean_inc", "max_inc",
                 "mean_share", "frac_dominant"], contrib_part_rows)
    write_csv_x("data/binding_constraint_by_segment.csv",
                ["run_id", "segment", "n_steps", "n_grid_cap", "n_friction", "n_omega",
                 "n_lambda", "n_rel", "frac_friction", "frac_grid_cap", "median_r_fr",
                 "max_r_fr", "median_r_om", "median_r_la", "median_r_rel",
                 "frac_r_fr_gt_half"], binding_rows)

    # per-pair dissipation totals from summaries
    diss_rows = []
    for rid in ("p1_exp5_g3", "p1_exp5_g4", "c_g3", "c_g4"):
        pt = runs[rid]["summ"]["pair_totals"]
        for pid in PAIR_IDS:
            diss_rows.append(dict(run_id=rid, pair=pid, D_ct=float(pt[pid]["D_ct"]),
                                  D_cn=float(pt[pid]["D_cn"]),
                                  contact_steps=int(pt[pid]["contact_steps"]),
                                  friction_steps=int(pt[pid]["friction_steps"])))
    write_csv_x("data/pair_dissipation.csv",
                ["run_id", "pair", "D_ct", "D_cn", "contact_steps", "friction_steps"],
                diss_rows)

    # ---------------- 5. figure: accepted step size vs time ----------------
    ser = []
    for rid in ("c_g3", "c_g4", "p1_exp5_g3", "p1_exp5_g4"):
        xs = [float(r["t_end"]) for r in runs[rid]["sub"]]
        ys = [float(r["k"]) for r in runs[rid]["sub"]]
        ser.append(dict(label=rid, xs=xs, ys=ys))
    fig = "data/figures/fig_step_size_c_g3_c_g4.svg"
    svgplot.write_plot(fig, "T010 a004: accepted substep size vs time (T009-C c_g3/c_g4 vs original g3/g4)",
                       "t (s)", "accepted k (s)", ser, logy=True, xlim=(0.0, 0.000625))
    print("FIG", fig)

    # ---------------- 6. summary ----------------
    c3, c4 = runs["c_g3"]["summ"], runs["c_g4"]["summ"]
    summary = dict(
        task="T010", attempt="a004", part="Stage 1B step-grid audit",
        inputs=dict(a010_c_g3_n_sub=c3["n_substeps"], a010_c_g4_n_sub=c4["n_substeps"],
                    a002_g3_n_sub=runs["p1_exp5_g3"]["summ"]["n_substeps"],
                    a002_g4_n_sub=runs["p1_exp5_g4"]["summ"]["n_substeps"]),
        overlap=[r for r in overlap_rows if r["run_a"] == "c_g3" and r["run_b"] == "c_g4"],
        triggers=trig_rows,
        binding=binding_rows,
        files=["data/step_overlap.csv", "data/step_distribution.csv",
               "data/step_histogram.csv", "data/split_triggers.csv",
               "data/friction_reconstruction.csv", "data/friction_contrib_by_pair.csv",
               "data/friction_contrib_by_particle.csv",
               "data/binding_constraint_by_segment.csv", "data/pair_dissipation.csv", fig],
    )
    write_json_x("data/a004_audit_summary.json", summary)
    print("AUDIT_DONE rows_overlap %d rows_rec %d" % (len(overlap_rows), len(rec_all)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
