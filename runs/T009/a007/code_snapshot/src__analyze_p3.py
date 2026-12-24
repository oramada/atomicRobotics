"""T009 a004 Part 3 analysis: diagnostic controls coverage and convergence vs F0.

Reads only frozen a002 (F0 baseline) and a004 run outputs. Writes under data/.
"""
import sys
sys.dont_write_bytecode = True

import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[4]
A002 = REPO / "runs" / "T009" / "a002"
T008 = REPO / "runs" / "T008"
sys.path.insert(0, str(ROOT / "src"))
from common_t008 import write_csv_x, write_json_x  # noqa: E402
import physics3 as ph  # noqa: E402
import svgplot  # noqa: E402

FIELDS = ("x", "v", "w", "z")
PAIRS = [(3, 4), (4, 5), (5, 6), (6, 7)]
PAIR_IDS = ("01", "02", "12")
HIST_T = np.linspace(0.0, 0.005, 17)


def read_csv(path):
    with open(path, "r", encoding="ascii", newline="") as fh:
        return list(csv.DictReader(fh))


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
    ia = []
    ib = []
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


def interp_exact_sq(t, s, lo, hi):
    """Integral over [lo,hi] of the piecewise-linear-in-time squared spatial mean."""
    total = 0.0
    for k in range(len(t) - 1):
        ta, tb = t[k], t[k + 1]
        a = max(ta, lo)
        b = min(tb, hi)
        if b <= a:
            continue
        dt = tb - ta
        s0, s1 = s[k], s[k + 1]
        fa = s0 + (s1 - s0) * (a - ta) / dt
        fb = s0 + (s1 - s0) * (b - ta) / dt
        total += (b - a) * (fa * fa + fa * fb + fb * fb) / 3.0
    return float(total)


def diff_metrics(A, B, ia, ib, f, tlim=None, particle_subset=None):
    t = A["t"][ia]
    if tlim is not None:
        keep = t <= tlim
        ia = ia[keep]
        ib = ib[keep]
        t = t[keep]
    nt = len(t)
    D = A[f][ia] - B[f][ib]
    if particle_subset is not None:
        D = D[:, list(particle_subset)]
    if f == "z":
        comp = D.reshape(nt, -1)
        spatial = np.mean(comp * comp, axis=1)
        absd = np.abs(comp)
        norms = absd
    else:
        comp = D.reshape(nt, D.shape[1], 3)
        spatial = np.mean(comp * comp, axis=(1, 2))
        absd = np.abs(comp.reshape(nt, -1))
        norms = np.sqrt(np.sum(comp * comp, axis=2))
    rms = float(np.sqrt(np.mean(comp * comp)))
    dur = float(t[-1] - t[0]) if nt >= 2 else 0.0
    if nt >= 2 and dur > 0:
        integ = interp_exact_sq(t, spatial, t[0], t[-1])
        rms_tw = float(math.sqrt(max(0.0, integ / dur)))
    else:
        rms_tw = rms
    max_abs = float(np.max(absd))
    ti, pi = np.unravel_index(int(np.argmax(absd)), absd.shape)
    mv = float(np.max(norms))
    return dict(n_times=int(nt), rms=rms, rms_tw=rms_tw, max_abs=max_abs,
                max_abs_t=float(t[ti]), max_vec=mv)


def metrics_full_early(A, B, f, subset=None):
    ia, ib = align(A, B)
    full = diff_metrics(A, B, ia, ib, f, None, subset)
    early = diff_metrics(A, B, ia, ib, f, 0.0003125, subset)
    # historical 17-point sample metrics
    ih = []
    for tt in HIST_T:
        k = int(np.argmin(np.abs(A["t"] - tt)))
        if abs(A["t"][k] - tt) <= 1e-11:
            ih.append(k)
    ih = np.array(ih, dtype=int)
    jh = []
    for k in ih:
        tt = A["t"][k]
        j = int(np.argmin(np.abs(B["t"] - tt)))
        if abs(B["t"][j] - tt) > 1e-11:
            jh.append(-1)
        else:
            jh.append(j)
    good = [a for a, b in zip(ih, jh) if b >= 0]
    jgood = [b for a, b in zip(ih, jh) if b >= 0]
    hi = diff_metrics(A, B, np.array(good, dtype=int), np.array(jgood, dtype=int), f, None, subset)
    return dict(full=full, early=early, hist=hi)


def fraction_below(q, t, thr=1.0):
    tot = 0.0
    for k in range(len(t) - 1):
        q0, q1 = q[k], q[k + 1]
        if q0 < thr and q1 < thr:
            tot += t[k + 1] - t[k]
        elif (q0 < thr) != (q1 < thr):
            frac = (thr - q0) / (q1 - q0)
            if q0 < thr:
                tot += (t[k + 1] - t[k]) * frac
            else:
                tot += (t[k + 1] - t[k]) * (1.0 - frac)
    return float(tot)


def path_lim(grid, params, key):
    for g in params["grids"]:
        if int(g["grid"]) == int(grid):
            return g[key]
    raise KeyError(grid)


def check_numeric(control_name, grid, params, ctrl, gates_rn):
    runs = ROOT / "data" / "runs"
    run_id = "p3_%s_g%d" % (control_name, grid)
    summ = json.loads((runs / ("%s_summary_core.json" % run_id)).read_text(encoding="ascii"))
    subs = read_csv(runs / ("%s_substeps.csv" % run_id))
    p = ctrl["physics"]
    h = p["h"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    m = p["rho"] * vol
    I = 0.4 * m * h * h
    st0 = ctrl["case"]["initial_state"]
    x0 = np.array(st0["x"], float)
    v0 = np.array(st0["v"], float)
    w0 = np.array(st0["w"], float)
    P0 = np.array(summ["P_init"], float)
    L0 = np.array(summ["L_init"], float)
    v_char = max(float(np.linalg.norm(v0[i])) for i in range(3))
    Pscale = max(float(np.linalg.norm(P0)),
                 m * sum(float(np.linalg.norm(v0[i])) for i in range(3)), m * 0.01)
    cm = np.mean(x0, axis=0)
    Lorb = sum(m * float(np.linalg.norm(x0[i] - cm)) * float(np.linalg.norm(v0[i]))
               + I * float(np.linalg.norm(w0[i])) for i in range(3))
    Lscale = max(float(np.linalg.norm(L0)), Lorb, m * h * max(v_char, 0.01), I)
    max_norm_e = max_net_f = max_net_t = max_pair = max_newton = max_pproj = 0.0
    max_an_om = max_an_la = 0.0
    min_dresp = min_dcn = min_dct = float("inf")
    for r in subs:
        ws = float(r["work_scale"])
        rd = float(r["R_disc"])
        de = float(r["delta_E"])
        led = float(r["W_drive"]) - float(r["D_resp"]) - float(r["D_contact_n"]) - float(r["D_contact_t"])
        max_norm_e = max(max_norm_e, max(abs(rd), abs(de - led)) / (1.0 + ws))
        max_net_f = max(max_net_f, abs(float(r["net_stage_force_norm"])))
        max_net_t = max(max_net_t, abs(float(r["net_stage_torque_norm"])))
        max_pproj = max(max_pproj, abs(float(r["P_proj"])))
        max_pair = max(max_pair, abs(float(r["dg_work_pair_resid"])),
                       abs(float(r["damp_power_resid"])), abs(float(r["dw_work_err"])))
        max_newton = max(max_newton, float(r["newton_scaled_resid"]))
        for key, acc in (("an_k_omega_post_max", "om"), ("an_k_lambda_post_max", "la")):
            val = r.get(key, "")
            if val not in ("", None):
                if acc == "om":
                    max_an_om = max(max_an_om, float(val))
                else:
                    max_an_la = max(max_an_la, float(val))
        min_dresp = min(min_dresp, float(r["D_resp"]))
        for pid in PAIR_IDS:
            min_dcn = min(min_dcn, float(r["D_cn_" + pid]))
            min_dct = min(min_dct, float(r["D_ct_" + pid]))
    cum_e = abs(float(summ["ledger_identity_gap"])) / (1.0 + float(summ["total_abs_work"]))
    P_rel = float(summ["max_norm_P_drift_from_init"]) / Pscale
    L_rel = float(summ["max_norm_L_drift_from_init"]) / Lscale
    lim_om = float(path_lim(grid, params, "lim_omega"))
    lim_la = float(path_lim(grid, params, "lim_lambda"))
    lim_rel = float(path_lim(grid, params, "lim_rel_motion"))
    rt = 1.0 + float(gates_rn["local_screen_rel_tol"])
    checks = dict(
        completed=(summ["status"] == "COMPLETED"),
        newton_1e_12=(max_newton <= float(gates_rn["newton_resid_max"])),
        per_step_norm_energy=(max_norm_e <= float(gates_rn["per_step_norm_energy_max"])),
        cumulative_norm_energy=(cum_e <= float(gates_rn["cumulative_norm_energy_max"])),
        pairing_resid=(max_pair <= float(gates_rn["pairing_resid_max_abs"])),
        net_force_abs=(max_net_f <= float(gates_rn["max_net_force_abs"])),
        net_torque_abs=(max_net_t <= float(gates_rn["max_net_torque_abs"])),
        P_proj_zero=(max_pproj <= float(gates_rn["max_net_force_abs"])),
        momentum_rel=(P_rel <= float(gates_rn["momentum_rel_max"])),
        angular_rel=(L_rel <= float(gates_rn["angular_rel_max"])),
        screen_omega=(max(float(summ["max_k_omega"]), float(summ["max_k_omega_post"]),
                          max_an_om) <= lim_om * rt),
        screen_lambda=(max(float(summ["max_k_lambda"]), float(summ["max_k_lambda_post"]),
                           max_an_la) <= lim_la * rt),
        screen_rel_motion=(max(float(summ["max_pred_rel_motion"]),
                               float(summ["max_actual_rel_motion"])) <= lim_rel * rt),
        z_lt_1=(float(summ["z_abs_max"]) < float(gates_rn["z_abs_max_less_than"])),
        core_min_d=(float(summ["min_d_nodes"]) >= float(gates_rn["core_min_d"])),
        dissipation_nonneg=(min_dresp >= -1e-18 and min_dcn >= -1e-18 and min_dct >= -1e-18),
    )
    failed = [k for k, v in checks.items() if not v]
    return dict(control=control_name, grid=grid, run_id=run_id, status=summ["status"],
                numeric_pass=(len(failed) == 0), failed_checks=";".join(failed),
                max_newton_scaled_resid=max_newton, max_per_step_norm_energy=max_norm_e,
                cumulative_norm_energy=cum_e, max_k_omega=max(float(summ["max_k_omega"]),
                                                              float(summ["max_k_omega_post"]),
                                                              max_an_om),
                max_k_lambda=max(float(summ["max_k_lambda"]),
                                 float(summ["max_k_lambda_post"]), max_an_la),
                max_pred_rel_motion=float(summ["max_pred_rel_motion"]),
                max_actual_rel_motion=float(summ["max_actual_rel_motion"]),
                min_d_nodes=float(summ["min_d_nodes"]), z_abs_max=float(summ["z_abs_max"]),
                wall_time_s=float(summ["wall_time_s"]))


def coverage_rows(name, grid, A, params, ctrl, run_meta):
    t = A["t"]
    p = ctrl["physics"]
    x = A["x"]
    v = A["v"]
    w = A["w"]
    z = A["z"]
    out = []
    x0 = x[0]
    for (i, j), pid in zip(ph.PAIRS_FWD, PAIR_IDS):
        d = np.linalg.norm(x[:, j, :] - x[:, i, :], axis=1)
        s = p["h"] * (np.exp(p["lambda"] * z[:, i]) + np.exp(p["lambda"] * z[:, j]))
        q = d / s
        dur = fraction_below(q, t, 1.0)
        out.append(dict(
            control=name, grid=grid, pair=pid, q_init=float(q[0]), q_min=float(np.min(q)),
            q_max=float(np.max(q)), q_final=float(q[-1]), d_init=float(d[0]),
            d_min=float(np.min(d)), d_max=float(np.max(d)),
            contact_duration_s=dur, contact_fraction=dur / float(t[-1] - t[0]),
            contact_any=(float(np.min(q)) < 1.0),
            contact_exit_event=run_meta["contact_exits"] if pid else None))
    speeds = np.linalg.norm(v, axis=2)
    spins = np.linalg.norm(w, axis=2)
    disp = np.linalg.norm(x - x[0][None, :, :], axis=2)
    meta = dict(
        control=name, grid=grid, max_speed=float(np.max(speeds)),
        max_spin=float(np.max(spins)), max_z_abs=float(np.max(np.abs(z))),
        max_displacement=float(np.max(disp)),
        motion_any=(float(np.max(speeds)) > 1e-4 or float(np.max(spins)) > 1e-3),
        D_contact_t_sum=run_meta["D_contact_t_sum"],
        D_contact_n_sum=run_meta["D_contact_n"],
        friction_any=(run_meta["D_contact_t_sum"] > 0.0),
        n_substeps=run_meta["n_substeps"])
    return out, meta


def main():
    params = json.loads((ROOT / "params" / "p3_params.json").read_text(encoding="ascii"))
    gates_path = T008 / "a005" / "params" / "gates_layer2.json"
    gates = json.loads(gates_path.read_text(encoding="ascii"))
    gates_rn = gates["run_numeric"]
    controls = params["controls"]
    order = params["control_order"]
    grids = [int(g["grid"]) for g in params["grids"]]
    tols = params["tolerances"]
    floors = params["floors"]

    run_meta = {}
    for r in read_csv(ROOT / "data" / "run_index_p3.csv"):
        run_meta[(r["control"], int(r["grid"]))] = dict(
            status=r["status"], contact_exits=float(r["contact_exits"] or 0.0),
            D_contact_t_sum=float(r["D_contact_t_sum"] or 0.0),
            D_contact_n=float(r["D_contact_n"] or 0.0), n_substeps=int(r["n_substeps"] or 0))
    for g in grids:
        sm = json.loads((A002 / "data" / "runs" / (
            "p1_exp5_g%d_summary_core.json" % g)).read_text(encoding="ascii"))
        pt = sm["pair_totals"]
        run_meta[("F0", g)] = dict(
            status=sm["status"],
            contact_exits=float(sm["event_counts"]["contact_exits"]),
            D_contact_t_sum=sum(float(pt[p]["D_ct"]) for p in PAIR_IDS),
            D_contact_n=sum(float(pt[p]["D_cn"]) for p in PAIR_IDS),
            n_substeps=int(sm["n_substeps"]))

    series = {}
    for name in order:
        if name == "F0":
            for g in grids:
                series[(name, g)] = load_nominal(
                    A002 / "data" / "runs" / ("p1_exp5_g%d_nominal_states.csv" % g))
        else:
            for g in grids:
                series[(name, g)] = load_nominal(
                    ROOT / "data" / "runs" / ("p3_%s_g%d_nominal_states.csv" % (name, g)))

    # numeric checks
    nrows = []
    for name in order:
        for g in grids:
            if name == "F0":
                continue
            nrows.append(check_numeric(name, g, params, controls[name], gates_rn))
    write_csv_x("data/p3_run_checks.csv", list(nrows[0].keys()), nrows)

    # coverage
    cov_rows = []
    cov_meta = []
    for name in order:
        for g in (3, 4, 5, 6, 7):
            rows, meta = coverage_rows(name, g, series[(name, g)], params, controls[name],
                                       run_meta.get((name, g), dict(
                                           contact_exits=0.0, D_contact_t_sum=0.0,
                                           D_contact_n=0.0, n_substeps=0)))
            cov_rows.extend(rows)
            cov_meta.append(meta)
    write_csv_x("data/p3_coverage.csv", list(cov_rows[0].keys()), cov_rows)
    write_csv_x("data/p3_coverage_meta.csv", list(cov_meta[0].keys()), cov_meta)

    # convergence per control and field
    conv_rows = []
    conv = {}
    for name in order:
        conv[name] = {}
        for pair in PAIRS:
            g1, g2 = pair
            for f in FIELDS:
                res = metrics_full_early(series[(name, g1)], series[(name, g2)], f)
                conv[name][(pair, f)] = res
                for mode in ("full", "early", "hist"):
                    m = res[mode]
                    conv_rows.append(dict(control=name, grid_pair="%d%d" % pair, field=f,
                                          mode=mode, n_times=m["n_times"], rms=m["rms"],
                                          rms_tw=m["rms_tw"], max_abs=m["max_abs"],
                                          max_abs_t=m["max_abs_t"], max_vec=m["max_vec"]))
    write_csv_x("data/p3_convergence_long.csv", list(conv_rows[0].keys()), conv_rows)

    # compact convergence table with ratios and acceptance
    acc_rows = []
    summary_runs = {}
    for name in order:
        for f in FIELDS:
            row = dict(control=name, field=f)
            for pair in PAIRS:
                tag = "%d%d" % pair
                m = conv[name][(pair, f)]
                row["rms_dense_" + tag] = m["full"]["rms"]
                row["rms_hist_" + tag] = m["hist"]["rms"]
                row["rms_S1_" + tag] = m["early"]["rms"]
                row["maxabs_" + tag] = m["full"]["max_abs"]
                row["tmax_" + tag] = m["full"]["max_abs_t"]
            for mode in ("dense", "hist"):
                d45 = conv[name][((4, 5), f)]["full" if mode == "dense" else "hist"]["rms"]
                d56 = conv[name][((5, 6), f)]["full" if mode == "dense" else "hist"]["rms"]
                d67 = conv[name][((6, 7), f)]["full" if mode == "dense" else "hist"]["rms"]
                ok = (d56 <= tols[f] and d67 <= tols[f]
                      and (d56 < d45 or d45 <= floors[f])
                      and (d67 < d56 or d56 <= floors[f]))
                row["accept_" + mode] = ok
                row["D45_" + mode] = d45
                row["D56_" + mode] = d56
                row["D67_" + mode] = d67
            acc_rows.append(row)
        summary_runs[name] = {}
    write_csv_x("data/p3_convergence_summary.csv", list(acc_rows[0].keys()), acc_rows)

    # early comparison vs F0, S1 rms at pairs 34..67
    ec_rows = []
    for name in order:
        for tag in ("34", "45", "56", "67"):
            pair = (int(tag[0]), int(tag[1]))
            for f in ("v", "w"):
                me = conv[name][(pair, f)]["early"]["rms"]
                mf = conv[name][(pair, f)]["full"]["rms"]
                mw = conv[name][(pair, f)]["full"]["rms_tw"]
                f0e = conv["F0"][(pair, f)]["early"]["rms"]
                f0f = conv["F0"][(pair, f)]["full"]["rms"]
                ec_rows.append(dict(control=name, grid_pair=tag, field=f,
                                    rms_S1=me, rms_dense=mf, rms_tw_dense=mw,
                                    S1_ratio_to_F0=me / f0e if f0e > 0 else None,
                                    dense_ratio_to_F0=mf / f0f if f0f > 0 else None))
    write_csv_x("data/p3_early_compare.csv", list(ec_rows[0].keys()), ec_rows)

    # subset pair 01 for P1 vs F0 over particles 0,1
    sub_rows = []
    if "P1" in order:
        for name in ("F0", "P1"):
            for tag in ("45", "56", "67"):
                pair = (int(tag[0]), int(tag[1]))
                for f in ("v", "w"):
                    res = metrics_full_early(series[(name, pair[0])], series[(name, pair[1])],
                                             f, subset=[0, 1])
                    sub_rows.append(dict(control=name, grid_pair=tag, field=f,
                                         rms_S1_pair01=res["early"]["rms"],
                                         rms_dense_pair01=res["full"]["rms"],
                                         maxabs_pair01=res["full"]["max_abs"]))
    sub_fields = ["control", "grid_pair", "field", "rms_S1_pair01",
                  "rms_dense_pair01", "maxabs_pair01"]
    write_csv_x("data/p3_p1_pair01_subset.csv", sub_fields, sub_rows)

    # figures: spatial RMS of v and w difference g5-g6 vs time, all controls
    figs = []
    for f in ("w", "v"):
        ser = []
        for name in order:
            A = series[(name, 5)]
            B = series[(name, 6)]
            ia, ib = align(A, B)
            t = A["t"][ia]
            keep = t <= 0.0005
            ia2, ib2 = ia[keep], ib[keep]
            t2 = A["t"][ia2]
            D = A[f][ia2] - B[f][ib2]
            spatial = np.sqrt(np.mean(D.reshape(len(t2), -1) ** 2, axis=1))
            ser.append(dict(label=name, xs=t2.tolist(), ys=spatial.tolist()))
        path = "data/figures/fig_p3_%s_diff_g5g6_early.svg" % f
        svgplot.write_plot(path, "T009 a004: spatial RMS of %s difference g5-g6, 0-0.5 ms" % f,
                           "t (s)", "spatial RMS of %s difference" % f, ser,
                           logy=True, xlim=(0.0, 0.0005))
        figs.append(path)

    # summary json
    def acc_of(name, f, mode):
        key = "accept_" + mode
        for r in acc_rows:
            if r["control"] == name and r["field"] == f:
                return bool(r[key])
        raise KeyError((name, f, mode))

    def ec_val(name, tag, f, col):
        for r in ec_rows:
            if r["control"] == name and r["grid_pair"] == tag and r["field"] == f:
                return r[col]
        raise KeyError((name, tag, f, col))

    cov_summary = {}
    for row in cov_meta:
        if row["grid"] != 7:
            continue
        name = row["control"]
        pairs = {}
        for rr in cov_rows:
            if rr["control"] == name and rr["grid"] == 7:
                pairs[rr["pair"]] = dict(q_init=rr["q_init"], q_min=rr["q_min"],
                                         contact_fraction=rr["contact_fraction"])
        cov_summary[name] = dict(pairs=pairs, max_speed=row["max_speed"],
                                 max_spin=row["max_spin"],
                                 max_displacement=row["max_displacement"],
                                 friction_any=row["friction_any"],
                                 D_contact_t_sum=row["D_contact_t_sum"],
                                 D_contact_n_sum=row["D_contact_n_sum"],
                                 motion_any=row["motion_any"])

    summary = dict(
        task="T009", attempt="a004", part="Part 3",
        all_runs_completed=all(r["status"] == "COMPLETED" for r in nrows),
        all_numeric_pass=all(r["numeric_pass"] for r in nrows),
        run_checks=nrows,
        coverage_g7=cov_summary,
        acceptance={name: {f: dict(dense=acc_of(name, f, "dense"),
                                   hist=acc_of(name, f, "hist"))
                           for f in FIELDS} for name in order},
        early_S1_ratios={
            name: {"%s_%s" % (tag, f): dict(S1_ratio=ec_val(name, tag, f, "S1_ratio_to_F0"),
                                            dense_ratio=ec_val(name, tag, f, "dense_ratio_to_F0"),
                                            rms_S1=ec_val(name, tag, f, "rms_S1"))
                   for tag in ("45", "56", "67") for f in ("v", "w")}
            for name in order},
        p1_pair01_subset=sub_rows,
        figures=figs,
        files=["data/p3_run_checks.csv", "data/p3_coverage.csv",
               "data/p3_coverage_meta.csv", "data/p3_convergence_long.csv",
               "data/p3_convergence_summary.csv", "data/p3_early_compare.csv",
               "data/p3_p1_pair01_subset.csv"] + figs)
    write_json_x("data/p3_summary.json", summary)

    # console key output
    f0w = conv["F0"][((6, 7), "w")]["full"]["rms"]
    f0v = conv["F0"][((6, 7), "v")]["full"]["rms"]
    print("P3_DONE runs_completed", summary["all_runs_completed"],
          "numeric_pass", summary["all_numeric_pass"], "figs", len(figs))
    print("REPRO_F0_D67_w %.6e v %.6e (expect 9.650e-4, 9.476e-6)" % (f0w, f0v))
    bad = [(r["control"], r["grid"], r["failed_checks"]) for r in nrows if not r["numeric_pass"]]
    print("NUMERIC_FAILS", len(bad), bad[:10])
    for name in order:
        print("ACC", name, {f: (acc_of(name, f, "dense"), acc_of(name, f, "hist"))
                            for f in FIELDS})
    for name in order:
        r45v = ec_val(name, "45", "v", "S1_ratio_to_F0")
        r45w = ec_val(name, "45", "w", "S1_ratio_to_F0")
        r56v = ec_val(name, "56", "v", "S1_ratio_to_F0")
        r56w = ec_val(name, "56", "w", "S1_ratio_to_F0")
        print("S1RATIO %-5s 45 v %.4f w %.4f | 56 v %.4f w %.4f" % (
            name, r45v, r45w, r56v, r56w))
    for name in order:
        cs = cov_summary[name]
        print("COV", name, "speed %.4g spin %.4g Dct %.3e Dcn %.3e" % (
            cs["max_speed"], cs["max_spin"], cs["D_contact_t_sum"], cs["D_contact_n_sum"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
