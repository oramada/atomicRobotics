"""T009 Part 2 early-phase analysis of exp5_friction_spin on high-precision grids.

Reads a002 frozen runs and T008 g1/g2 reference read-only. Writes all outputs under
this attempt's data/ directory. No solver run and no modification of raw trajectories.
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
A002 = REPO / "runs" / "T009" / "a002"
T008 = REPO / "runs" / "T008"
A005_RUNS = T008 / "a005" / "data" / "runs"
sys.path.insert(0, str(ROOT / "src"))
from common_t008 import write_csv_x, write_json_x  # noqa: E402
import physics3 as ph  # noqa: E402
import svgplot  # noqa: E402

FIELDS = ("x", "v", "w", "z")
PIDS = ("01", "02", "12")
PAIRS = ph.PAIRS_FWD
BOUNDS = [0.0, 0.0003125, 0.000625, 0.001, 0.005]
SEG_LABELS = ["S1_0_0.3125ms", "S2_0.3125_0.625ms", "S3_0.625_1ms", "S4_1ms_end"]


def read_csv(path):
    with open(path, "r", encoding="ascii", newline="") as fh:
        return list(csv.DictReader(fh))


def load_nominal(path):
    rows = read_csv(path)
    n = len(rows)
    out = dict(t=np.zeros(n), E=np.zeros(n), x=np.zeros((n, 3, 3)), v=np.zeros((n, 3, 3)),
               w=np.zeros((n, 3, 3)), z=np.zeros((n, 3)), n=n)
    for ri, r in enumerate(rows):
        out["t"][ri] = float(r["t"])
        out["E"][ri] = float(r["E_tot"])
        for i in range(3):
            for k in range(3):
                out["x"][ri, i, k] = float(r["x%d_%d" % (i, k)])
                out["v"][ri, i, k] = float(r["v%d_%d" % (i, k)])
                out["w"][ri, i, k] = float(r["w%d_%d" % (i, k)])
            out["z"][ri, i] = float(r["z%d" % i])
    return out


def align(coarse, fine, tol=1e-11):
    ic = []
    ifn = []
    tf = fine["t"]
    for i, tt in enumerate(coarse["t"]):
        j = int(np.searchsorted(tf, tt))
        cands = []
        for jj in (j - 1, j):
            if 0 <= jj < len(tf):
                cands.append((abs(tf[jj] - tt), jj))
        if not cands:
            continue
        err, jj = min(cands)
        if err <= tol:
            ic.append(i)
            ifn.append(jj)
    return np.array(ic, int), np.array(ifn, int)


def sample_seg(t):
    if t <= BOUNDS[1] + 1e-12:
        return 0
    if t <= BOUNDS[2] + 1e-12:
        return 1
    if t <= BOUNDS[3] + 1e-12:
        return 2
    return 3


def integrate_sq_segments(D, t, bounds=BOUNDS):
    """Integrate sum-of-components squared piecewise-linear D(t) over exact segments."""
    nt = len(t)
    m = D.shape[1] if D.ndim > 1 else 1
    D2 = D.reshape(nt, m)
    acc = np.zeros(len(bounds) - 1)
    for i in range(nt - 1):
        t0, t1 = float(t[i]), float(t[i + 1])
        if t1 <= t0:
            continue
        cuts = [t0, t1]
        for b in bounds[1:-1]:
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
            seg = sum(1 for bd in bounds[1:-1] if mid > bd)
            acc[seg] += val * (b - a)
    return acc


def interval_segments(ts, te, bounds=BOUNDS):
    for i in range(len(bounds) - 1):
        lo = max(ts, bounds[i])
        hi = min(te, bounds[i + 1])
        if hi > lo + 1e-18:
            yield i, (hi - lo) / (te - ts)


def early_17point(series):
    g1t = series[1]["t"]
    pair_labels = ["12", "23", "34", "45", "56", "67"]
    pairs = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7)]
    rows = []
    summary = []
    for lab, (ga, gb) in zip(pair_labels, pairs):
        A = series[ga]
        B = series[gb]
        mask = np.array([np.any(np.abs(g1t - tt) <= 1e-12) for tt in A["t"]])
        sub = dict(t=A["t"][mask], x=A["x"][mask], v=A["v"][mask], w=A["w"][mask],
                   z=A["z"][mask])
        ia, ib = align(sub, B)
        for f in FIELDS:
            D = sub[f][ia] - B[f][ib]
            nt = len(ia)
            Df = D.reshape(nt, -1)
            s = np.mean(Df * Df, axis=1)
            tot = float(np.sum(s))
            max_abs_t = []
            max_vec_t = []
            for k in range(nt):
                dk = Df[k]
                max_abs_t.append(float(np.max(np.abs(dk))))
                if f == "z":
                    max_vec_t.append(float(np.max(np.abs(dk))))
                else:
                    max_vec_t.append(float(np.max(np.sqrt(np.sum(Df[k].reshape(3, 3) ** 2, axis=1)))))
            for k in range(nt):
                share = float(s[k] / tot) if tot > 0 else 0.0
                rows.append(dict(pair=lab, field=f, t=float(sub["t"][ia[k]]),
                                 spatial_mean_sq=float(s[k]), sample_share=share,
                                 max_abs=max_abs_t[k], max_vec=max_vec_t[k]))
            nz = [k for k in range(nt) if sub["t"][ia[k]] > 0]
            if nz:
                kfirst = nz[0]
                first_share = float(s[kfirst] / tot) if tot > 0 else 0.0
                kmax = int(np.argmax(s))
                summary.append(dict(pair=lab, field=f, n_times=nt,
                                    rms17=float(np.sqrt(np.mean(Df * Df))),
                                    first_nonzero_t=float(sub["t"][ia[kfirst]]),
                                    first_nonzero_share=first_share,
                                    max_sample_t=float(sub["t"][ia[kmax]]),
                                    max_sample_share=float(s[kmax] / tot) if tot > 0 else 0.0,
                                    max_abs_all=float(max(max_abs_t)),
                                    max_abs_t=float(sub["t"][ia[int(np.argmax(max_abs_t))]])))
    return rows, summary


def dense_segments(series):
    pairs = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7)]
    rows = []
    key_rows = []
    for ga, gb in pairs:
        lab = "%d%d" % (ga, gb)
        A = series[ga]
        B = series[gb]
        ia, ib = align(A, B)
        tm = A["t"][ia]
        for f in FIELDS:
            D = A[f][ia] - B[f][ib]
            nt = len(ia)
            Df = D.reshape(nt, -1)
            m = Df.shape[1]
            s = np.mean(Df * Df, axis=1)
            tot_s = float(np.sum(s))
            integ = integrate_sq_segments(Df, tm)
            tot_i = float(np.sum(integ))
            seg_of = np.array([sample_seg(float(tt)) for tt in tm])
            per_abs = np.max(np.abs(Df), axis=1)
            if f == "z":
                per_vec = np.max(np.abs(Df), axis=1)
                per_p = np.argmax(np.abs(Df), axis=1)
            else:
                D3 = Df.reshape(nt, 3, 3)
                vn = np.sqrt(np.sum(D3 * D3, axis=2))
                per_vec = np.max(vn, axis=1)
                per_p = np.argmax(vn, axis=1)
            glob_abs_idx = int(np.argmax(per_abs))
            glob_vec_idx = int(np.argmax(per_vec))
            # overall first-sample-before check summary
            before = tm < 0.0003125 - 1e-12
            i_first = int(np.argmin(np.abs(tm - 0.0003125)))
            share_first = float(s[i_first] / tot_s) if tot_s > 0 and abs(tm[i_first] - 0.0003125) < 1e-12 else 0.0
            key_rows.append(dict(
                pair=lab, field=f, n_times=nt,
                max_abs_all=float(per_abs[glob_abs_idx]),
                t_max_abs_all=float(tm[glob_abs_idx]),
                max_vec_all=float(per_vec[glob_vec_idx]),
                t_max_vec_all=float(tm[glob_vec_idx]),
                max_abs_before_first=float(np.max(per_abs[before])) if np.any(before) else 0.0,
                t_max_abs_before=float(tm[before][int(np.argmax(per_abs[before]))]) if np.any(before) else 0.0,
                max_vec_before_first=float(np.max(per_vec[before])) if np.any(before) else 0.0,
                t_max_vec_before=float(tm[before][int(np.argmax(per_vec[before]))]) if np.any(before) else 0.0,
                sample_share_S1=float(np.sum(s[seg_of == 0]) / tot_s) if tot_s > 0 else 0.0,
                time_share_S1=float(integ[0] / tot_i) if tot_i > 0 else 0.0,
                sample_share_first_original_sample=share_first,
                max_abs_occurs_before_first=bool(glob_abs_idx < len(tm) and tm[glob_abs_idx] < 0.0003125 - 1e-12)))
            for si in range(4):
                mask = (seg_of == si)
                nseg = int(np.sum(mask))
                dur = BOUNDS[si + 1] - BOUNDS[si]
                rms_plain = float(np.sqrt(np.mean(s[mask]))) if nseg > 0 else 0.0
                rms_tw = float(np.sqrt(integ[si] / (m * dur))) if dur > 0 else 0.0
                if nseg > 0:
                    ka = int(np.argmax(per_abs[mask]))
                    kv = int(np.argmax(per_vec[mask]))
                    idxa = np.where(mask)[0][ka]
                    idxv = np.where(mask)[0][kv]
                    ma = float(per_abs[idxa])
                    mv = float(per_vec[idxv])
                    ta = float(tm[idxa])
                    tv = float(tm[idxv])
                    pv = int(per_p[idxv])
                else:
                    ma = mv = ta = tv = 0.0
                    pv = -1
                rows.append(dict(
                    pair=lab, field=f, segment=SEG_LABELS[si], t_lo=BOUNDS[si],
                    t_hi=BOUNDS[si + 1], duration=dur, n_samples=nseg,
                    rms_plain=rms_plain, rms_tw=rms_tw, max_abs=ma, max_abs_t=ta,
                    max_vec=mv, max_vec_t=tv, max_vec_particle=pv,
                    sample_share=float(np.sum(s[mask]) / tot_s) if tot_s > 0 else 0.0,
                    time_share=float(integ[si] / tot_i) if tot_i > 0 else 0.0))
    return rows, key_rows


def build_g7_series(g7, case, prm):
    p = prm
    h, lam, rho, K, Gamma, delta, mu, eps = (p["h"], p["lambda"], p["rho"], p["K"],
                                             p["Gamma"], p["delta"], p["mu"], p["epsilon"])
    vol = 4.0 * math.pi * h ** 3 / 3.0
    m = rho * vol
    I = 0.4 * m * h * h
    c = np.array(case["c"], float)
    b = c[:, 0]
    t = g7["t"]
    n = len(t)
    rows = []
    arr = {k: np.zeros((n, 3)) for k in ("w_norm", "a_norm", "alpha_norm", "a_fd_norm",
                                         "alpha_fd_norm", "tau_net_norm", "tau_sum_norm",
                                         "tau_cancel")}
    pair_arr = {pid: {k: np.zeros(n) for k in ("Nload", "ft", "wt", "wt_x", "wt_y", "wt_z",
                                               "tau_i_norm", "tau_j_norm", "q", "d",
                                               "dcn", "dct", "fnd")} for pid in PIDS}
    pair_tau_i = {pid: np.zeros((n, 3)) for pid in PIDS}
    wt_vec = {pid: np.zeros((n, 3)) for pid in PIDS}
    for it in range(n):
        x = g7["x"][it]
        v = g7["v"][it]
        w = g7["w"][it]
        z = g7["z"][it]
        F = np.zeros((3, 3))
        T = np.zeros((3, 3))
        pair_torques = {pid: np.zeros((3, 3)) for pid in PIDS}
        row = dict(t=float(t[it]))
        for pi, ((i, j), pid) in enumerate(zip(PAIRS, PIDS)):
            dx = x[j] - x[i]
            d = float(np.linalg.norm(dx))
            nvec = dx / d
            grad = ph.pair_solver_grad(d, float(z[i]), float(z[j]), float(b[i]),
                                       float(b[j]), p)
            fc = grad[0] * nvec
            sc = ph.stage_contact_pair(x[i], x[j], float(z[i]), float(z[j]), v[i], v[j],
                                       w[i], w[j], p, True)
            fd = sc["f_d"]
            F[i] += fc + fd
            F[j] -= fc + fd
            tauI = sc["tau_i"]
            tauJ = sc["tau_j"]
            T[i] += tauI
            T[j] += tauJ
            pair_torques[pid][i] = tauI
            pair_torques[pid][j] = tauJ
            pair_tau_i[pid][it] = tauI
            wv = np.asarray(sc["slip"], float)
            wtv = wv - np.dot(wv, nvec) * nvec
            wt = float(np.linalg.norm(wtv))
            wt_vec[pid][it] = wtv
            fdn = float(-np.dot(fd, nvec))
            ft = float(np.linalg.norm(fd + fdn * nvec))
            pair_arr[pid]["Nload"][it] = float(sc["n_load"])
            pair_arr[pid]["fnd"][it] = fdn
            pair_arr[pid]["ft"][it] = ft
            pair_arr[pid]["wt"][it] = wt
            pair_arr[pid]["wt_x"][it] = float(wtv[0])
            pair_arr[pid]["wt_y"][it] = float(wtv[1])
            pair_arr[pid]["wt_z"][it] = float(wtv[2])
            pair_arr[pid]["tau_i_norm"][it] = float(np.linalg.norm(tauI))
            pair_arr[pid]["tau_j_norm"][it] = float(np.linalg.norm(tauJ))
            pair_arr[pid]["q"][it] = float(sc["q"])
            pair_arr[pid]["d"][it] = d
            pair_arr[pid]["dcn"][it] = float(sc["dc_n_pow"])
            pair_arr[pid]["dct"][it] = float(sc["dc_t_pow"])
            row["d_" + pid] = d
            row["q_" + pid] = float(sc["q"])
            row["Nload_" + pid] = float(sc["n_load"])
            row["fnd_" + pid] = fdn
            row["ft_" + pid] = ft
            row["wt_" + pid] = wt
            row["wtx_" + pid] = float(wtv[0])
            row["wty_" + pid] = float(wtv[1])
            row["wtz_" + pid] = float(wtv[2])
            row["taui_x_" + pid] = float(tauI[0])
            row["taui_y_" + pid] = float(tauI[1])
            row["taui_z_" + pid] = float(tauI[2])
            row["tauj_x_" + pid] = float(tauJ[0])
            row["tauj_y_" + pid] = float(tauJ[1])
            row["tauj_z_" + pid] = float(tauJ[2])
            row["taui_norm_" + pid] = float(np.linalg.norm(tauI))
            row["tauj_norm_" + pid] = float(np.linalg.norm(tauJ))
        for i in range(3):
            ai = F[i] / m
            al = T[i] / I
            tau_sum = sum(float(np.linalg.norm(pair_torques[pid][i])) for pid in PIDS)
            tn = float(np.linalg.norm(T[i]))
            cancel = 1.0 - tn / tau_sum if tau_sum > 1e-12 else 0.0
            arr["tau_net_norm"][it, i] = tn
            arr["tau_sum_norm"][it, i] = tau_sum
            arr["tau_cancel"][it, i] = cancel
            arr["w_norm"][it, i] = float(np.linalg.norm(w[i]))
            arr["a_norm"][it, i] = float(np.linalg.norm(ai))
            arr["alpha_norm"][it, i] = float(np.linalg.norm(al))
            row["Fx_%d" % i] = float(F[i, 0])
            row["Fy_%d" % i] = float(F[i, 1])
            row["Fz_%d" % i] = float(F[i, 2])
            row["Fnorm_%d" % i] = float(np.linalg.norm(F[i]))
            row["Tx_%d" % i] = float(T[i, 0])
            row["Ty_%d" % i] = float(T[i, 1])
            row["Tz_%d" % i] = float(T[i, 2])
            row["Tnorm_%d" % i] = tn
            row["tau_cancel_%d" % i] = cancel
            row["ax_%d" % i] = float(ai[0])
            row["ay_%d" % i] = float(ai[1])
            row["az_%d" % i] = float(ai[2])
            row["anorm_%d" % i] = float(np.linalg.norm(ai))
            row["alphax_%d" % i] = float(al[0])
            row["alphay_%d" % i] = float(al[1])
            row["alphaz_%d" % i] = float(al[2])
            row["alphanorm_%d" % i] = float(np.linalg.norm(al))
            row["wx_%d" % i] = float(w[i, 0])
            row["wy_%d" % i] = float(w[i, 1])
            row["wz_%d" % i] = float(w[i, 2])
            row["wnorm_%d" % i] = float(np.linalg.norm(w[i]))
        rows.append(row)
    # finite-difference accelerations from g7 nominal nodes
    dt = float(t[1] - t[0]) if n > 1 else 0.0
    for it in range(n):
        for i in range(3):
            if 0 < it < n - 1:
                afd = (g7["v"][it + 1, i] - g7["v"][it - 1, i]) / (t[it + 1] - t[it - 1])
                alfd = (g7["w"][it + 1, i] - g7["w"][it - 1, i]) / (t[it + 1] - t[it - 1])
            else:
                afd = np.array([rows[it]["ax_%d" % i], rows[it]["ay_%d" % i],
                                rows[it]["az_%d" % i]])
                alfd = np.array([rows[it]["alphax_%d" % i], rows[it]["alphay_%d" % i],
                                 rows[it]["alphaz_%d" % i]])
            arr["a_fd_norm"][it, i] = float(np.linalg.norm(afd))
            arr["alpha_fd_norm"][it, i] = float(np.linalg.norm(alfd))
            rows[it]["afdnorm_%d" % i] = float(np.linalg.norm(afd))
            rows[it]["alphafdnorm_%d" % i] = float(np.linalg.norm(alfd))
    return rows, arr, pair_arr, pair_tau_i, wt_vec


def g7_segment_dynamics(g7, arr, pair_arr, pair_tau_i, wt_vec, prm):
    t = g7["t"]
    n = len(t)
    eps = prm["epsilon"]
    rows = []
    dt_arr = np.diff(t)
    for si in range(4):
        lo, hi = BOUNDS[si], BOUNDS[si + 1]
        if si == 0:
            mask = (t >= lo - 1e-15) & (t <= hi + 1e-15)
        elif si == 3:
            mask = (t > lo + 1e-15) & (t <= hi + 1e-15)
        else:
            mask = (t > lo + 1e-15) & (t <= hi + 1e-15)
        idx = np.where(mask)[0]
        if len(idx) == 0:
            continue
        for i in range(3):
            def add(metric, value, time=None, extra=""):
                rows.append(dict(segment=SEG_LABELS[si], t_lo=lo, t_hi=hi,
                                 entity_type="particle", entity=str(i), metric=metric,
                                 value=float(value), time=(float(time) if time is not None else ""),
                                 extra=extra))
            for metric, arrkey in (("max_a_norm", "a_norm"), ("max_alpha_norm", "alpha_norm"),
                                   ("max_alpha_fd_norm", "alpha_fd_norm"),
                                   ("max_torque_norm", "tau_net_norm"),
                                   ("max_tau_sum_norm", "tau_sum_norm"),
                                   ("max_tau_cancel", "tau_cancel"),
                                   ("max_spin_norm", "w_norm")):
                vals = arr[arrkey][idx, i]
                kk = int(np.argmax(vals))
                add(metric, vals[kk], t[idx[kk]])
            # spin component sign flips and vector direction change
            flips = 0
            for comp in range(3):
                ww = g7["w"][idx, i, comp]
                if len(ww) > 1:
                    flips += int(np.sum(np.sign(ww[1:]) * np.sign(ww[:-1]) < 0))
            add("n_spin_component_sign_flips", flips)
            if len(idx) > 1:
                dw = np.linalg.norm(np.diff(g7["w"][idx, i], axis=0), axis=1) / dt_arr[idx[:-1]]
                kk = int(np.argmax(dw))
                add("max_dwdt_norm", dw[kk], t[idx[kk]])
                wu = g7["w"][idx, i]
                nu = np.linalg.norm(wu, axis=1)
                cosang = np.sum(wu[1:] * wu[:-1], axis=1) / np.maximum(1e-30, nu[1:] * nu[:-1])
                ang = np.degrees(np.arccos(np.clip(cosang, -1.0, 1.0)))
                kk = int(np.argmax(ang))
                add("max_spin_direction_angle_deg_per_step", ang[kk], t[idx[kk]],
                    extra="deg_per_step")
                add("max_spin_direction_angle_rate_deg_s", ang[kk] / dt_arr[idx[kk]],
                    t[idx[kk]])
                for comp in range(3):
                    add("max_spin_component_step_change_%d" % comp,
                        float(np.max(np.abs(np.diff(g7["w"][idx, i, comp])))))
        for pid in PIDS:
            pa = pair_arr[pid]
            def addp(metric, value, time=None, extra=""):
                rows.append(dict(segment=SEG_LABELS[si], t_lo=lo, t_hi=hi,
                                 entity_type="pair", entity=pid, metric=metric,
                                 value=float(value), time=(float(time) if time is not None else ""),
                                 extra=extra))
            for metric, key in (("max_Nload", "Nload"), ("max_normal_damping", "fnd"),
                                ("max_friction", "ft"), ("max_tau_i_norm", "tau_i_norm"),
                                ("max_tau_j_norm", "tau_j_norm"), ("min_wt", "wt"),
                                ("max_wt", "wt")):
                vals = pa[key][idx]
                kk = int(np.argmax(vals)) if metric.startswith("max") else int(np.argmin(vals))
                addp(metric, vals[kk], t[idx[kk]])
            addp("n_samples_wt_below_eps", int(np.sum(pa["wt"][idx] < eps)))
            addp("min_q", float(np.min(pa["q"][idx])), t[idx[int(np.argmin(pa["q"][idx]))]])
            addp("max_q", float(np.max(pa["q"][idx])), t[idx[int(np.argmax(pa["q"][idx]))]])
            if len(idx) > 1:
                dv = np.linalg.norm(np.diff(wt_vec[pid][idx], axis=0), axis=1) / dt_arr[idx[:-1]]
                kk = int(np.argmax(dv))
                addp("max_dwt_dt_norm", dv[kk], t[idx[kk]])
                wv = wt_vec[pid][idx]
                nv = np.linalg.norm(wv, axis=1)
                good = (nv[1:] > 1e-5) & (nv[:-1] > 1e-5)
                if np.any(good):
                    cosang = np.sum(wv[1:] * wv[:-1], axis=1) / np.maximum(1e-30, nv[1:] * nv[:-1])
                    cosang = np.where(good, cosang, 1.0)
                    ang = np.degrees(np.arccos(np.clip(cosang, -1.0, 1.0)))
                    kk = int(np.argmax(ang))
                    addp("max_wt_direction_angle_deg", ang[kk], t[idx[kk]])
                    addp("max_wt_direction_rate_deg_s", ang[kk] / dt_arr[idx[kk]], t[idx[kk]])
                    addp("n_wt_direction_changes_gt90", int(np.sum(good & (ang > 90.0))))
                tu = pair_tau_i[pid][idx]
                nu = np.linalg.norm(tu, axis=1)
                goodt = (nu[1:] > 1e-5) & (nu[:-1] > 1e-5)
                if np.any(goodt):
                    cosang = np.sum(tu[1:] * tu[:-1], axis=1) / np.maximum(1e-30, nu[1:] * nu[:-1])
                    cosang = np.where(goodt, cosang, 1.0)
                    ang = np.degrees(np.arccos(np.clip(cosang, -1.0, 1.0)))
                    kk = int(np.argmax(ang))
                    addp("max_tau_i_direction_angle_deg", ang[kk], t[idx[kk]])
                    addp("max_tau_i_direction_rate_deg_s", ang[kk] / dt_arr[idx[kk]], t[idx[kk]])
                    addp("n_tau_i_direction_changes_gt90", int(np.sum(goodt & (ang > 90.0))))
    return rows


def substep_segment_tables(prm):
    ledger_rows = []
    num_rows = []
    event_rows = []
    for g in (3, 4, 5, 6, 7):
        base = "data/runs/p1_exp5_g%d" % g
        subs = read_csv(A002 / (base + "_substeps.csv"))
        rej = read_csv(A002 / (base + "_rejected.csv"))
        splits = json.loads((A002 / (base + "_splits.json")).read_text(encoding="ascii"))["splits"]
        events = json.loads((A002 / (base + "_events.json")).read_text(encoding="ascii"))["events"]
        for ev in events:
            event_rows.append(dict(grid=g, event_type=ev["event_type"], pair_id=ev["pair_id"],
                                   threshold_kind=ev["threshold_kind"],
                                   t_left=ev["t_left"], t_right=ev["t_right"],
                                   t_est=ev["t_est"], bracket_width=ev["bracket_width"],
                                   q_pre=ev["q_pre"], q_stage=ev["q_stage"],
                                   q_post=ev["q_post"],
                                   leaf_newton_iters=ev["leaf_newton_iters"],
                                   leaf_scaled_resid=ev["leaf_scaled_resid"]))
        ledger = {si: dict(W_drive=0.0, D_resp=0.0, D_contact_n=0.0, D_contact_t=0.0,
                           delta_E=0.0, D_cn_01=0.0, D_cn_02=0.0, D_cn_12=0.0,
                           D_ct_01=0.0, D_ct_02=0.0, D_ct_12=0.0) for si in range(4)}
        for r in subs:
            ts, te, k = float(r["t_start"]), float(r["t_end"]), float(r["k"])
            vals = dict(W_drive=float(r["W_drive"]), D_resp=float(r["D_resp"]),
                        D_contact_n=float(r["D_contact_n"]),
                        D_contact_t=float(r["D_contact_t"]), delta_E=float(r["delta_E"]))
            for pid in PIDS:
                vals["D_cn_" + pid] = float(r["D_cn_" + pid])
                vals["D_ct_" + pid] = float(r["D_ct_" + pid])
            for si, frac in interval_segments(ts, te):
                for key in ledger[si]:
                    ledger[si][key] += vals[key] * frac
        for si in range(4):
            row = dict(grid=g, segment=SEG_LABELS[si], t_lo=BOUNDS[si], t_hi=BOUNDS[si + 1])
            row.update(ledger[si])
            ledger_rows.append(row)
        # numeric segment stats
        def seg_of_mid(ts, k):
            return sample_seg(0.5 * (ts + k))
        stats = {}
        for si in range(4):
            stats[si] = dict(n_sub=0, k_vals=[], min_k=float("inf"), max_k=0.0,
                             sum_iters=0, max_iters=0, max_resid=0.0,
                             n_min_bracket=0, max_ev=0, max_nf=0, max_scr=0,
                             active_dur=[0.0, 0.0, 0.0], n_pre=0, n_post=0, n_nf=0,
                             n_switch=0, n_screen=0, n_kink=0,
                             contact_entries=0, contact_exits=0, cutoff_entries=0,
                             cutoff_exits=0)
        for r in subs:
            ts, te, k = float(r["t_start"]), float(r["t_end"]), float(r["k"])
            si = sample_seg(0.5 * (ts + te))
            st = stats[si]
            st["n_sub"] += 1
            st["k_vals"].append(k)
            st["min_k"] = min(st["min_k"], k)
            st["max_k"] = max(st["max_k"], k)
            st["sum_iters"] += int(r["newton_iters"])
            st["max_iters"] = max(st["max_iters"], int(r["newton_iters"]))
            st["max_resid"] = max(st["max_resid"], float(r["newton_scaled_resid"]))
            st["n_min_bracket"] += int(r["is_min_bracket"])
            st["max_ev"] = max(st["max_ev"], int(r["ev_depth"]))
            st["max_nf"] = max(st["max_nf"], int(r["nf_depth"]))
            st["max_scr"] = max(st["max_scr"], int(r["scr_depth"]))
            for pi, pid in enumerate(PIDS):
                if float(r["q_stage_" + pid]) < 1.0:
                    for s2, frac in interval_segments(ts, te):
                        if s2 == si:
                            st["active_dur"][pi] += frac * k
        for r in rej:
            ts, k = float(r["t_start"]), float(r["k"])
            si = sample_seg(ts + 0.5 * k)
            stage = r["reject_stage"]
            if stage == "pre_screen":
                stats[si]["n_pre"] += 1
            elif stage == "post_screen":
                stats[si]["n_post"] += 1
            elif stage == "newton_failure":
                stats[si]["n_nf"] += 1
        for sp in splits:
            ts, k = float(sp["t_start"]), float(sp["duration"])
            si = sample_seg(ts + 0.5 * k)
            reason = sp.get("reason", "")
            if reason == "event_switch_split":
                stats[si]["n_switch"] += 1
            elif "screen" in reason:
                stats[si]["n_screen"] += 1
            elif reason == "command_kink":
                stats[si]["n_kink"] += 1
        for ev in events:
            si = sample_seg(float(ev["t_est"]))
            et = ev["event_type"]
            if et == "contact_entry":
                stats[si]["contact_entries"] += 1
            elif et == "contact_exit":
                stats[si]["contact_exits"] += 1
            elif et == "cutoff_entry":
                stats[si]["cutoff_entries"] += 1
            elif et == "cutoff_exit":
                stats[si]["cutoff_exits"] += 1
        k_cell = {3: 7.8125e-5, 4: 3.90625e-5, 5: 1.953125e-5, 6: 9.765625e-6,
                  7: 4.8828125e-6}[g]
        for si in range(4):
            st = stats[si]
            dur = BOUNDS[si + 1] - BOUNDS[si]
            karr = np.array(st["k_vals"]) if st["k_vals"] else np.array([0.0])
            row = dict(
                grid=g, segment=SEG_LABELS[si], t_lo=BOUNDS[si], t_hi=BOUNDS[si + 1],
                n_substeps=st["n_sub"], min_k=st["min_k"] if st["k_vals"] else 0.0,
                median_k=float(np.median(karr)), max_k=st["max_k"],
                n_substeps_k_lt_kcell=int(np.sum(karr < k_cell * (1.0 - 1e-12))),
                n_min_bracket=st["n_min_bracket"], sum_newton_iters=st["sum_iters"],
                max_newton_iters=st["max_iters"], max_newton_resid=st["max_resid"],
                max_ev_depth=st["max_ev"], max_nf_depth=st["max_nf"],
                max_scr_depth=st["max_scr"],
                n_pre_screen_rejects=st["n_pre"], n_post_screen_rejects=st["n_post"],
                n_newton_fail_candidates=st["n_nf"], n_event_switch_splits=st["n_switch"],
                n_screen_splits=st["n_screen"], n_kink_splits=st["n_kink"],
                contact_entries_events=st["contact_entries"],
                contact_exits_events=st["contact_exits"],
                cutoff_entries_events=st["cutoff_entries"],
                cutoff_exits_events=st["cutoff_exits"],
                active_fraction_01=st["active_dur"][0] / dur if dur > 0 else 0.0,
                active_fraction_02=st["active_dur"][1] / dur if dur > 0 else 0.0,
                active_fraction_12=st["active_dur"][2] / dur if dur > 0 else 0.0,
                active_all3_fraction=(min(st["active_dur"]) / dur) if dur > 0 else 0.0)
            num_rows.append(row)
    return ledger_rows, num_rows, event_rows


def energy_state_compare(g6, g7):
    ia, ib = align(g6, g7)
    rows = []
    m = 8.0 * 4.0 * math.pi * 0.025 ** 3 / 3.0
    I = 0.4 * m * 0.025 ** 2
    for k in range(len(ia)):
        i6, i7 = ia[k], ib[k]
        v6, v7 = g6["v"][i6], g7["v"][i7]
        w6, w7 = g6["w"][i6], g7["w"][i7]
        ke6 = 0.5 * m * float(np.sum(v6 * v6))
        ke7 = 0.5 * m * float(np.sum(v7 * v7))
        sp6 = 0.5 * I * float(np.sum(w6 * w6))
        sp7 = 0.5 * I * float(np.sum(w7 * w7))
        rows.append(dict(
            t=float(g6["t"][i6]),
            dE_total=float(g6["E"][i6] - g7["E"][i7]),
            dKE_trans=float(ke6 - ke7),
            dKE_spin=float(sp6 - sp7),
            dE_other=float((g6["E"][i6] - g7["E"][i7]) - (ke6 - ke7) - (sp6 - sp7)),
            max_abs_dv=float(np.max(np.abs(v6 - v7))),
            max_abs_dw=float(np.max(np.abs(w6 - w7))),
            max_vec_dv=float(max(np.linalg.norm(v6[i] - v7[i]) for i in range(3))),
            max_vec_dw=float(max(np.linalg.norm(w6[i] - w7[i]) for i in range(3)))))
    return rows


def make_figures(g1, g2, g3, g4, g5, g6, g7, srows, g7_series, arr, pair_arr,
                 pair_tau_i, wt_vec, ledger_rows, energy_rows, prm):
    figs = ROOT / "data" / "figures"
    figs.mkdir(parents=True, exist_ok=True)
    t = g7["t"]
    def within(times, lo, hi):
        return [i for i, tt in enumerate(times) if lo - 1e-12 <= tt <= hi + 1e-12]
    # Fig 1: spin component 1z for grids g4..g7 early
    series = []
    for lab, gd in (("g4", g4), ("g5", g5), ("g6", g6), ("g7", g7)):
        idx = within(gd["t"], 0.0, 0.0002)
        series.append(dict(label="%s w1z" % lab, xs=[float(gd["t"][k]) for k in idx],
                           ys=[float(gd["w"][k, 1, 2]) for k in idx]))
    svgplot.write_plot(str(figs / "fig1_w1z_grids_early.svg"),
                       "Particle 1 z-spin, early interval (same time axis)",
                       "time t (s)", "w1z (rad/s)", series, xlim=(0.0, 0.0002))
    # Fig 2: particle 2 x-spin reversal detail
    series = []
    for lab, gd in (("g5", g5), ("g6", g6), ("g7", g7)):
        idx = within(gd["t"], 0.0, 0.00005)
        series.append(dict(label="%s w2x" % lab, xs=[float(gd["t"][k]) for k in idx],
                           ys=[float(gd["w"][k, 2, 0]) for k in idx]))
    svgplot.write_plot(str(figs / "fig2_w2x_reversal_detail.svg"),
                       "Particle 2 x-spin near initial reversal",
                       "time t (s)", "w2x (rad/s)", series, xlim=(0.0, 0.00005))
    # Fig 3: max abs spin difference per adjacent pair vs time (dense, early)
    series = []
    for pair_label in ("23", "34", "45", "56", "67"):
        rs = [r for r in srows if r["pair"] == pair_label and r["field"] == "w"
              and float(r["t_lo"]) <= 0.0003125 and float(r["rms_plain"]) > 0]
        # use per-sample data by reading series_diffs? recompute quick from nominal via stored? use a002 CSV
        pass
    sd = read_csv(A002 / "data" / "series_diffs.csv")
    for pair_label in ("34", "45", "56", "67"):
        rows = [r for r in sd if r["pair"] == pair_label and r["field"] == "w"
                and float(r["t"]) <= 0.0005]
        rows.sort(key=lambda r: float(r["t"]))
        series.append(dict(label="pair %s max|dw|" % pair_label,
                           xs=[float(r["t"]) for r in rows],
                           ys=[float(r["max_abs"]) for r in rows]))
    svgplot.write_plot(str(figs / "fig3_max_dw_pairs_early.svg"),
                       "Maximum absolute spin difference vs time (adjacent pairs, dense times)",
                       "time t (s)", "max abs spin diff (rad/s)", series,
                       xlim=(0.0, 0.0005), logy=True)
    # Fig 4: slip speeds for 3 pairs
    series = []
    for pid in PIDS:
        idx = within(t, 0.0, 0.001)
        series.append(dict(label="pair %s |wt|" % pid, xs=[float(t[k]) for k in idx],
                           ys=[float(pair_arr[pid]["wt"][k]) for k in idx]))
    svgplot.write_plot(str(figs / "fig4_slip_speed_pairs.svg"),
                       "Tangential relative slip speed at contacts (g7)",
                       "time t (s)", "|wt| (m/s)", series, xlim=(0.0, 0.001), logy=True,
                       hlines=[(prm["epsilon"], "epsilon=0.005")])
    # Fig 5: pair forces friction and normal load
    series = []
    for pid in PIDS:
        idx = within(t, 0.0, 0.001)
        series.append(dict(label="%s friction" % pid, xs=[float(t[k]) for k in idx],
                           ys=[float(pair_arr[pid]["ft"][k]) for k in idx]))
    for pid in PIDS:
        idx = within(t, 0.0, 0.001)
        series.append(dict(label="%s Nload" % pid, xs=[float(t[k]) for k in idx],
                           ys=[float(pair_arr[pid]["Nload"][k]) for k in idx], dash="5,4"))
    svgplot.write_plot(str(figs / "fig5_pair_forces.svg"),
                       "Per-pair friction force (solid) and normal load (dashed), g7",
                       "time t (s)", "force (N)", series, xlim=(0.0, 0.001))
    # Fig 6: angular acceleration norms
    series = []
    for i in range(3):
        idx = within(t, 0.0, 0.0002)
        series.append(dict(label="particle %d |alpha|" % i,
                           xs=[float(t[k]) for k in idx],
                           ys=[float(arr["alpha_norm"][k, i]) for k in idx]))
    svgplot.write_plot(str(figs / "fig6_angular_acceleration.svg"),
                       "Instantaneous angular acceleration norm (g7)",
                       "time t (s)", "|alpha| (rad/s^2)", series,
                       xlim=(0.0, 0.0002), logy=True)
    # Fig 7: net torque and sum of pair torque norms for p0 and p2
    series = []
    for i in (0, 2):
        idx = within(t, 0.0, 0.0002)
        series.append(dict(label="p%d net |tau|" % i, xs=[float(t[k]) for k in idx],
                           ys=[float(arr["tau_net_norm"][k, i]) for k in idx]))
        series.append(dict(label="p%d sum pair |tau|" % i, xs=[float(t[k]) for k in idx],
                           ys=[float(arr["tau_sum_norm"][k, i]) for k in idx], dash="5,4"))
    svgplot.write_plot(str(figs / "fig7_torque_superposition.svg"),
                       "Net torque vs sum of pair torque norms (g7)",
                       "time t (s)", "torque magnitude (N m)", series,
                       xlim=(0.0, 0.0002), logy=True)
    # Fig 8: step sizes g7
    subs = read_csv(A002 / "data" / "runs" / "p1_exp5_g7_substeps.csv")
    xs = [0.5 * (float(r["t_start"]) + float(r["t_end"])) for r in subs]
    ys = [float(r["k"]) for r in subs]
    svgplot.write_plot(str(figs / "fig8_g7_step_sizes.svg"),
                       "Accepted substep sizes, g7",
                       "time t (s)", "step k (s)", [dict(label="accepted k", xs=xs, ys=ys,
                                                         width=0.8)],
                       xlim=(0.0, 0.005), logy=True,
                       hlines=[(4.8828125e-6, "k_cell=4.8828125e-6")])
    # Fig 9: energy differences magnitude log
    series = []
    for key, lab in (("dE_total", "abs dE_total"), ("dKE_trans", "abs dKE_trans"),
                     ("dKE_spin", "abs dKE_spin")):
        series.append(dict(label=lab, xs=[r["t"] for r in energy_rows],
                           ys=[abs(r[key]) for r in energy_rows]))
    svgplot.write_plot(str(figs / "fig9_energy_component_diff.svg"),
                       "Energy component differences g6 vs g7 (absolute, log)",
                       "time t (s)", "energy magnitude (J)", series,
                       xlim=(0.0, 0.001), logy=True)
    return sorted(p.name for p in figs.glob("*.svg"))


def main():
    params = json.loads((ROOT / "params" / "p1_params_readonly_copy.json").read_text(
        encoding="ascii"))
    prm = params["physics"]
    case = params["case"]
    series = {}
    series[1] = load_nominal(A005_RUNS / "exp5_friction_spin_g1_nominal_states.csv")
    series[2] = load_nominal(A005_RUNS / "exp5_friction_spin_g2_nominal_states.csv")
    for g in (3, 4, 5, 6, 7):
        series[g] = load_nominal(A002 / "data" / "runs" / ("p1_exp5_g%d_nominal_states.csv" % g))

    s17, sum17 = early_17point(series)
    write_csv_x("data/early_17point_samples.csv",
                ["pair", "field", "t", "spatial_mean_sq", "sample_share", "max_abs",
                 "max_vec"], s17)
    write_csv_x("data/early_17point_summary.csv",
                ["pair", "field", "n_times", "rms17", "first_nonzero_t",
                 "first_nonzero_share", "max_sample_t", "max_sample_share",
                 "max_abs_all", "max_abs_t"], sum17)

    srows, key_rows = dense_segments(series)
    write_csv_x("data/early_segment_diffs.csv",
                ["pair", "field", "segment", "t_lo", "t_hi", "duration", "n_samples",
                 "rms_plain", "rms_tw", "max_abs", "max_abs_t", "max_vec", "max_vec_t",
                 "max_vec_particle", "sample_share", "time_share"], srows)
    write_csv_x("data/early_key_checks.csv",
                ["pair", "field", "n_times", "max_abs_all", "t_max_abs_all", "max_vec_all",
                 "t_max_vec_all", "max_abs_before_first", "t_max_abs_before",
                 "max_vec_before_first", "t_max_vec_before", "sample_share_S1",
                 "time_share_S1", "sample_share_first_original_sample",
                 "max_abs_occurs_before_first"], key_rows)

    g7 = series[7]
    g7_rows, arr, pair_arr, pair_tau_i, wt_vec = build_g7_series(g7, case, prm)
    fields = list(g7_rows[0].keys())
    write_csv_x("data/g7_series.csv", fields, g7_rows)
    g7_dyn = g7_segment_dynamics(g7, arr, pair_arr, pair_tau_i, wt_vec, prm)
    write_csv_x("data/g7_segment_dynamics.csv",
                ["segment", "t_lo", "t_hi", "entity_type", "entity", "metric", "value",
                 "time", "extra"], g7_dyn)

    ledger_rows, num_rows, event_rows = substep_segment_tables(prm)
    write_csv_x("data/segment_ledger_by_grid.csv",
                ["grid", "segment", "t_lo", "t_hi", "W_drive", "D_resp", "D_contact_n",
                 "D_contact_t", "delta_E", "D_cn_01", "D_cn_02", "D_cn_12", "D_ct_01",
                 "D_ct_02", "D_ct_12"], ledger_rows)
    write_csv_x("data/segment_numerics_by_grid.csv",
                ["grid", "segment", "t_lo", "t_hi", "n_substeps", "min_k", "median_k",
                 "max_k", "n_substeps_k_lt_kcell", "n_min_bracket", "sum_newton_iters",
                 "max_newton_iters", "max_newton_resid", "max_ev_depth", "max_nf_depth",
                 "max_scr_depth", "n_pre_screen_rejects", "n_post_screen_rejects",
                 "n_newton_fail_candidates", "n_event_switch_splits", "n_screen_splits",
                 "n_kink_splits", "contact_entries_events", "contact_exits_events",
                 "cutoff_entries_events", "cutoff_exits_events", "active_fraction_01",
                 "active_fraction_02", "active_fraction_12", "active_all3_fraction"], num_rows)
    write_csv_x("data/event_times_by_grid.csv",
                ["grid", "event_type", "pair_id", "threshold_kind", "t_left", "t_right",
                 "t_est", "bracket_width", "q_pre", "q_stage", "q_post",
                 "leaf_newton_iters", "leaf_scaled_resid"], event_rows)

    energy_rows = energy_state_compare(series[6], series[7])
    write_csv_x("data/energy_state_compare.csv",
                ["t", "dE_total", "dKE_trans", "dKE_spin", "dE_other", "max_abs_dv",
                 "max_abs_dw", "max_vec_dv", "max_vec_dw"], energy_rows)

    figures = make_figures(series[1], series[2], series[3], series[4], series[5],
                          series[6], series[7], srows, g7_rows, arr, pair_arr,
                          pair_tau_i, wt_vec, ledger_rows, energy_rows, prm)

    # explicit early checks
    t = g7["t"]
    checks = {}
    # 1 max difference before first original sample
    c1 = []
    for r in key_rows:
        if r["field"] not in ("v", "w"):
            continue
        c1.append(dict(pair=r["pair"], field=r["field"],
                       max_abs_all=r["max_abs_all"], t_all=r["t_max_abs_all"],
                       max_abs_before=r["max_abs_before_first"],
                       t_before=r["t_max_abs_before"],
                       max_vec_before=r["max_vec_before_first"],
                       sample_share_S1=r["sample_share_S1"],
                       time_share_S1=r["time_share_S1"],
                       occurs_before=r["max_abs_occurs_before_first"]))
    checks["max_diff_before_first_sample"] = c1
    checks["n_pairs_field_max_before"] = sum(1 for r in c1 if r["occurs_before"])
    # 2 spin reversals at g7 nominal nodes
    reversals = []
    for i in range(3):
        for comp in range(3):
            ww = g7["w"][:, i, comp]
            for k in range(len(t) - 1):
                if ww[k] * ww[k + 1] < 0.0:
                    tz = float(t[k] + (t[k + 1] - t[k]) * ww[k] / (ww[k] - ww[k + 1]))
                    reversals.append(dict(particle=i, component="xyz"[comp],
                                          t_before=float(t[k]), w_before=float(ww[k]),
                                          t_after=float(t[k + 1]), w_after=float(ww[k + 1]),
                                          t_zero_linear=tz,
                                          delta_t_step=float(t[k + 1] - t[k]),
                                          alpha_norm_at_after=float(
                                              math.sqrt(sum(g7_rows[k + 1]["alpha%s_%d" % (
                                                  c, i)] ** 2 for c in ("x", "y", "z")))),
                                          alpha_at_after=dict(
                                              x=g7_rows[k + 1]["alphax_%d" % i],
                                              y=g7_rows[k + 1]["alphay_%d" % i],
                                              z=g7_rows[k + 1]["alphaz_%d" % i])))
    checks["spin_reversals_g7"] = reversals
    checks["n_spin_reversals_g7"] = len(reversals)
    checks["min_reversal_delta_t"] = min((r["delta_t_step"] for r in reversals), default=None)
    checks["max_dwdt_component"] = max(
        float(np.max(np.abs(np.diff(g7["w"][:, i, c]) / np.diff(t))))
        for i in range(3) for c in range(3))
    # spin vector direction changes per g7 step
    angmax = 0.0
    ang_t = 0.0
    for i in range(3):
        wu = g7["w"][:, i]
        nu = np.linalg.norm(wu, axis=1)
        cosang = np.sum(wu[1:] * wu[:-1], axis=1) / np.maximum(1e-30, nu[1:] * nu[:-1])
        ang = np.degrees(np.arccos(np.clip(cosang, -1.0, 1.0)))
        kk = int(np.argmax(ang))
        if ang[kk] > angmax:
            angmax = float(ang[kk])
            ang_t = float(t[kk])
    checks["max_spin_vector_angle_per_step_deg"] = angmax
    checks["t_max_spin_vector_angle"] = ang_t
    # 3 slip near zero
    eps = prm["epsilon"]
    slip = []
    for pid in PIDS:
        wt = pair_arr[pid]["wt"]
        wv = wt_vec[pid]
        idx = np.where(wt < eps)[0]
        first_below = float(t[idx[0]]) if len(idx) else None
        kmin = int(np.argmin(wt))
        # derivative of slip vector between consecutive nodes
        rate = np.linalg.norm(np.diff(wv, axis=0), axis=1) / np.diff(t)
        krmax = int(np.argmax(rate))
        # crossing of eps downward
        below = wt < eps
        cross_t = None
        for k in range(len(t) - 1):
            if (not below[k]) and below[k + 1]:
                cross_t = float(t[k] + (t[k + 1] - t[k]) * (wt[k] - eps) / (wt[k] - wt[k + 1]))
                break
        ft = pair_arr[pid]["ft"]
        ft0 = float(ft[0])
        t_ft_10 = None
        t_ft_01 = None
        for k in range(len(t)):
            if t_ft_10 is None and ft[k] < 0.1 * ft0:
                t_ft_10 = float(t[k])
            if t_ft_01 is None and ft[k] < 0.01 * ft0:
                t_ft_01 = float(t[k])
        slip.append(dict(pair=pid, first_below_eps_t=first_below, min_wt=float(wt[kmin]),
                         min_wt_t=float(t[kmin]), max_dwt_dt=float(rate[krmax]),
                         max_dwt_dt_t=float(t[krmax]),
                         nominal_k_times_rate_over_eps=float(
                             (t[1] - t[0]) * rate[krmax] / eps),
                         eps_downcross_t=cross_t,
                         friction_initial=ft0, t_friction_below_10pct=t_ft_10,
                         t_friction_below_1pct=t_ft_01))
    checks["slip_near_zero"] = slip
    # 4 torque superposition and cancellation
    tc = []
    for i in range(3):
        canc = arr["tau_cancel"][:, i]
        kc = int(np.argmax(canc))
        t0 = float(arr["tau_net_norm"][0, i])
        t1 = None
        for k in range(len(t)):
            if t1 is None and arr["tau_net_norm"][k, i] < 0.01 * max(t0, 1e-12):
                t1 = float(t[k])
        tc.append(dict(particle=i, max_cancel=float(canc[kc]),
                       t_max_cancel=float(t[kc]),
                       net_tau_at_max=float(arr["tau_net_norm"][kc, i]),
                       sum_tau_at_max=float(arr["tau_sum_norm"][kc, i]),
                       initial_net_tau=float(arr["tau_net_norm"][0, i]),
                       t_net_below_1pct_initial=t1,
                       max_net_tau=float(np.max(arr["tau_net_norm"][:, i])),
                       t_max_net_tau=float(t[int(np.argmax(arr["tau_net_norm"][:, i]))])))
    checks["torque_cancellation"] = tc
    # 5 energy vs state (g6 vs g7)
    max_dE = max(energy_rows, key=lambda r: abs(r["dE_total"]))
    max_split = max(energy_rows, key=lambda r: max(abs(r["dKE_trans"]), abs(r["dKE_spin"])))
    max_v = max(energy_rows, key=lambda r: r["max_vec_dv"])
    max_w = max(energy_rows, key=lambda r: r["max_vec_dw"])
    checks["energy_vs_state"] = dict(
        max_abs_dE_total=abs(max_dE["dE_total"]), t_max_dE=max_dE["t"],
        max_abs_dKE_trans=max(abs(r["dKE_trans"]) for r in energy_rows),
        max_abs_dKE_spin=max(abs(r["dKE_spin"]) for r in energy_rows),
        max_abs_dE_other=max(abs(r["dE_other"]) for r in energy_rows),
        at_max_split_t=max_split["t"], max_split_value=float(
            max(abs(max_split["dKE_trans"]), abs(max_split["dKE_spin"]))),
        max_vec_dv=max_v["max_vec_dv"], t_max_dv=max_v["t"],
        max_vec_dw=max_w["max_vec_dw"], t_max_dw=max_w["t"],
        energy_scale=float(np.max(np.abs(g7["E"]))),
        max_dE_over_energy_scale=abs(max_dE["dE_total"]) / float(np.max(np.abs(g7["E"]))))
    # dynamics peaks at g7
    checks["g7_overall_peaks"] = dict(
        max_alpha_norm=float(np.max(arr["alpha_norm"])),
        max_alpha_t=float(t[int(np.unravel_index(np.argmax(arr["alpha_norm"]),
                                                 arr["alpha_norm"].shape)[0])]),
        max_a_norm=float(np.max(arr["a_norm"])),
        max_spin_norm=float(np.max(arr["w_norm"])),
        max_friction=float(max(np.max(pair_arr[p]["ft"]) for p in PIDS)),
        max_Nload=float(max(np.max(pair_arr[p]["Nload"]) for p in PIDS)),
        min_d=float(min(np.min(pair_arr[p]["d"]) for p in PIDS)),
        max_alpha_fd_diff=float(np.max(np.abs(arr["alpha_norm"] - arr["alpha_fd_norm"]))))
    checks["figures"] = figures
    write_json_x("data/early_checks.json", checks)
    print("EARLY_ANALYSIS_DONE figures=%d checks_reversals=%d" % (len(figures), len(reversals)))
    print("max_diff_before_first_count", checks["n_pairs_field_max_before"])
    print("min_reversal_delta_t", checks["min_reversal_delta_t"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
