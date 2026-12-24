#!/usr/bin/env python
"""T011 a001: errata-side paired reanalysis of sealed T010 Q4 controls (G1-G4)
and isolated-particle response timescale analysis. Read-only on T010."""
import sys
sys.dont_write_bytecode = True
import csv
import json
import math
import os
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ATT = HERE.parent
REPO = ATT.parents[2]
T010 = REPO / "runs" / "T010"
A011_RUNS = T010 / "a011" / "data" / "runs"
A014_RUNS = T010 / "a014" / "data" / "runs"
OUT = ATT / "data"
OUT.mkdir(exist_ok=True)

PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
PNAMES = ["01", "02", "03", "12", "13", "23"]
CASES = ["Q4_S0", "Q4_S1", "Q4_D0", "Q4_D1"]
H = 0.025
LAM = 0.12
M = 5.2359878e-4
I_SPIN = 1.3089969e-7
VOL = 4.0 * math.pi * H ** 3 / 3.0

def write_csv(name, rows, fields=None):
    path = OUT / name
    if fields is None:
        fields = list(rows[0].keys())
    with open(path, "x", newline="", encoding="ascii") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    return path

def load_nominal(grid, case):
    if grid == 4:
        p = A014_RUNS / ("l2x_%s_g4_nominal_states.csv" % case)
    else:
        p = A011_RUNS / ("l2_%s_g%d_nominal_states.csv" % (case, grid))
    rows = list(csv.DictReader(open(p, encoding="ascii")))
    t = np.array([float(r["t"]) for r in rows])
    N = len(t)
    x = np.zeros((N, 4, 3)); v = np.zeros((N, 4, 3)); w = np.zeros((N, 4, 3))
    z = np.zeros((N, 4)); E = np.zeros(N)
    P = np.zeros((N, 3)); L = np.zeros((N, 3))
    for r_i, r in enumerate(rows):
        E[r_i] = float(r["E_tot"])
        P[r_i] = [float(r["Px"]), float(r["Py"]), float(r["Pz"])]
        L[r_i] = [float(r["Lx"]), float(r["Ly"]), float(r["Lz"])]
        for i in range(4):
            for a in range(3):
                x[r_i, i, a] = float(r["x%d_%d" % (i, a)])
                v[r_i, i, a] = float(r["v%d_%d" % (i, a)])
                w[r_i, i, a] = float(r["w%d_%d" % (i, a)])
            z[r_i, i] = float(r["z%d" % i])
    return dict(t=t, x=x, v=v, w=w, z=z, E=E, P=P, L=L)

def load_substeps(grid, case):
    if grid == 4:
        p = A014_RUNS / ("l2x_%s_g4_substeps.csv" % case)
    else:
        p = A011_RUNS / ("l2_%s_g%d_substeps.csv" % (case, grid))
    rows = list(csv.DictReader(open(p, encoding="ascii")))
    return rows

def load_summary(grid, case):
    if grid == 4:
        p = A014_RUNS / ("l2x_%s_g4_summary_core.json" % case)
    else:
        p = A011_RUNS / ("l2_%s_g%d_summary_core.json" % (case, grid))
    return json.load(open(p, encoding="ascii"))

def cumulative(rows, cols, t_nom):
    order = sorted(range(len(rows)), key=lambda k: float(rows[k]["t_end"]))
    arr = {c: np.array([float(rows[k][c]) for k in order]) for c in cols}
    te = np.array([float(rows[k]["t_end"]) for k in order])
    out = {c: np.zeros(len(t_nom)) for c in cols}
    j = 0
    run = {c: 0.0 for c in cols}
    for i, tn in enumerate(t_nom):
        while j < len(te) and te[j] <= tn + 1e-14 * max(1.0, abs(tn)):
            for c in cols:
                run[c] += arr[c][j]
            j += 1
        for c in cols:
            out[c][i] = run[c]
    if j != len(te):
        raise RuntimeError("substeps not fully covered at final nominal time")
    return out

def geom_and_state(d, cum):
    N = len(d["t"])
    out = {}
    edge = np.zeros((N, 6))
    for k, (i, j) in enumerate(PAIRS):
        edge[:, k] = np.linalg.norm(d["x"][:, j, :] - d["x"][:, i, :], axis=1)
    for k, nm in enumerate(PNAMES):
        out["e" + nm] = edge[:, k]
    mean_edge = edge.mean(axis=1)
    out["mean_edge"] = mean_edge
    out["e01_minus_e23"] = edge[:, 0] - edge[:, 5]
    spread = edge.max(axis=1) - edge.min(axis=1)
    out["edge_spread"] = spread
    out["edge_rel_spread"] = spread / mean_edge
    for k, nm in enumerate(PNAMES):
        out["n" + nm] = edge[:, k] / mean_edge
    x = d["x"]
    A = np.linalg.norm(np.cross(x[:, 2] - x[:, 1], x[:, 3] - x[:, 1]), axis=1) / 2.0
    V = np.einsum("ij,ij->i", x[:, 1] - x[:, 0],
                  np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0])) / 6.0
    out["V"] = V
    out["A_base"] = A
    out["H"] = 3.0 * V / A
    out["scale"] = mean_edge / 0.048
    r = H * np.exp(LAM * d["z"])
    out["mean_z"] = d["z"].mean(axis=1)
    out["mean_r_delta"] = (r - H).mean(axis=1)
    for i in range(4):
        out["z%d" % i] = d["z"][:, i]
        out["r%d" % i] = r[:, i]
    com = x.mean(axis=1)
    for a, nm in enumerate(["comx", "comy", "comz"]):
        out[nm] = com[:, a]
    out["com_norm"] = np.linalg.norm(com, axis=1)
    for a, nm in enumerate(["Px", "Py", "Pz"]):
        out[nm] = d["P"][:, a]
    out["P_norm"] = np.linalg.norm(d["P"], axis=1)
    for a, nm in enumerate(["Lx", "Ly", "Lz"]):
        out[nm] = d["L"][:, a]
    out["L_norm"] = np.linalg.norm(d["L"], axis=1)
    out["E_tot"] = d["E"]
    for c in ["W_drive", "D_resp", "D_contact_n", "D_contact_t"]:
        out[c] = cum[c]
    for i in range(4):
        out["W_drive_%d" % i] = cum["W_drive_%d" % i]
        out["D_resp_%d" % i] = cum["D_resp_%d" % i]
    return out

METRICS = None

def main():
    global METRICS
    # 1) state/work tables
    cases = {g: {} for g in (1, 2, 3, 4)}
    long_rows = []
    work_cols = ["W_drive", "D_resp", "D_contact_n", "D_contact_t",
                 "W_drive_0", "W_drive_1", "W_drive_2", "W_drive_3",
                 "D_resp_0", "D_resp_1", "D_resp_2", "D_resp_3"]
    max_ledger_check = {c: 0.0 for c in ["W_drive", "D_resp", "D_contact_n", "D_contact_t"]}
    for g in (1, 2, 3, 4):
        for case in CASES:
            d = load_nominal(g, case)
            sub = load_substeps(g, case)
            cum = cumulative(sub, work_cols, d["t"])
            summ = load_summary(g, case)
            lt = summ["ledger_totals"]
            for c in ["W_drive", "D_resp", "D_contact_n", "D_contact_t"]:
                max_ledger_check[c] = max(max_ledger_check[c], abs(cum[c][-1] - float(lt[c])))
            met = geom_and_state(d, cum)
            if METRICS is None:
                METRICS = list(met.keys())
            cases[g][case] = dict(t=d["t"], met=met)
            for i in range(len(d["t"])):
                row = dict(grid=g, case=case, t=float(d["t"][i]))
                for k in METRICS:
                    row[k] = float(met[k][i])
                long_rows.append(row)
    write_csv("pair_metrics_long.csv", long_rows)
    # verify grid time alignment within a grid
    for g in (1, 2, 3, 4):
        ts = [cases[g][c]["t"] for c in CASES]
        for c in CASES[1:]:
            if len(ts[0]) != len(cases[g][c]["t"]) or \
               np.max(np.abs(ts[0] - cases[g][c]["t"])) > 1e-15:
                raise RuntimeError("time mismatch within grid")

    # 2) contrasts
    contrasts = {
        "drive_same": ("Q4_S1", "Q4_S0"),
        "drive_diff": ("Q4_D1", "Q4_D0"),
        "material_no_drive": ("Q4_D0", "Q4_S0"),
        "interaction": None,
    }
    longc = []
    summary = []
    for g in (1, 2, 3, 4):
        t = cases[g]["Q4_S0"]["t"]
        for cname in contrasts:
            if cname == "interaction":
                vals = {}
                for k in METRICS:
                    dD = cases[g]["Q4_D1"]["met"][k] - cases[g]["Q4_D0"]["met"][k]
                    dS = cases[g]["Q4_S1"]["met"][k] - cases[g]["Q4_S0"]["met"][k]
                    vals[k] = dD - dS
            else:
                a, b = contrasts[cname]
                vals = {k: cases[g][a]["met"][k] - cases[g][b]["met"][k] for k in METRICS}
            for k in METRICS:
                y = vals[k]
                for i in range(len(t)):
                    longc.append(dict(grid=g, contrast=cname, metric=k,
                                      t=float(t[i]), value=float(y[i])))
                # endpoint, trapezoid TW mean, peak
                T = t[-1] - t[0]
                tw = float(np.trapezoid(y, t) / T)
                ip = int(np.argmax(np.abs(y)))
                nsign = 0
                stimes = []
                for i in range(1, len(y)):
                    if abs(y[i]) > 1e-18 and abs(y[i - 1]) > 1e-18 and \
                       (y[i] > 0) != (y[i - 1] > 0):
                        nsign += 1
                        stimes.append("%.9g" % t[i])
                summary.append(dict(grid=g, contrast=cname, metric=k,
                                    endpoint=float(y[-1]), tw_mean=tw,
                                    peak_abs=float(y[ip]), peak_time=float(t[ip]),
                                    n_sign_changes=nsign,
                                    sign_change_times=";".join(stimes)))
    write_csv("contrasts_long.csv", longc)
    write_csv("contrast_summary.csv", summary)

    # 3) common G1-time convergence
    t_g1 = cases[1]["Q4_S0"]["t"]
    conv = []
    conv_sum = []
    lookup = {}
    for g in (1, 2, 3, 4):
        tg = cases[g]["Q4_S0"]["t"]
        idx = []
        for tn in t_g1:
            j = int(np.argmin(np.abs(tg - tn)))
            if abs(tg[j] - tn) > 1e-15:
                raise RuntimeError("G1 common time missing")
            idx.append(j)
        lookup[g] = idx
    # build from summary rows (endpoint etc) but need values at common times
    # map summary by (grid,contrast,metric)
    sadd = {}
    for r in summary:
        sadd[(r["grid"], r["contrast"], r["metric"])] = r
    # value function from longc via cases recompute quickly
    def contrast_series(g, cname, k):
        if cname == "interaction":
            return (cases[g]["Q4_D1"]["met"][k] - cases[g]["Q4_D0"]["met"][k]) - \
                   (cases[g]["Q4_S1"]["met"][k] - cases[g]["Q4_S0"]["met"][k])
        a, b = contrasts[cname]
        return cases[g][a]["met"][k] - cases[g][b]["met"][k]
    for cname in contrasts:
        for k in METRICS:
            series = {}
            for g in (1, 2, 3, 4):
                y = contrast_series(g, cname, k)
                series[g] = y[lookup[g]]
                for i in range(len(t_g1)):
                    conv.append(dict(grid=g, contrast=cname, metric=k,
                                     t=float(t_g1[i]), value=float(series[g][i])))
            d12 = float(np.max(np.abs(series[1] - series[2])))
            d23 = float(np.max(np.abs(series[2] - series[3])))
            d34 = float(np.max(np.abs(series[3] - series[4])))
            ratio = (d34 / d23) if d23 > 0 else float("nan")
            conv_sum.append(dict(contrast=cname, metric=k,
                                 max_abs_d12=d12, max_abs_d23=d23,
                                 max_abs_d34=d34, ratio_d34_d23=ratio,
                                 endpoint_g1=float(series[1][-1]),
                                 endpoint_g2=float(series[2][-1]),
                                 endpoint_g3=float(series[3][-1]),
                                 endpoint_g4=float(series[4][-1])))
    write_csv("convergence_pairs.csv", conv)
    write_csv("convergence_summary.csv", conv_sum)

    # 4) review E000430 check
    expected = {
        1: dict(S_mean=2.2123082139660255, D_mean=2.3921323508111527,
                D_signed=-0.11101020023488672, inter=-0.11101020006026374),
        2: dict(S_mean=2.211892258725129, D_mean=2.3915889182535466,
                D_signed=-0.11426207581098424, inter=-0.1142620757673285),
        3: dict(S_mean=2.211791392415762, D_mean=2.391458076890558,
                D_signed=-0.11558227801288012, inter=-0.1155822839573375),
        4: dict(S_mean=2.21176657689648, D_mean=2.391421343119873,
                D_signed=-0.11592869408195838, inter=-0.11592868032312253),
    }
    checks = []
    max_diff = 0.0
    for g in (1, 2, 3, 4):
        vals = {
            "S_mean": float(contrast_series(g, "drive_same", "mean_edge")[-1] * 1e6),
            "D_mean": float(contrast_series(g, "drive_diff", "mean_edge")[-1] * 1e6),
            "D_signed": float(contrast_series(g, "drive_diff", "e01_minus_e23")[-1] * 1e6),
            "inter": float(contrast_series(g, "interaction", "e01_minus_e23")[-1] * 1e6),
        }
        for k, ev in expected[g].items():
            diff = abs(vals[k] - ev)
            max_diff = max(max_diff, diff)
            checks.append(dict(grid=g, quantity=k, computed_um=vals[k],
                               review_um=ev, abs_diff_um=diff,
                               passed=("True" if diff <= 1e-9 else "False")))
    write_csv("review_e000430_check.csv", checks)
    rep = dict(n_checks=len(checks), max_abs_diff_um=max_diff,
               all_pass=all(c["passed"] == "True" for c in checks),
               max_ledger_abs_gap=max_ledger_check,
               note="ledger columns checked against summary_core ledger_totals")
    json.dump(rep, open(OUT / "review_e000430_check.json", "x"), indent=1)
    print("E000430 check n=%d max_abs_diff_um=%.3e all_pass=%s" %
          (len(checks), max_diff, rep["all_pass"]))

    # 5) key recent results summary and sign/ratio table
    key_metrics = ["mean_edge", "e01_minus_e23", "edge_rel_spread", "V", "H",
                   "mean_z", "mean_r_delta", "W_drive", "D_resp", "D_contact_t"]
    key_rows = []
    for g in (1, 2, 3, 4):
        for cname in ["drive_same", "drive_diff", "material_no_drive", "interaction"]:
            for k in key_metrics:
                r = [x for x in summary if x["grid"] == g and x["contrast"] == cname and x["metric"] == k][0]
                key_rows.append(r)
    write_csv("key_contrasts.csv", key_rows)
    # endpoint sign consistency across grids for drive contrasts
    sign_table = []
    for cname in ["drive_same", "drive_diff", "interaction"]:
        for k in ["mean_edge", "e01_minus_e23", "edge_rel_spread", "V", "H", "mean_z", "W_drive", "D_resp", "D_contact_t"]:
            eps = []
            for g in (1, 2, 3, 4):
                e = [x for x in summary if x["grid"] == g and x["contrast"] == cname and x["metric"] == k][0]["endpoint"]
                eps.append(e)
            signs = [1 if v > 1e-18 else (-1 if v < -1e-18 else 0) for v in eps]
            consistent = (all(s == signs[0] for s in signs) and signs[0] != 0)
            sign_table.append(dict(contrast=cname, metric=k,
                                   endpoint_g1=eps[0], endpoint_g2=eps[1],
                                   endpoint_g3=eps[2], endpoint_g4=eps[3],
                                   sign_g1=signs[0], sign_g2=signs[1],
                                   sign_g3=signs[2], sign_g4=signs[3],
                                   consistent=("True" if consistent else "False")))
    write_csv("sign_consistency.csv", sign_table)
    print("sign table consistent counts", sum(1 for r in sign_table if r["consistent"] == "True"),
          "of", len(sign_table))

    # 6) isolated-particle timescales
    mats = dict(MAT_S=dict(chi=0.8, eta=1.2, kappa=1.0, b=0.5),
                MAT_D=dict(chi=0.5, eta=0.6, kappa=2.0, b=0.5))
    u = 0.15
    times = [0.0, 0.005, 0.02, 0.05, 0.1, 0.2, 0.3, 0.6, 1.2]
    iso_rows = []
    params = {}
    for name, p in mats.items():
        tau = p["eta"] / p["kappa"]
        zss = p["chi"] * u / p["kappa"]
        params[name] = dict(tau=tau, zss=zss,
                           z_5ms=zss * (1 - math.exp(-0.005 / tau)),
                           frac_5ms=1 - math.exp(-0.005 / tau),
                           slope0=p["chi"] * u / p["eta"])
    def zval(name, t):
        return params[name]["zss"] * (1 - math.exp(-t / params[name]["tau"]))
    for t in times:
        iso_rows.append(dict(t=t, z_S=zval("MAT_S", t), z_D=zval("MAT_D", t),
                             z_S_minus_z_D=zval("MAT_S", t) - zval("MAT_D", t),
                             frac_S=1 - math.exp(-t / 1.2),
                             frac_D=1 - math.exp(-t / 0.3)))
    write_csv("isolated_response.csv", iso_rows)
    # crossing root in (1e-6, 10)
    def diff(t):
        return zval("MAT_S", t) - zval("MAT_D", t)
    lo, hi = 1e-6, 2.0
    if diff(lo) * diff(hi) > 0:
        raise RuntimeError("no isolated crossing found in bracket")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if diff(lo) * diff(mid) <= 0:
            hi = mid
        else:
            lo = mid
    t_cross = 0.5 * (lo + hi)
    z_cross = zval("MAT_S", t_cross)
    crossing = dict(params=params, u=u, t_cross=t_cross, z_cross=z_cross,
                    ratio_t_cross_to_tauS=t_cross / params["MAT_S"]["tau"],
                    ratio_5ms_to_tauS=0.005 / params["MAT_S"]["tau"],
                    ratio_5ms_to_tauD=0.005 / params["MAT_D"]["tau"],
                    note="at short time D rises faster; crossing reverses ordering")
    json.dump(crossing, open(OUT / "isolated_crossing.json", "x"), indent=1)
    lines = []
    lines.append("# T011 a001 duration analysis (isolated particle, formal material law)\n")
    lines.append("Formal law: v_h eta_i dz_i/dt = v_h chi_i gamma_i u - v_h kappa_i z_i (no pair terms),")
    lines.append("so z_iso(t) = (chi_i gamma_i u / kappa_i)(1 - exp(-kappa_i t / eta_i)),")
    lines.append("tau_i = eta_i / kappa_i, steady value z_ss = chi_i gamma_i u / kappa_i.\n")
    for name in ["MAT_S", "MAT_D"]:
        p = params[name]
        lines.append("%s: eta=%.1f s, kappa=%.1f 1/s -> tau=%.3f s; u=0.15, gamma=1 -> z_ss=%.6f; "
                     "initial slope dz/dt(0)=%.4f 1/s; at 5 ms z=%.9e s (fraction %.6f of steady); "
                     "5 ms is %.5f of tau." %
                     (name, mats[name]["eta"], mats[name]["kappa"], p["tau"], p["zss"],
                      p["slope0"], p["z_5ms"], p["frac_5ms"], 0.005 / p["tau"]))
    lines.append("")
    lines.append("Short-time slope is larger for MAT_D (0.125 /s) than MAT_S (0.100 /s); long-time"
                 " steady value is larger for MAT_S (0.12 vs 0.0375). Exact crossing at t=%.9f s"
                 " (z=%.9f). A 5 ms window sees only %.4f percent of tau_S and %.4f percent of tau_D,"
                 " so 5 ms cannot establish long-time order, recovery or periodic steady state."
                 % (t_cross, z_cross, 100 * 0.005 / 1.2, 100 * 0.005 / 0.3))
    lines.append("")
    lines.append("Consequences for T011 design (recorded before any new coupled run): use staged"
                 " horizons; 5 ms is a contact-transient window; 0.3-0.6 s samples about 0.25-0.5 tau_S"
                 " and 1-2 tau_D; 1.2 s samples 1 tau_S; no claim of steady state before several tau.")
    (ATT / "duration_notes.md").write_text("\n".join(lines) + "\n", encoding="ascii")

    summary_json = dict(
        grid_samples={str(g): int(len(cases[g]["Q4_S0"]["t"])) for g in (1, 2, 3, 4)},
        metrics=METRICS, n_metrics=len(METRICS),
        rows_pair_metrics=len(long_rows), rows_contrasts=len(longc),
        review_check=rep,
        isolated=dict(t_cross=t_cross, z_cross=z_cross,
                      params=params),
        sign_table_consistent=int(sum(1 for r in sign_table if r["consistent"] == "True")),
        sign_table_rows=len(sign_table),
    )
    json.dump(summary_json, open(OUT / "summary_a001.json", "x"), indent=1)
    print("A001_DONE grid_samples", summary_json["grid_samples"],
          "metrics", len(METRICS), "rows_contrasts", len(longc),
          "t_cross_s", t_cross)

if __name__ == "__main__":
    main()
