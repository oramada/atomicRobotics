"""T009 Part 1 analysis: reproduce T008 g3/g4, compute adjacent-grid convergence
for exp5_friction_spin on grids 1..7, and apply preregistered acceptance rule.

Reads T008 a005/a008 raw files read-only; writes only under this attempt's data/.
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
T008 = REPO / "runs" / "T008"
A005_RUNS = T008 / "a005" / "data" / "runs"
A008 = T008 / "a008" / "data"

sys.path.insert(0, str(ROOT / "src"))
from common_t008 import write_csv_x, write_json_x  # noqa: E402

FIELDS = ("x", "v", "w", "z")


def sha256_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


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


def align(coarse, fine, tol=1e-11):
    """Return indices (ic, ifn) for common times; fine index by nearest matching time."""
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
    return np.array(ic, dtype=int), np.array(ifn, dtype=int)


def field_metrics(A, B, ia, ib, f):
    t = A["t"][ia]
    D = A[f][ia] - B[f][ib]
    nt = len(t)
    if f == "z":
        comp = D.reshape(nt, 3)
        spatial = np.mean(comp * comp, axis=1)
        absd = np.abs(comp)
        flat_i = int(np.argmax(absd))
        ti, pi = np.unravel_index(flat_i, absd.shape)
        ci = "scalar"
        norms = absd
    else:
        comp = D.reshape(nt, 3, 3)
        spatial = np.mean(comp * comp, axis=(1, 2))
        absd = np.abs(comp)
        flat_i = int(np.argmax(absd))
        ti, pi, ci_i = np.unravel_index(flat_i, absd.shape)
        ci = "xyz"[int(ci_i)]
        norms = np.sqrt(np.sum(comp * comp, axis=2))
    rms = float(np.sqrt(np.mean(comp * comp)))
    if nt >= 2 and t[-1] > t[0]:
        wts = np.ones(nt)
        wts[0] = 0.5
        wts[-1] = 0.5
        tw = float(np.sum(wts * spatial) / np.sum(wts))
    else:
        tw = float(spatial[0])
    vi = int(np.argmax(norms))
    vti, vpi = np.unravel_index(vi, norms.shape)
    return dict(n_times=int(nt), rms=rms, rms_tw=float(np.sqrt(max(0.0, tw))),
                max_abs=float(absd[ti, pi] if f == "z" else absd[ti, pi, int(ci_i)]),
                max_abs_t=float(t[ti]), max_abs_particle=int(pi), max_abs_component=ci,
                max_vec=float(norms[vti, vpi]), max_vec_t=float(t[vti]),
                max_vec_particle=int(vpi))


def build_table(series, pairs, mode, g1_times):
    rows = []
    for (ga, gb) in pairs:
        A = series[ga]
        B = series[gb]
        if mode == "historical":
            mask = np.array([np.any(np.abs(g1_times - tt) <= 1e-12) for tt in A["t"]])
            sub = dict(t=A["t"][mask], x=A["x"][mask], v=A["v"][mask],
                       w=A["w"][mask], z=A["z"][mask], n=int(mask.sum()))
            ia, ib = align(sub, B)
            Ause = sub
        else:
            ia, ib = align(A, B)
            Ause = A
        if len(ia) == 0:
            raise RuntimeError("no common times for pair %d%d" % (ga, gb))
        for f in FIELDS:
            m = field_metrics(Ause, B, ia, ib, f)
            row = dict(pair="%d%d" % (ga, gb), g_coarse=ga, g_fine=gb, field=f,
                       n_times=m["n_times"], rms=m["rms"], rms_tw=m["rms_tw"],
                       max_abs=m["max_abs"], max_abs_t=m["max_abs_t"],
                       max_abs_particle=m["max_abs_particle"],
                       max_abs_component=m["max_abs_component"],
                       max_vec=m["max_vec"], max_vec_t=m["max_vec_t"],
                       max_vec_particle=m["max_vec_particle"],
                       ratio_vs_prev="", order_vs_prev="")
            rows.append(row)
    prev = {}
    for pair in ["%d%d" % (a, b) for a, b in pairs]:
        for f in FIELDS:
            row = [r for r in rows if r["pair"] == pair and r["field"] == f][0]
            if f in prev and prev[f] > 0.0:
                ratio = row["rms"] / prev[f]
                row["ratio_vs_prev"] = ratio
                if ratio > 0.0:
                    row["order_vs_prev"] = math.log2(1.0 / ratio)
            prev[f] = row["rms"]
    return rows


def series_diff_rows(series, pairs):
    rows = []
    for (ga, gb) in pairs:
        A = series[ga]
        B = series[gb]
        ia, ib = align(A, B)
        for f in FIELDS:
            D = A[f][ia] - B[f][ib]
            for k in range(len(ia)):
                if f == "z":
                    d = D[k].reshape(3)
                    norms = np.abs(d)
                    rms = float(np.sqrt(np.mean(d * d)))
                    max_abs = float(np.max(norms))
                else:
                    d = D[k].reshape(3, 3)
                    norms = np.sqrt(np.sum(d * d, axis=1))
                    rms = float(np.sqrt(np.mean(d * d)))
                    max_abs = float(np.max(np.abs(d)))
                pi = int(np.argmax(norms))
                rows.append(dict(pair="%d%d" % (ga, gb), field=f, t=float(A["t"][ia[k]]),
                                 rms_spatial=rms, max_abs=max_abs,
                                 max_vec=float(norms[pi]), max_vec_particle=pi))
    return rows


def check_numeric(run_id, grid, params, gates_rn):
    runs = ROOT / "data" / "runs"
    summ = json.loads((runs / ("%s_summary_core.json" % run_id)).read_text(encoding="ascii"))
    subs = read_csv(runs / ("%s_substeps.csv" % run_id))
    p = params["physics"]
    h = p["h"]
    rho = p["rho"]
    vol = 4.0 * math.pi * h ** 3 / 3.0
    m = rho * vol
    I = 0.4 * m * h * h
    st0 = params["case"]["initial_state"]
    x0 = np.array(st0["x"], float)
    v0 = np.array(st0["v"], float)
    w0 = np.array(st0["w"], float)
    P0 = np.array(summ["P_init"], float)
    L0 = np.array(summ["L_init"], float)
    v_char = max(float(np.linalg.norm(v0[i])) for i in range(3))
    Pscale = max(float(np.linalg.norm(P0)), m * sum(float(np.linalg.norm(v0[i])) for i in range(3)),
                 m * 0.01)
    cm = np.mean(x0, axis=0)
    Lorb = sum(m * float(np.linalg.norm(x0[i] - cm)) * float(np.linalg.norm(v0[i]))
               + I * float(np.linalg.norm(w0[i])) for i in range(3))
    Lscale = max(float(np.linalg.norm(L0)), Lorb, m * h * max(v_char, 0.01), I)
    max_norm_e = 0.0
    max_net_f = 0.0
    max_net_t = 0.0
    max_pair = 0.0
    max_newton = 0.0
    max_pproj = 0.0
    max_an_om = 0.0
    max_an_la = 0.0
    min_dresp = float("inf")
    min_dcn = float("inf")
    min_dct = float("inf")
    for r in subs:
        ws = float(r["work_scale"])
        rd = float(r["R_disc"])
        de = float(r["delta_E"])
        led = (float(r["W_drive"]) - float(r["D_resp"]) - float(r["D_contact_n"])
               - float(r["D_contact_t"]))
        val = max(abs(rd), abs(de - led)) / (1.0 + ws)
        max_norm_e = max(max_norm_e, val)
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
        for pid in ("01", "02", "12"):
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
        newton_manuscript_1e_8=(max_newton <= float(gates_rn["manuscript_newton_resid_max"])),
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
    metrics = dict(
        max_newton_scaled_resid=max_newton, max_per_step_norm_energy=max_norm_e,
        cumulative_norm_energy=cum_e, max_pair_resid=max_pair,
        max_net_force_norm=max_net_f, max_net_torque_norm=max_net_t,
        max_abs_P_proj=max_pproj, P_rel=P_rel, L_rel=L_rel,
        max_k_omega=max(float(summ["max_k_omega"]), float(summ["max_k_omega_post"]),
                        max_an_om),
        max_k_lambda=max(float(summ["max_k_lambda"]), float(summ["max_k_lambda_post"]),
                         max_an_la),
        max_pred_rel_motion=float(summ["max_pred_rel_motion"]),
        max_actual_rel_motion=float(summ["max_actual_rel_motion"]),
        min_D_resp_step=min_dresp, min_D_cn_pair=min_dcn, min_D_ct_pair=min_dct,
        lim_omega=lim_om, lim_lambda=lim_la, lim_rel_motion=lim_rel,
        z_abs_max=float(summ["z_abs_max"]), min_d_nodes=float(summ["min_d_nodes"]),
        wall_time_s=float(summ["wall_time_s"]))
    failed = [k for k, v in checks.items() if not v]
    return dict(run_id=run_id, grid=grid, status=summ["status"],
                run_numeric_pass=(len(failed) == 0), failed_checks=";".join(failed),
                checks=checks, metrics=metrics, summary=summ)


def path_lim(grid, params, key):
    for g in params["grids"]:
        if int(g["grid"]) == int(grid):
            return g[key]
    raise KeyError(grid)


def main():
    params = json.loads((ROOT / "params" / "p1_params.json").read_text(encoding="ascii"))
    gates_path = T008 / "a005" / "params" / "gates_layer2.json"
    gates = json.loads(gates_path.read_text(encoding="ascii"))
    gates_rn = gates["run_numeric"]
    gates_sha = sha256_file(gates_path)

    series = {}
    series[1] = load_nominal(A005_RUNS / "exp5_friction_spin_g1_nominal_states.csv")
    series[2] = load_nominal(A005_RUNS / "exp5_friction_spin_g2_nominal_states.csv")
    series[3] = load_nominal(ROOT / "data" / "runs" / "p1_exp5_g3_nominal_states.csv")
    for g in (4, 5, 6, 7):
        series[g] = load_nominal(ROOT / "data" / "runs" / ("p1_exp5_g%d_nominal_states.csv" % g))
    g1_times = series[1]["t"].copy()
    pairs = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7)]

    # reproduction of T008 g3 and g4
    repro_rows = []
    repro_ok = True
    for g, label, path in (
            (3, "T008 a005 g3", A005_RUNS / "exp5_friction_spin_g3_nominal_states.csv"),
            (4, "T008 a008 diag g4",
             A008 / "diag_root" / "data" / "runs" / "diag_exp5_g4_nominal_states.csv")):
        ref = load_nominal(path)
        ours = series[g]
        same_n = (ref["n"] == ours["n"])
        diffs = {}
        if same_n:
            for f in FIELDS:
                diffs[f] = float(np.max(np.abs(ref[f] - ours[f])))
        else:
            for f in FIELDS:
                diffs[f] = float("inf")
        ref_sum = json.loads(Path(str(path).replace("_nominal_states.csv",
                                                   "_summary_core.json")).read_text(
            encoding="ascii"))
        our_sum = json.loads((ROOT / "data" / "runs" / (
            "p1_exp5_g%d_summary_core.json" % g)).read_text(encoding="ascii"))
        count_ok = (ref_sum["n_substeps"] == our_sum["n_substeps"]
                    and ref_sum["n_splits"] == our_sum["n_splits"]
                    and ref_sum["event_counts"] == our_sum["event_counts"])
        state_ok = all(v <= 1e-12 for v in diffs.values())
        ok = same_n and count_ok and state_ok
        repro_ok = repro_ok and ok
        repro_rows.append(dict(grid=g, label=label, same_n=same_n, state_ok=state_ok,
                               count_ok=count_ok, pass_=ok,
                               max_dx=diffs["x"], max_dv=diffs["v"], max_dw=diffs["w"],
                               max_dz=diffs["z"],
                               ref_substeps=ref_sum["n_substeps"],
                               our_substeps=our_sum["n_substeps"],
                               ref_splits=ref_sum["n_splits"],
                               our_splits=our_sum["n_splits"],
                               ref_contact_exits=ref_sum["event_counts"]["contact_exits"],
                               our_contact_exits=our_sum["event_counts"]["contact_exits"]))
    write_csv_x("data/reproduction_check.csv",
                ["grid", "label", "same_n", "state_ok", "count_ok", "pass_",
                 "max_dx", "max_dv", "max_dw", "max_dz", "ref_substeps", "our_substeps",
                 "ref_splits", "our_splits", "ref_contact_exits", "our_contact_exits"],
                repro_rows)

    hist = build_table(series, pairs, "historical", g1_times)
    dense = build_table(series, pairs, "dense", g1_times)
    base_cols = ["pair", "g_coarse", "g_fine", "field", "n_times", "rms", "rms_tw",
                 "max_abs", "max_abs_t", "max_abs_particle", "max_abs_component",
                 "max_vec", "max_vec_t", "max_vec_particle", "ratio_vs_prev",
                 "order_vs_prev"]
    write_csv_x("data/convergence_historical.csv", base_cols, hist)
    write_csv_x("data/convergence_dense.csv", base_cols, dense)
    write_csv_x("data/series_diffs.csv",
                ["pair", "field", "t", "rms_spatial", "max_abs", "max_vec",
                 "max_vec_particle"], series_diff_rows(series, pairs))

    # reproduction of T008 D12/D23 historical values
    t8conv = [r for r in read_csv(A008 / "convergence.csv")
              if r["case_id"] == "exp5_friction_spin"][0]
    d12_ok = True
    d12_rows = []
    for f in FIELDS:
        for pair, key in (("12", "D12_" + f), ("23", "D23_" + f)):
            ours = [r for r in hist if r["pair"] == pair and r["field"] == f][0]
            ref = float(t8conv[key])
            absd = abs(ours["rms"] - ref)
            rel = absd / max(1e-300, abs(ref))
            ok = absd <= 1e-15 + 1e-12 * abs(ref)
            d12_ok = d12_ok and ok
            d12_rows.append(dict(pair=pair, field=f, ours_rms=ours["rms"], ref_rms=ref,
                                 abs_diff=absd, rel_diff=rel, pass_=ok))
    write_csv_x("data/historical_d12_d23_reproduction.csv",
                ["pair", "field", "ours_rms", "ref_rms", "abs_diff", "rel_diff", "pass_"],
                d12_rows)

    run_rows = []
    all_completed = True
    all_numeric = True
    for grid in params["grids"]:
        g = int(grid["grid"])
        run_id = "p1_exp5_g%d" % g
        res = check_numeric(run_id, g, params, gates_rn)
        all_completed = all_completed and (res["status"] == "COMPLETED")
        all_numeric = all_numeric and res["run_numeric_pass"]
        m = dict(res["metrics"])
        m["run_id"] = run_id
        m["grid"] = g
        m["status"] = res["status"]
        m["run_numeric_pass"] = res["run_numeric_pass"]
        m["failed_checks"] = res["failed_checks"]
        run_rows.append(m)
    run_cols = ["run_id", "grid", "status", "run_numeric_pass", "failed_checks",
                "max_newton_scaled_resid", "max_per_step_norm_energy",
                "cumulative_norm_energy", "max_pair_resid", "max_net_force_norm",
                "max_net_torque_norm", "max_abs_P_proj", "P_rel", "L_rel",
                "max_k_omega", "max_k_lambda", "max_pred_rel_motion",
                "max_actual_rel_motion", "lim_omega", "lim_lambda", "lim_rel_motion",
                "min_D_resp_step", "min_D_cn_pair", "min_D_ct_pair", "z_abs_max",
                "min_d_nodes", "wall_time_s"]
    write_csv_x("data/run_checks_p1.csv", run_cols, run_rows)

    # preregistered acceptance
    tol = params["tolerances"]
    floors = params["floors"]
    decisions = {}
    for table_name, table in (("historical", hist), ("dense", dense)):
        for f in FIELDS:
            def get(pair):
                return [r for r in table if r["pair"] == pair and r["field"] == f][0]["rms"]
            d45, d56, d67 = get("45"), get("56"), get("67")
            ok_tol = (d56 <= tol[f]) and (d67 <= tol[f])
            ok_trend = ((d56 < d45) or (d45 <= floors[f])) and \
                       ((d67 < d56) or (d56 <= floors[f]))
            decisions["%s_%s" % (table_name, f)] = bool(ok_tol and ok_trend)
            decisions["%s_%s_d45" % (table_name, f)] = d45
            decisions["%s_%s_d56" % (table_name, f)] = d56
            decisions["%s_%s_d67" % (table_name, f)] = d67
    conv_all = all(decisions["%s_%s" % (tn, f)] for tn in ("historical", "dense")
                   for f in FIELDS)
    ref_accepted = bool(repro_ok and d12_ok and all_completed and all_numeric
                        and conv_all)
    failed_fields = ["%s_%s" % (tn, f) for tn in ("historical", "dense") for f in FIELDS
                     if not decisions["%s_%s" % (tn, f)]]
    summary = dict(
        task="T009", attempt="a002", part="Part1",
        gates_file_sha256=gates_sha,
        reproduction_pass=bool(repro_ok), reproduction_rows=repro_rows,
        d12_d23_historical_reproduction_pass=bool(d12_ok),
        all_runs_completed=bool(all_completed), all_runs_numeric_pass=bool(all_numeric),
        convergence_all_fields_both_tables=bool(conv_all),
        convergence_failed_fields=failed_fields,
        provisional_reference_accepted=bool(ref_accepted),
        provisional_reference_grid=(7 if ref_accepted else None),
        provisional_reference_k=(params["grids"][4]["k_max"] if ref_accepted else None),
        tolerances=tol, floors=floors,
        decisions=decisions,
        run_checks=run_rows,
        files=dict(historical="data/convergence_historical.csv",
                   dense="data/convergence_dense.csv",
                   series="data/series_diffs.csv",
                   runs="data/run_checks_p1.csv",
                   reproduction="data/reproduction_check.csv",
                   d12_d23="data/historical_d12_d23_reproduction.csv"))
    write_json_x("data/p1_summary.json", summary)
    print("REPRODUCTION_OK", repro_ok, "D12D23_REPRO_OK", d12_ok)
    print("ALL_COMPLETED", all_completed, "ALL_NUMERIC", all_numeric)
    print("CONVERGENCE_ALL", conv_all, "FAILED_FIELDS", failed_fields)
    print("PROVISIONAL_REFERENCE_ACCEPTED", ref_accepted,
          "GRID", summary["provisional_reference_grid"])
    for r in run_rows:
        print("RUN", r["run_id"], r["status"], "numeric", r["run_numeric_pass"],
              "wall", r["wall_time_s"])
    print("P1_ANALYSIS_DONE", flush=True)
    return 0 if ref_accepted else 1


if __name__ == "__main__":
    raise SystemExit(main())
