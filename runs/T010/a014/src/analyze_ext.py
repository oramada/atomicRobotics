"""T010 a014 extension analysis: supplementary G3-G4 convergence (A5'),
Q4F non-contacting control gates (A7), Q5 per-pair torque/dissipation tables,
geometry time series for all main cases at G1-G4, cost table, merged status.
Read-only on sealed a011 and a014 runs and on a013 gate table.
"""
import sys
sys.dont_write_bytecode = True

import csv
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
A011 = ROOT.parent / "a011" / "data"
A013 = ROOT.parent / "a013" / "data"
sys.path.insert(0, str(ROOT / "src"))
from common_t008 import write_csv_x, write_json_x  # noqa: E402
import tw_rms  # noqa: E402
import physicsN as pn  # noqa: E402

TOL = dict(x=1e-5, v=1e-3, w=1e-2, z=1e-5)
MAIN = ["Q1", "Q2", "Q3", "Q4_S0", "Q4_S1", "Q4_D0", "Q4_D1", "Q5"]
FCASES = ["Q4_S0F", "Q4_S1F", "Q4_D0F", "Q4_D1F"]
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def load_nominal(data_dir, run_id, N=4):
    path = data_dir / "runs" / (run_id + "_nominal_states.csv")
    rows = list(csv.DictReader(open(path, "r", encoding="ascii", newline="")))
    out = dict(t=np.array([float(r["t"]) for r in rows]),
               E=np.array([float(r["E_tot"]) for r in rows]))
    for nm in ("x", "v", "w"):
        out[nm] = np.array([[[float(r["%s%d_%d" % (nm, i, k)]) for k in range(3)]
                             for i in range(N)] for r in rows])
    out["z"] = np.array([[float(r["z%d" % i]) for i in range(N)] for r in rows])
    return out


def load_summary(data_dir, run_id):
    return json.loads((data_dir / "runs" / (run_id + "_summary_core.json"))
                      .read_text(encoding="ascii"))


def z_iso(t, c_row, gamma, u, z0=0.0):
    chi, eta, kappa = float(c_row[1]), float(c_row[2]), float(c_row[3])
    z_eq = chi * gamma * u / kappa
    return z_eq + (z0 - z_eq) * math.exp(-kappa * t / eta)


def gate(g, case, grid, q, val, lim, status, note=""):
    return dict(gate=g, case=case, grid=grid, quantity=q, value=float(val),
                limit=float(lim) if lim is not None else "", status=status, note=note)


def main():
    P = json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))
    X = json.loads((ROOT / "params" / "params_ext.json").read_text(encoding="ascii"))
    p = P["physics"]
    m = pn.particle_mass(p)
    I = pn.particle_inertia(p)
    vol = pn.particle_vol(p)
    rows_g = []

    # ---- A5' G3-G4
    for case in MAIN:
        da = load_nominal(A011, "l2_%s_g3" % case)
        db = load_nominal(ROOT / "data", "l2x_%s_g4" % case)
        step = 2
        ia = np.arange(len(da["t"]))
        ib = ia * step
        if np.max(np.abs(da["t"] - db["t"][ib])) > 1e-15:
            raise RuntimeError("G3-G4 node mismatch " + case)
        for f in ("x", "v", "w", "z"):
            D = (da[f] - db[f][ib]).reshape(len(ia), -1)
            full = tw_rms.plain_rms(D)
            twf = tw_rms.tw_rms_trap(da["t"], D)
            mask = da["t"] <= 3.125e-4 + 1e-15
            early = tw_rms.plain_rms(D[mask])
            ok = bool(full <= TOL[f] and early <= TOL[f])
            rows_g.append(dict(case=case, pair="G3-G4", field=f, full_plain=full,
                               full_tw=twf, early_plain=early, tol=TOL[f],
                               passed=ok,
                               status="SUFFICIENT" if ok else "INSUFFICIENT"))
    write_csv_x("data/a5_g3g4.csv", list(rows_g[0].keys()), rows_g)
    n_g34 = sum(1 for r in rows_g if r["passed"])
    print("A5_G3G4 rows", len(rows_g), "pass", n_g34)

    # ---- A7 Q4F
    g7 = []
    fin = []
    for case in FCASES:
        cs = X["casesF"][case]
        c = np.asarray(cs["c"], float).reshape(4, 4)
        u = float(cs["u_spec"]["value"])
        x0 = np.asarray(cs["initial_state"]["x"], float)
        for gn in (1, 2, 3):
            run = "l2x_%s_g%d" % (case, gn)
            d = load_nominal(ROOT / "data", run)
            s = load_summary(ROOT / "data", run)
            x, v, w, z = d["x"], d["v"], d["w"], d["z"]
            nt = len(d["t"])
            qmin = 1e9
            for ti in range(nt):
                r = p["h"] * np.exp(p["lambda"] * z[ti])
                for (i, j) in PAIRS:
                    qq = float(np.linalg.norm(x[ti, j] - x[ti, i]) / (r[i] + r[j]))
                    qmin = min(qmin, qq)
            disp = float(np.max(np.linalg.norm(x - x0, axis=2)))
            wmax = float(np.max(np.abs(w)))
            zsp = float(np.max(z.max(axis=1) - z.min(axis=1)))
            zmax = float(np.max(np.abs(z)))
            lt = s["ledger_totals"]
            W = float(lt["W_drive"])
            g7.append(gate("A7", case, gn, "q_min", qmin, 1.2,
                           "PASS" if qmin > 1.2 else "FAIL"))
            g7.append(gate("A7", case, gn, "max_displacement", disp, 1e-12,
                           "PASS" if disp <= 1e-12 else "FAIL"))
            g7.append(gate("A7", case, gn, "max_abs_w", wmax, 1e-12,
                           "PASS" if wmax <= 1e-12 else "FAIL"))
            if case in ("Q4_S0F", "Q4_D0F"):
                g7.append(gate("A7", case, gn, "max_abs_z", zmax, 1e-12,
                               "PASS" if zmax <= 1e-12 else "FAIL"))
                g7.append(gate("A7", case, gn, "W_drive_zero", W, 0.0,
                               "PASS" if W == 0.0 else "FAIL"))
            elif case == "Q4_S1F":
                g7.append(gate("A7", case, gn, "z_spread", zsp, 1e-12,
                               "PASS" if zsp <= 1e-12 else "FAIL"))
                g7.append(gate("A7", case, gn, "W_drive_positive", W, 0.0,
                               "PASS" if W > 0 else "FAIL"))
                wd = np.asarray(s["per_particle_work"]["W_drive_total"], float)
                rw = float((wd.max() - wd.min()) / max(abs(wd).max(), 1e-300))
                g7.append(gate("A7", case, gn, "drive_work_spread_rel", rw, 1e-10,
                               "PASS" if rw <= 1e-10 else "FAIL"))
                zr = abs(float(z[-1, 0]) - z_iso(float(d["t"][-1]), c[0], 1.0, u)) \
                    / abs(z_iso(float(d["t"][-1]), c[0], 1.0, u))
                g7.append(gate("A7", case, gn, "z_final_vs_iso_rel", zr, 1e-5,
                               "PASS" if zr <= 1e-5 else "FAIL"))
            elif case == "Q4_D1F":
                spS = float(np.max(z[:, [0, 1]].max(axis=1) - z[:, [0, 1]].min(axis=1)))
                spD = float(np.max(z[:, [2, 3]].max(axis=1) - z[:, [2, 3]].min(axis=1)))
                zS = float(z[-1, [0, 1]].mean())
                zD = float(z[-1, [2, 3]].mean())
                rS = float(p["h"] * math.exp(p["lambda"] * z[-1, 0]))
                rD = float(p["h"] * math.exp(p["lambda"] * z[-1, 2]))
                g7.append(gate("A7", case, gn, "z_spread_group_S", spS, 1e-12,
                               "PASS" if spS <= 1e-12 else "FAIL"))
                g7.append(gate("A7", case, gn, "z_spread_group_D", spD, 1e-12,
                               "PASS" if spD <= 1e-12 else "FAIL"))
                g7.append(gate("A7", case, gn, "zS_minus_zD", zS - zD, 1e-6,
                               "PASS" if zS - zD > 1e-6 else "FAIL"))
                g7.append(gate("A7", case, gn, "rS_minus_rD", rS - rD, 0.0,
                               "PASS" if rS > rD else "FAIL"))
                g7.append(gate("A7", case, gn, "W_drive_positive", W, 0.0,
                               "PASS" if W > 0 else "FAIL"))
                zrS = abs(float(z[-1, 0]) - z_iso(float(d["t"][-1]), c[0], 1.0, u)) \
                    / abs(z_iso(float(d["t"][-1]), c[0], 1.0, u))
                zrD = abs(float(z[-1, 2]) - z_iso(float(d["t"][-1]), c[2], 1.0, u)) \
                    / abs(z_iso(float(d["t"][-1]), c[2], 1.0, u))
                g7.append(gate("A7", case, gn, "z_S_vs_iso_rel", zrS, 1e-5,
                               "PASS" if zrS <= 1e-5 else "FAIL"))
                g7.append(gate("A7", case, gn, "z_D_vs_iso_rel", zrD, 1e-5,
                               "PASS" if zrD <= 1e-5 else "FAIL"))
            edges = [float(np.linalg.norm(x[-1, j] - x[-1, i])) for (i, j) in PAIRS]
            r = p["h"] * np.exp(p["lambda"] * z[-1])
            fin.append(dict(case=case, grid=gn, t_final=float(d["t"][-1]),
                            q_min=qmin, max_disp=disp,
                            e01=edges[0], e02=edges[1], e03=edges[2],
                            e12=edges[3], e13=edges[4], e23=edges[5],
                            z0=float(z[-1, 0]), z1=float(z[-1, 1]),
                            z2=float(z[-1, 2]), z3=float(z[-1, 3]),
                            r0=float(r[0]), r1=float(r[1]), r2=float(r[2]),
                            r3=float(r[3]), W_drive=W,
                            dE=float(s["delta_E_endpoints"])))
    write_csv_x("data/a7_q4f.csv", list(g7[0].keys()), g7)
    write_csv_x("data/q4f_final.csv", list(fin[0].keys()), fin)
    n7 = sum(1 for r in g7 if r["status"] == "PASS")
    print("A7 rows", len(g7), "pass", n7,
          "fail", [r for r in g7 if r["status"] != "PASS"][:4])
    print("Q4F qmin range", min(r["q_min"] for r in fin), max(r["q_min"] for r in fin))
    print("Q4F z finals g3", [ (r["case"], round(r["z0"], 8), round(r["z2"], 8))
                              for r in fin if r["grid"] == 3])

    # ---- Q5 per-pair torque table and totals
    q5rows = []
    q5tot = []
    for gn in (1, 2, 3):
        run = "l2_Q5_g%d" % gn
        d = load_nominal(A011, run)
        s = load_summary(A011, run)
        c = np.asarray(P["cases"]["Q5"]["c"], float).reshape(4, 4)
        for ti in range(len(d["t"])):
            x, v, w, z = d["x"][ti], d["v"][ti], d["w"][ti], d["z"][ti]
            for (i, j) in PAIRS:
                sc = pn.stage_contact_pair(x[i], x[j], float(z[i]), float(z[j]),
                                           v[i], v[j], w[i], w[j], p, True)
                q5rows.append(dict(grid=gn, t=float(d["t"][ti]),
                                   pair="%d%d" % (i, j), q=float(sc["q"]),
                                   d=float(sc["d"]), wt_norm=float(sc["wt_norm"]),
                                   wn=float(sc["wn"]),
                                   contact=("True" if sc["q"] < 1.0 else "False"),
                                   D_cn_pow=float(sc["dc_n_pow"]),
                                   D_ct_pow=float(sc["dc_t_pow"]),
                                   tau_i_norm=float(np.linalg.norm(sc["tau_i"])),
                                   tau_j_norm=float(np.linalg.norm(sc["tau_j"]))))
        pt = s["pair_totals"]
        for (i, j) in PAIRS:
            pid = "%d%d" % (i, j)
            q5tot.append(dict(grid=gn, pair=pid, D_cn=float(pt[pid]["D_cn"]),
                              D_ct=float(pt[pid]["D_ct"]),
                              contact_steps=int(pt[pid]["contact_steps"]),
                              friction_steps=int(pt[pid]["friction_steps"]),
                              max_wt_slip=float(pt[pid]["max_wt_slip"]),
                              min_q=float(pt[pid]["min_q"]),
                              max_q=float(pt[pid]["max_q"])))
    write_csv_x("data/q5_pairs.csv", list(q5rows[0].keys()), q5rows)
    write_csv_x("data/q5_pair_totals.csv", list(q5tot[0].keys()), q5tot)
    print("Q5 pairs rows", len(q5rows), "totals", len(q5tot))

    # ---- geometry time series, G1-G4
    geom_files = []
    for case in MAIN:
        for gn in (1, 2, 3, 4):
            if gn < 4:
                dd = A011
                run = "l2_%s_g%d" % (case, gn)
            else:
                dd = ROOT / "data"
                run = "l2x_%s_g4" % case
            d = load_nominal(dd, run)
            c = np.asarray(P["cases"][case]["c"], float).reshape(4, 4)
            rows = []
            for ti in range(len(d["t"])):
                x, v, w, z = d["x"][ti], d["v"][ti], d["w"][ti], d["z"][ti]
                e = [float(np.linalg.norm(x[j] - x[i])) for (i, j) in PAIRS]
                A = float(np.linalg.norm(np.cross(x[2] - x[1], x[3] - x[1])) / 2.0)
                Vs = float(np.dot(x[1] - x[0], np.cross(x[2] - x[0], x[3] - x[0])) / 6.0)
                H = 3.0 * Vs / A if A > 0 else 0.0
                U = vol * float(np.sum(c[:, 3] * z * z / 2.0))
                for (i, j) in PAIRS:
                    U += pn.pair_potential(e[PAIRS.index((i, j))], float(z[i]),
                                           float(z[j]), float(c[i, 0]),
                                           float(c[j, 0]), p)
                K = 0.5 * m * float(np.sum(v * v)) + 0.5 * I * float(np.sum(w * w))
                r = p["h"] * np.exp(p["lambda"] * z)
                com = x.mean(axis=0)
                row = dict(t=float(d["t"][ti]), e01=e[0], e02=e[1], e03=e[2],
                           e12=e[3], e13=e[4], e23=e[5], V=Vs, A_base=A, H=H,
                           comx=float(com[0]), comy=float(com[1]), comz=float(com[2]),
                           r0=float(r[0]), r1=float(r[1]), r2=float(r[2]), r3=float(r[3]),
                           z0=float(z[0]), z1=float(z[1]), z2=float(z[2]), z3=float(z[3]),
                           U=float(U), K=float(K), E=float(d["E"][ti]))
                rows.append(row)
            fn = "data/geom_%s_g%d.csv" % (case, gn)
            write_csv_x(fn, list(rows[0].keys()), rows)
            geom_files.append(fn)
    print("GEOM files", len(geom_files))

    # ---- cost table
    cost = []
    for run, N, ddir in (("l2_COST_N2_g2", 2, A011), ("l2_COST_N3_g2", 3, A011),
                         ("l2_Q1_g2", 4, A011)):
        s = load_summary(ddir, run)
        st = s["stats"]
        dim = 7 * N
        npairs = N * (N - 1) // 2
        n_iter = int(st["n_newton_iters_all_calls"])
        n_solve = int(st["n_solve_calls"])
        res_lb = n_solve + (dim + 1) * n_iter  # each Newton iter: dim FD columns + 1 line-search trial (first trial only)
        jac_cols = dim * n_iter
        cost.append(dict(N=N, run=run, dim=dim, pairs=npairs,
                         substeps=int(s["n_substeps"]), splits=int(s["n_splits"]),
                         solve_calls=n_solve, newton_iters_all=n_iter,
                         newton_fail_candidates=int(st["n_newton_fail_candidates"]),
                         jacobian_builds=n_iter, jacobian_fd_columns=jac_cols,
                         residual_evals_lower_bound=res_lb,
                         pre_screen_rejects=int(st["n_pre_screen_rejects"]),
                         post_screen_rejects=int(st["n_post_screen_rejects"]),
                         event_switch_splits=int(st["n_event_switch_splits"]),
                         screen_splits=int(st["n_screen_splits"]),
                         max_ev_depth=int(st["max_ev_depth_used"]),
                         wall_time_s=float(s["wall_time_s"]),
                         process_time_s=float(s["process_time_s"]),
                         wall_per_substep=float(s["wall_time_s"]) / int(s["n_substeps"]),
                         wall_per_sim_time=float(s["wall_time_s"]) / float(s["T_nom"])))
    write_csv_x("data/cost.csv", list(cost[0].keys()), cost)
    print("COST rows", len(cost))

    # ---- merged status
    a13_gates = list(csv.DictReader(open(A013 / "gates.csv", "r", encoding="ascii",
                                         newline="")))
    cnt = {}
    for r in a13_gates:
        cnt[r["status"]] = cnt.get(r["status"], 0) + 1
    insuff_cases = sorted(set((r["case"], r["quantity"]) for r in a13_gates
                              if r["status"] == "INSUFFICIENT"))
    still = [r for r in rows_g if not r["passed"]]
    merged = dict(
        original_a013_gate_counts=cnt,
        original_a013_insufficient_cases=["%s:%s" % (a, b) for a, b in insuff_cases],
        a5_g3g4=dict(rows=len(rows_g), pass_n=n_g34, failed_cases=sorted(
            set((r["case"], r["field"]) for r in still))),
        a7_q4f=dict(rows=len(g7), pass_n=n7,
                    failed=[(r["case"], r["grid"], r["quantity"]) for r in g7
                            if r["status"] != "PASS"]),
        a5_g3g4_table=rows_g,
        a7_table=g7)
    write_json_x("data/merged_status.json", merged)
    if still:
        for r in still:
            print("A5_G3G4_INSUFFICIENT", r["case"], r["field"], r["pair"],
                  "full %.3e early %.3e" % (r["full_plain"], r["early_plain"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
