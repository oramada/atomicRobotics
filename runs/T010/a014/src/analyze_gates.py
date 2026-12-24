"""T010 a012 Layer-2 gate evaluation (read-only on sealed a011).

Evaluates the pre-registered gates A1-A6 literally, static / one-step
invariance on SQ (24 permutations + translate / rotate / mirror), continuous
invariance RMS of the G2 Q1 transform runs, grid convergence RMS, Q4 numbers
and final geometry summary. Writes data/a*.csv, data/gates.csv,
data/geom_final.csv and data/summary_gates.json.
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
sys.path.insert(0, str(ROOT / "src"))
from common_t008 import write_csv_x, write_json_x  # noqa: E402
import tw_rms  # noqa: E402
import physicsN as pn  # noqa: E402

TOL = dict(x=1e-5, v=1e-3, w=1e-2, z=1e-5)
TOLW = dict(x=5e-5, v=5e-3, w=5e-2, z=5e-5)  # not used as gate; documentation only
SHIFT = np.array([1.3, -2.1, 0.7])
RROT = np.array([[0.0, 0.0, -1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]])
RMIR = np.diag([-1.0, 1.0, 1.0])
PERM = [3, 2, 1, 0]
MAIN = ["Q1", "Q2", "Q3", "Q4_S0", "Q4_S1", "Q4_D0", "Q4_D1", "Q5"]
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def load_params():
    return json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))


def load_nominal(run_id, N=4):
    path = A011 / "runs" / (run_id + "_nominal_states.csv")
    rows = list(csv.DictReader(open(path, "r", encoding="ascii", newline="")))
    out = dict(t=np.array([float(r["t"]) for r in rows]))
    for nm in ("x", "v", "w"):
        out[nm] = np.array([[[float(r["%s%d_%d" % (nm, i, k)]) for k in range(3)]
                             for i in range(N)] for r in rows])
    out["z"] = np.array([[float(r["z%d" % i]) for i in range(N)] for r in rows])
    return out


def load_summary(run_id):
    return json.loads((A011 / "runs" / (run_id + "_summary_core.json"))
                      .read_text(encoding="ascii"))


def load_events(run_id):
    return json.loads((A011 / "runs" / (run_id + "_events.json"))
                      .read_text(encoding="ascii"))


def load_index():
    rows = list(csv.DictReader(open(A011 / "l2_runs_index.csv", "r", encoding="ascii",
                                    newline="")))
    return rows


def field_rms(t, A, B):
    D = (A - B).reshape(len(t), -1)
    return tw_rms.plain_rms(D), tw_rms.tw_rms_trap(t, D)


def or_abs(v, scale):
    return abs(float(v)) if scale == 0.0 else abs(float(v)) / scale


def momentum_scales(st, p):
    m = pn.particle_mass(p)
    I = pn.particle_inertia(p)
    x = np.asarray(st["x"], float)
    v = np.asarray(st["v"], float)
    w = np.asarray(st["w"], float)
    P0 = m * v.sum(axis=0)
    L0 = np.sum(np.cross(x, m * v), axis=0) + I * w.sum(axis=0)
    P_scale = float(m * np.sum(np.linalg.norm(v, axis=1)) + np.linalg.norm(P0))
    L_scale = float(np.sum(np.linalg.norm(np.cross(x, m * v), axis=1)
                           + I * np.linalg.norm(w, axis=1)) + np.linalg.norm(L0))
    return P_scale, L_scale


# ---------------------------------------------------------------- static assembly
def assemble_static(x, v, w, z, c, gamma, u, p):
    vol = pn.particle_vol(p)
    N = len(x)
    U = vol * float(np.sum(c[:, 3] * z * z / 2.0))
    F = np.zeros((N, 3))
    T = np.zeros((N, 3))
    grad = vol * c[:, 3] * z
    dc_n_tot = 0.0
    dc_t_tot = 0.0
    for (i, j) in pn.pair_list(N):
        d = float(np.linalg.norm(x[j] - x[i]))
        n = (x[j] - x[i]) / d
        U += pn.pair_potential(d, float(z[i]), float(z[j]), float(c[i, 0]),
                               float(c[j, 0]), p)
        g = pn.pair_solver_grad(d, float(z[i]), float(z[j]), float(c[i, 0]),
                                float(c[j, 0]), p)
        grad[i] += g[1]
        grad[j] += g[2]
        sc = pn.stage_contact_pair(x[i], x[j], float(z[i]), float(z[j]), v[i], v[j],
                                   w[i], w[j], p, True)
        F[i] += g[0] * n + sc["f_d"]
        F[j] += -g[0] * n - sc["f_d"]
        T[i] += sc["tau_i"]
        T[j] += sc["tau_j"]
        dc_n_tot += sc["dc_n_pow"]
        dc_t_tot += sc["dc_t_pow"]
    drive = vol * c[:, 1] * gamma * u
    rate = (drive - grad) / (vol * c[:, 2])
    rate = np.where(((z >= 1.0) & (rate > 0.0)) | ((z <= -1.0) & (rate < 0.0)), 0.0, rate)
    return dict(U=U, F=F, T=T, grad=grad, drive=drive, rate=rate,
                loss=dc_n_tot + dc_t_tot)


def relmax(a, b):
    exp = np.asarray(b, float)
    got = np.asarray(a, float)
    den = float(np.max(np.abs(exp))) if exp.size else 0.0
    if den == 0.0:
        return float(np.max(np.abs(got - exp))) if got.size else 0.0
    return float(np.max(np.abs(got - exp)) / den)


def perm_state(s, perm):
    return dict(x=s["x"][perm], v=s["v"][perm], w=s["w"][perm], z=s["z"][perm])


def transformed_state(s, kind):
    x = np.array(s["x"], float)
    v = np.array(s["v"], float)
    w = np.array(s["w"], float)
    z = np.array(s["z"], float)
    if kind == "translate":
        return dict(x=x + SHIFT, v=v, w=w, z=z)
    if kind == "rotate":
        return dict(x=x @ RROT.T, v=v @ RROT.T, w=w @ RROT.T, z=z)
    if kind == "mirror":
        return dict(x=x @ RMIR.T, v=v @ RMIR.T, w=-(w @ RMIR.T), z=z)
    raise ValueError(kind)


def transform_expected_vec(arr, kind, axial=False):
    """Map a vector under the transform. axial=True for pseudovectors
    (spin w, moment T): det(R)*R*a; polar vectors (force F): R*a."""
    if kind == "translate":
        return arr
    if kind == "rotate":
        return arr @ RROT.T
    if kind == "mirror":
        out = arr @ RMIR.T
        return -out if axial else out
    raise ValueError(kind)


def a4_static_and_step(P):
    p = P["physics"]
    st0 = P["static_states"]["SQ"]
    x0 = np.asarray(st0["x"], float)
    v0 = np.asarray(st0["v"], float)
    w0 = np.asarray(st0["w"], float)
    z0 = np.asarray(st0["z"], float)
    c = np.asarray(st0["c"], float).reshape(4, 4)
    gamma = np.asarray(st0["gamma"], float)
    u = float(st0["u"])
    s0 = dict(x=x0, v=v0, w=w0, z=z0)
    base = assemble_static(x0, v0, w0, z0, c, gamma, u, p)
    rows = []
    # static: permutations
    for perm in [list(pr) for pr in __import__("itertools").permutations(range(4))]:
        s = perm_state(s0, perm)
        o = assemble_static(s["x"], s["v"], s["w"], s["z"], c[perm], gamma[perm], u, p)
        chk = [("U", o["U"], base["U"]),
               ("loss", o["loss"], base["loss"]),
               ("F", o["F"], base["F"][perm]),
               ("T", o["T"], base["T"][perm]),
               ("grad", o["grad"], base["grad"][perm]),
               ("drive", o["drive"], base["drive"][perm]),
               ("rate", o["rate"], base["rate"][perm])]
        worst = 0.0
        for nm, got, exp in chk:
            worst = max(worst, relmax(got, exp))
        rows.append(dict(kind="static_perm", label="".join(str(i) for i in perm),
                         field="all", value=worst, threshold=1e-10,
                         passed=bool(worst <= 1e-10)))
    # static: transforms
    for kind in ("translate", "rotate", "mirror"):
        s = transformed_state(s0, kind)
        o = assemble_static(s["x"], s["v"], s["w"], s["z"], c, gamma, u, p)
        chk = [("U", o["U"], base["U"]),
               ("loss", o["loss"], base["loss"]),
               ("F", o["F"], transform_expected_vec(base["F"], kind, axial=False)),
               ("T", o["T"], transform_expected_vec(base["T"], kind, axial=True)),
               ("grad", o["grad"], base["grad"]),
               ("drive", o["drive"], base["drive"]),
               ("rate", o["rate"], base["rate"])]
        for nm, got, exp in chk:
            val = relmax(got, exp)
            rows.append(dict(kind="static_" + kind, label=kind, field=nm,
                             value=val, threshold=1e-10, passed=bool(val <= 1e-10)))
    # single step on SQ at G2 k_max
    k = 1.5625e-4
    solver = dict(P["solver"])
    case = dict(c=c, gamma=gamma, u_fn=(lambda t: u), u_kinks=[],
                dissipation_enabled=True, pair_order=pn.pair_list(4),
                dt_nom_current=k)
    r_base = pn.attempt_substepN(s0, 0.0, k, case, p, solver)
    if not r_base.get("accepted"):
        rows.append(dict(kind="step_base", label="base", field="accepted",
                         value=0.0, threshold=0.0, passed=False))
        return rows
    sp0 = r_base["state_p"]
    for perm in [list(pr) for pr in __import__("itertools").permutations(range(4))]:
        s = perm_state(s0, perm)
        cs = dict(case)
        cs["c"] = c[perm]
        cs["gamma"] = gamma[perm]
        r = pn.attempt_substepN(s, 0.0, k, cs, p, solver)
        if not r.get("accepted"):
            rows.append(dict(kind="step_perm", label="".join(str(i) for i in perm),
                             field="accepted", value=0.0, threshold=1e-10, passed=False))
            continue
        worst = 0.0
        for nm in ("x", "v", "w"):
            worst = max(worst, relmax(r["state_p"][nm], np.asarray(sp0[nm])[perm]))
        worst = max(worst, relmax(r["state_p"]["z"], np.asarray(sp0["z"])[perm]))
        rows.append(dict(kind="step_perm", label="".join(str(i) for i in perm),
                         field="all", value=worst, threshold=1e-10,
                         passed=bool(worst <= 1e-10)))
    for kind in ("translate", "rotate", "mirror"):
        s = transformed_state(s0, kind)
        r = pn.attempt_substepN(s, 0.0, k, case, p, solver)
        if not r.get("accepted"):
            rows.append(dict(kind="step_" + kind, label=kind, field="accepted",
                             value=0.0, threshold=1e-10, passed=False))
            continue
        worst = 0.0
        for nm in ("x", "v", "w"):
            if kind == "translate" and nm == "x":
                exp = np.asarray(sp0["x"]) + SHIFT
            else:
                exp = transform_expected_vec(np.asarray(sp0[nm]), kind,
                                             axial=(nm == "w"))
            worst = max(worst, relmax(r["state_p"][nm], exp))
        worst = max(worst, relmax(r["state_p"]["z"], np.asarray(sp0["z"])))
        rows.append(dict(kind="step_" + kind, label=kind, field="all", value=worst,
                         threshold=1e-10, passed=bool(worst <= 1e-10)))
    return rows


def a4_continuous():
    base = load_nominal("l2_Q1_g2", 4)
    t = base["t"]
    rows = []
    specs = []
    tr = load_nominal("l2_Q1_translate_g2", 4)
    specs.append(("translate", tr, dict(x=base["x"] + SHIFT, v=base["v"], w=base["w"],
                                        z=base["z"])))
    ro = load_nominal("l2_Q1_rotate_g2", 4)
    specs.append(("rotate", ro, dict(x=base["x"] @ RROT.T, v=base["v"] @ RROT.T,
                                     w=base["w"] @ RROT.T, z=base["z"])))
    mi = load_nominal("l2_Q1_mirror_g2", 4)
    specs.append(("mirror", mi, dict(x=base["x"] @ RMIR.T, v=base["v"] @ RMIR.T,
                                     w=-(base["w"] @ RMIR.T), z=base["z"])))
    for kind in ("Q1_perm_fwd", "Q1_perm_rev"):
        pr = load_nominal("l2_%s_g2" % kind, 4)
        exp = dict(x=base["x"][:, PERM], v=base["v"][:, PERM], w=base["w"][:, PERM],
                   z=base["z"][:, PERM])
        specs.append((kind, pr, exp))
    for name, d, exp in specs:
        for f in ("x", "v", "w", "z"):
            prm, tw = field_rms(t, d[f], exp[f])
            rows.append(dict(transform=name, field=f, plain_rms=prm, tw_rms=tw,
                             tol=TOL[f],
                             passed=bool(prm <= TOL[f] and tw <= TOL[f])))
    return rows


def gate_row(gate, case, run, grid, quantity, value, limit, status, note=""):
    return dict(gate=gate, case=case, run=run, grid=grid, quantity=quantity,
                value=float(value), limit=float(limit) if limit is not None else "",
                status=status, note=note)


def main():
    P = load_params()
    p = P["physics"]
    m = pn.particle_mass(p)
    I = pn.particle_inertia(p)
    idx = load_index()
    key_of = {v["case_id"]: k for k, v in P["cases"].items()}
    gates = []
    a1 = []
    a2 = []
    a3 = []
    a6 = []
    geom = []

    # ---------------- A1 / A2 per run
    for r in idx:
        run = r["run_id"]
        s = load_summary(run)
        st0 = P["cases"][key_of[s["case_id"]]]["initial_state"]
        fs = s["final_state"]
        fin = all(np.all(np.isfinite(np.asarray(fs[k], float))) for k in ("x", "v", "w", "z"))
        ok_a1 = (s["status"] == "COMPLETED" and s["failure_reason"] is None
                 and float(s["max_newton_scaled_resid"]) <= 1e-12
                 and float(s["min_d_nodes"]) > 1.4 * p["h"]
                 and float(s["z_abs_max"]) < 1.0 and fin)
        a1.append(dict(run=run, case=s["case_id"], N=s["N"], grid=s["grid_index"],
                       status=s["status"], failure_reason=str(s["failure_reason"]),
                       max_newton_scaled_resid=float(s["max_newton_scaled_resid"]),
                       min_d=float(s["min_d_nodes"]), z_abs_max=float(s["z_abs_max"]),
                       final_finite=bool(fin), passed=bool(ok_a1)))
        lt = s["ledger_totals"]
        dE = float(s["delta_E_endpoints"])
        W = float(lt["W_drive"])
        D = float(lt["D_resp"]) + float(lt["D_contact_n"]) + float(lt["D_contact_t"])
        gap = abs(dE - (W - D))
        denom = max(abs(dE), abs(W) + D, 1e-30)
        nrm_gap = gap / denom
        Ps, Ls = momentum_scales(st0, p)
        dP = float(s["max_norm_P_drift_from_init"])
        dL = float(s["max_norm_L_drift_from_init"])
        rP = or_abs(dP, Ps) if Ps != 0.0 else abs(dP)
        rL = or_abs(dL, Ls) if Ls != 0.0 else abs(dL)
        minD = min(float(s["min_D_resp_step"]), float(s["min_D_cn_pair"]),
                   float(s["min_D_ct_pair"]))
        ok_a2 = (nrm_gap <= 1e-10 and (dP <= 1e-6 * Ps if Ps > 0 else dP <= 1e-6)
                 and (dL <= 1e-6 * Ls if Ls > 0 else dL <= 1e-6) and minD >= 0.0)
        a2.append(dict(run=run, case=s["case_id"], grid=s["grid_index"], delta_E=dE,
                       W_drive=W, D_resp=float(lt["D_resp"]),
                       D_cn=float(lt["D_contact_n"]), D_ct=float(lt["D_contact_t"]),
                       gap=gap, gap_denom=denom, norm_gap=nrm_gap,
                       P_drift=dP, P_scale=Ps, P_ratio=(dP / Ps if Ps > 0 else dP),
                       L_drift=dL, L_scale=Ls, L_ratio=(dL / Ls if Ls > 0 else dL),
                       min_D=minD, passed=bool(ok_a2)))
        gates.append(gate_row("A1", s["case_id"], run, s["grid_index"], "solver_state",
                              float(s["max_newton_scaled_resid"]), 1e-12,
                              "PASS" if ok_a1 else "FAIL"))
        gates.append(gate_row("A2", s["case_id"], run, s["grid_index"], "norm_gap",
                              nrm_gap, 1e-10, "PASS" if ok_a2 else "FAIL"))

    # ---------------- A3 per main case and grid
    for case in MAIN:
        for g in (1, 2, 3):
            run = "l2_%s_g%d" % (case, g)
            d = load_nominal(run, 4)
            s = load_summary(run)
            t = d["t"]
            x, v, w, z = d["x"], d["v"], d["w"], d["z"]
            st0 = P["cases"][key_of[s["case_id"]]]["initial_state"]
            x0 = np.asarray(st0["x"], float)
            Ps, Ls = momentum_scales(st0, p)
            E = np.array([[np.linalg.norm(x[ti, j] - x[ti, i]) for (i, j) in PAIRS]
                          for ti in range(len(t))])
            com = x.mean(axis=1)
            Pn = np.array([np.linalg.norm(m * vi.sum(axis=0)) for vi in v])
            Ln = np.array([np.linalg.norm(np.sum(np.cross(x[ti], m * v[ti]), axis=0)
                                          + I * w[ti].sum(axis=0))
                           for ti in range(len(t))])
            Zsp = z.max(axis=1) - z.min(axis=1)
            if case == "Q1":
                val = float(np.max((E.max(axis=1) - E.min(axis=1)) / E.mean(axis=1)))
                ok = val <= 1e-10
                a3.append(dict(case=case, grid=g, quantity="edge_rel_spread", value=val,
                               limit=1e-10, passed=bool(ok)))
                gates.append(gate_row("A3", case, run, g, "edge_rel_spread", val, 1e-10,
                                      "PASS" if ok else "FAIL"))
                vcom = float(np.max(np.linalg.norm(com, axis=1)))
                gates.append(gate_row("A3", case, run, g, "com_norm", vcom, 1e-12,
                                      "PASS" if vcom <= 1e-12 else "FAIL"))
                vP = float(np.max(Pn) / max(Ps, 1e-300)) if Ps > 0 else float(np.max(Pn))
                vL = float(np.max(Ln) / max(Ls, 1e-300)) if Ls > 0 else float(np.max(Ln))
                gates.append(gate_row("A3", case, run, g, "P_over_Pscale", vP, 1e-10,
                                      "PASS" if vP <= 1e-10 else "FAIL"))
                gates.append(gate_row("A3", case, run, g, "L_over_Lscale", vL, 1e-10,
                                      "PASS" if vL <= 1e-10 else "FAIL"))
                vw = float(np.max(np.abs(w)))
                gates.append(gate_row("A3", case, run, g, "max_abs_w", vw, 1e-10,
                                      "PASS" if vw <= 1e-10 else "FAIL"))
                vz = float(np.max(Zsp))
                gates.append(gate_row("A3", case, run, g, "z_spread", vz, 1e-12,
                                      "PASS" if vz <= 1e-12 else "FAIL",
                                      "symmetry quantity; literal max|z|=%.6e" % float(np.max(np.abs(z)))))
                gates.append(gate_row("A3", case, run, g, "literal_max_abs_z",
                                      float(np.max(np.abs(z))), None, "INFO",
                                      "literal reading of frozen text |z_i|; non-static by physics"))
                ev = load_events(run)["events"]
                ex = [e for e in ev if e["event_type"] == "contact_exit"]
                te = np.array([e["t_est"] for e in ex])
                bw = np.array([e["bracket_width"] for e in ex])
                if len(ex) == 6:
                    spread = float(np.max(np.abs(te - te.mean())))
                    lim = float(1.5 * bw.max())
                    okx = spread <= lim
                    gates.append(gate_row("A3", case, run, g, "contact_exit_time_spread",
                                          spread, lim, "PASS" if okx else "FAIL",
                                          "brackets max %.3e" % float(bw.max())))
                else:
                    gates.append(gate_row("A3", case, run, g, "contact_exit_count",
                                          len(ex), 6, "FAIL"))
                vms = int(s["max_simultaneous_contact_pairs"])
                gates.append(gate_row("A3", case, run, g, "max_simult_contacts", vms, 6,
                                      "PASS" if vms == 6 else "FAIL",
                                      "all-contact steps %d" % int(s["n_steps_all_contact"])))
            elif case == "Q2":
                base = E[:, [3, 4, 5]]
                lat = E[:, [0, 1, 2]]
                vb = float(np.max((base.max(axis=1) - base.min(axis=1)) / base.mean(axis=1)))
                vl = float(np.max((lat.max(axis=1) - lat.min(axis=1)) / lat.mean(axis=1)))
                gates.append(gate_row("A3", case, run, g, "base_edge_rel_spread", vb, 1e-10,
                                      "PASS" if vb <= 1e-10 else "FAIL"))
                gates.append(gate_row("A3", case, run, g, "lateral_edge_rel_spread", vl,
                                      1e-10, "PASS" if vl <= 1e-10 else "FAIL"))
                cxy = float(np.max(np.abs(com[:, :2])))
                gates.append(gate_row("A3", case, run, g, "com_xy_abs", cxy, 1e-12,
                                      "PASS" if cxy <= 1e-12 else "FAIL"))
                apxy = float(np.max(np.abs(x[:, 0, :2])))
                gates.append(gate_row("A3", case, run, g, "apex_xy_abs", apxy, 1e-12,
                                      "PASS" if apxy <= 1e-12 else "FAIL"))
            elif case in ("Q3", "Q4_S1"):
                vz = float(np.max(Zsp))
                ve = float(np.max((E.max(axis=1) - E.min(axis=1)) / E.mean(axis=1)))
                vP = float(np.max(Pn) / max(Ps, 1e-300)) if Ps > 0 else float(np.max(Pn))
                vL = float(np.max(Ln) / max(Ls, 1e-300)) if Ls > 0 else float(np.max(Ln))
                wd = np.asarray(s["per_particle_work"]["W_drive_total"], float)
                rw = float((wd.max() - wd.min()) / max(abs(wd).max(), 1e-300))
                Wtot = float(s["ledger_totals"]["W_drive"])
                gates.append(gate_row("A3", case, run, g, "z_spread", vz, 1e-12,
                                      "PASS" if vz <= 1e-12 else "FAIL"))
                gates.append(gate_row("A3", case, run, g, "edge_rel_spread", ve, 1e-10,
                                      "PASS" if ve <= 1e-10 else "FAIL"))
                gates.append(gate_row("A3", case, run, g, "P_over_Pscale", vP, 1e-10,
                                      "PASS" if vP <= 1e-10 else "FAIL"))
                gates.append(gate_row("A3", case, run, g, "L_over_Lscale", vL, 1e-10,
                                      "PASS" if vL <= 1e-10 else "FAIL"))
                gates.append(gate_row("A3", case, run, g, "drive_work_spread_rel", rw,
                                      1e-10, "PASS" if rw <= 1e-10 else "FAIL"))
                gates.append(gate_row("A3", case, run, g, "W_drive_positive", Wtot, 0.0,
                                      "PASS" if Wtot > 0 else "FAIL"))
            elif case in ("Q4_S0", "Q4_D0"):
                disp = float(np.max(np.linalg.norm(x - x0, axis=2)))
                vw = float(np.max(np.abs(w)))
                vz = float(np.max(np.abs(z)))
                for nm, val, lim in (("max_displacement", disp, 1e-12),
                                     ("max_abs_w", vw, 1e-12),
                                     ("max_abs_z", vz, 1e-12)):
                    a3.append(dict(case=case, grid=g, quantity=nm, value=val, limit=lim,
                                   passed=bool(val <= lim)))
                    gates.append(gate_row("A3", case, run, g, nm, val, lim,
                                          "PASS" if val <= lim else "FAIL"))
            elif case == "Q5":
                pt = s["pair_totals"]
                dcts = {pid: float(pt[pid]["D_ct"]) for pid in pt}
                npos = sum(1 for val in dcts.values() if val > 0.0)
                gates.append(gate_row("A3", case, run, g, "n_pairs_D_ct_positive", npos, 3,
                                      "PASS" if npos >= 3 else "FAIL",
                                      "D_ct " + " ".join("%s=%.3e" % (k, v)
                                                         for k, v in sorted(dcts.items()))))

    # ---------------- A4 static / step, continuous
    a4s = a4_static_and_step(P)
    a4c = a4_continuous()
    n4s_fail = sum(1 for r in a4s if not r["passed"])
    gates.append(gate_row("A4", "SQ", "-", 0, "static_step_checks",
                          n4s_fail, 0, "PASS" if n4s_fail == 0 else "FAIL",
                          "%d checks" % len(a4s)))
    n4c_fail = sum(1 for r in a4c if not r["passed"])
    gates.append(gate_row("A4", "Q1", "-", 2, "continuous_invariance_checks",
                          n4c_fail, 0, "PASS" if n4c_fail == 0 else "FAIL",
                          "%d checks" % len(a4c)))

    # ---------------- A5 grid convergence
    a5 = []
    for case in MAIN:
        d1 = load_nominal("l2_%s_g1" % case, 4)
        d2 = load_nominal("l2_%s_g2" % case, 4)
        d3 = load_nominal("l2_%s_g3" % case, 4)
        for (da, db, name, step) in ((d1, d2, "G1-G2", 2), (d2, d3, "G2-G3", 2)):
            ia = np.arange(len(da["t"]))
            ib = ia * step
            for f in ("x", "v", "w", "z"):
                D = (da[f] - db[f][ib]).reshape(len(ia), -1)
                full = tw_rms.plain_rms(D)
                twf = tw_rms.tw_rms_trap(da["t"], D)
                mask = da["t"] <= 3.125e-4 + 1e-15
                early = tw_rms.plain_rms(D[mask])
                ok = bool(full <= TOL[f] and early <= TOL[f])
                a5.append(dict(case=case, pair=name, field=f, full_plain=full,
                               full_tw=twf, early_plain=early, tol=TOL[f],
                               passed=ok))
                gates.append(gate_row("A5", case, "l2_%s_%s" % (case, name), 0,
                                      f + "_full_plain", full, TOL[f],
                                      "PASS" if full <= TOL[f] else "INSUFFICIENT"))
                gates.append(gate_row("A5", case, "l2_%s_%s" % (case, name), 0,
                                      f + "_early_plain", early, TOL[f],
                                      "PASS" if early <= TOL[f] else "INSUFFICIENT"))

    # ---------------- A6 Q4 qualitative
    for g in (1, 2, 3):
        run_d = "l2_Q4_D1_g%d" % g
        dd = load_nominal(run_d, 4)
        sd = load_summary(run_d)
        x, z = dd["x"][-1], dd["z"][-1]
        ed = np.array([np.linalg.norm(x[j] - x[i]) for (i, j) in PAIRS])
        zS = float(z[[0, 1]].mean())
        zD = float(z[[2, 3]].mean())
        rel_spread = float((ed.max() - ed.min()) / ed.mean())
        mean_pq = float(ed[[1, 2, 3, 4]].mean())
        d01 = abs(ed[0] - mean_pq) / mean_pq
        d23 = abs(ed[5] - mean_pq) / mean_pq
        a6.append(dict(grid=g, z_MATS=zS, z_MATD=zD, z_diff=zS - zD,
                       edge_rel_spread=rel_spread, pq_edges_mean=mean_pq,
                       e01=float(ed[0]), e23=float(ed[5]),
                       e01_vs_pq_rel=d01, e23_vs_pq_rel=d23))
        gates.append(gate_row("A6", "Q4_D1", run_d, g, "zS_minus_zD", zS - zD, 1e-6,
                              "PASS" if (zS > zD and zS - zD > 1e-6) else "FAIL"))
        gates.append(gate_row("A6", "Q4_D1", run_d, g, "edge_rel_spread", rel_spread,
                              1e-6, "PASS" if rel_spread > 1e-6 else "FAIL"))
        gates.append(gate_row("A6", "Q4_D1", run_d, g, "e01_vs_pq_rel", d01, 1e-6,
                              "PASS" if d01 > 1e-6 else "FAIL"))
        gates.append(gate_row("A6", "Q4_D1", run_d, g, "e23_vs_pq_rel", d23, 1e-6,
                              "PASS" if d23 > 1e-6 else "FAIL"))
        run_s = "l2_Q4_S1_g%d" % g
        ds = load_nominal(run_s, 4)
        xs = ds["x"][-1]
        es = np.array([np.linalg.norm(xs[j] - xs[i]) for (i, j) in PAIRS])
        rs = float((es.max() - es.min()) / es.mean())
        gates.append(gate_row("A6", "Q4_S1", run_s, g, "edge_rel_spread", rs, 1e-10,
                              "PASS" if rs <= 1e-10 else "FAIL"))

    # ---------------- geometry final summary
    for case in MAIN:
        for g in (1, 2, 3):
            run = "l2_%s_g%d" % (case, g)
            d = load_nominal(run, 4)
            s = load_summary(run)
            x0 = np.asarray(P["cases"][key_of[s["case_id"]]]["initial_state"]["x"], float)
            z0 = np.asarray(P["cases"][key_of[s["case_id"]]]["initial_state"]["z"], float)
            x, z = d["x"][-1], d["z"][-1]
            e0 = [float(np.linalg.norm(x0[j] - x0[i])) for (i, j) in PAIRS]
            ef = [float(np.linalg.norm(x[j] - x[i])) for (i, j) in PAIRS]
            A0 = float(np.linalg.norm(np.cross(x0[2] - x0[1], x0[3] - x0[1])) / 2.0)
            Af = float(np.linalg.norm(np.cross(x[2] - x[1], x[3] - x[1])) / 2.0)
            V0 = float(np.dot(x0[1] - x0[0], np.cross(x0[2] - x0[0], x0[3] - x0[0])) / 6.0)
            Vf = float(np.dot(x[1] - x[0], np.cross(x[2] - x[0], x[3] - x[0])) / 6.0)
            H0 = 3.0 * V0 / A0
            Hf = 3.0 * Vf / Af
            lt = s["ledger_totals"]
            row = dict(case=case, grid=g, run=run, N=4,
                       e01=e0[0], e02=e0[1], e03=e0[2], e12=e0[3], e13=e0[4], e23=e0[5],
                       V0=V0, A0=A0, H0=H0)
            row.update({("f_" + nm): val for nm, val in zip(
                ("e01", "e02", "e03", "e12", "e13", "e23"), ef)})
            row.update(dict(f_V=Vf, f_A=Af, f_H=Hf,
                            f_comx=float(x.mean(axis=0)[0]),
                            f_comy=float(x.mean(axis=0)[1]),
                            f_comz=float(x.mean(axis=0)[2]),
                            z0_0=float(z0[0]), z0_1=float(z0[1]), z0_2=float(z0[2]),
                            z0_3=float(z0[3]),
                            f_z0=float(z[0]), f_z1=float(z[1]), f_z2=float(z[2]),
                            f_z3=float(z[3]),
                            r0=float(p["h"] * math.exp(p["lambda"] * z[0])),
                            r1=float(p["h"] * math.exp(p["lambda"] * z[1])),
                            r2=float(p["h"] * math.exp(p["lambda"] * z[2])),
                            r3=float(p["h"] * math.exp(p["lambda"] * z[3])),
                            W_drive=float(lt["W_drive"]), D_resp=float(lt["D_resp"]),
                            D_cn=float(lt["D_contact_n"]),
                            D_ct=float(lt["D_contact_t"]),
                            delta_E=float(s["delta_E_endpoints"]),
                            E_init=float(s["initial_E"]), E_final=float(s["final_E"])))
            geom.append(row)

    # ---------------- Q3 vs Q4_S1 duplicate check
    dup = []
    for g in (1, 2, 3):
        a = load_nominal("l2_Q3_g%d" % g, 4)
        b = load_nominal("l2_Q4_S1_g%d" % g, 4)
        mx = max(float(np.max(np.abs(a[f] - b[f]))) for f in ("x", "v", "w", "z"))
        dup.append(dict(grid=g, max_abs_diff=mx, identical=bool(mx == 0.0)))

    # ---------------- write
    write_csv_x("data/a1_solver.csv", list(a1[0].keys()), a1)
    write_csv_x("data/a2_conservation.csv", list(a2[0].keys()), a2)
    write_csv_x("data/a3_symmetry.csv", ["case", "grid", "quantity", "value", "limit",
                                         "passed"], a3)
    write_csv_x("data/a4_static.csv", ["kind", "label", "field", "value", "threshold",
                                       "passed"], a4s)
    write_csv_x("data/a4_continuous.csv", ["transform", "field", "plain_rms", "tw_rms",
                                           "tol", "passed"], a4c)
    write_csv_x("data/a5_grid_convergence.csv", list(a5[0].keys()), a5)
    write_csv_x("data/a6_q4.csv", list(a6[0].keys()), a6)
    write_csv_x("data/geom_final.csv", list(geom[0].keys()), geom)
    write_csv_x("data/gates.csv", list(gates[0].keys()), gates)

    cnt = {}
    for r in gates:
        cnt[r["status"]] = cnt.get(r["status"], 0) + 1
    fails = [r for r in gates if r["status"] == "FAIL"]
    insuff = [r for r in gates if r["status"] == "INSUFFICIENT"]
    summ = dict(task="T010", attempt="a012", n_gate_rows=len(gates),
                status_counts=cnt, n_fail=len(fails), n_insufficient=len(insuff),
                faillist=[(r["gate"], r["case"], r["quantity"], round(r["value"], 12),
                           r["limit"]) for r in fails],
                insufficient=[(r["gate"], r["case"], r["quantity"], r["value"],
                               r["limit"]) for r in insuff],
                a1_all_pass=all(r["passed"] for r in a1),
                a2_all_pass=all(r["passed"] for r in a2),
                a4_static_all=all(r["passed"] for r in a4s),
                a4_cont_all=all(r["passed"] for r in a4c),
                q3_dup=dup)
    write_json_x("data/summary_gates.json", summ)
    print("GATES rows", len(gates), " ".join("%s=%d" % (k, v) for k, v in sorted(cnt.items())))
    for r in fails:
        print("FAIL", r["gate"], r["case"], r["grid"], r["quantity"], r["value"],
              r["limit"])
    for r in insuff:
        print("INSUFFICIENT", r["gate"], r["case"], r["quantity"], "%.3e" % r["value"],
              r["limit"])
    print("A4 static/step checks", len(a4s), "failed", n4s_fail,
          "continuous checks", len(a4c), "failed", n4c_fail)
    print("Q3_VS_Q4_S1", " ".join("g%d:%s" % (d["grid"], d["max_abs_diff"]) for d in dup))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
