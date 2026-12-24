"""T010 a010 Layer-1 validation for the generic N<=4 solver (physicsN/engineN).

Static cross-checks against author atomlab/material.internal(), finite-difference
gradients, analytic local bounds vs full matrices, single-step conservation,
pair-order invariance, and three-particle degeneracy vs physics3/engine3_c and
the sealed T009 a002 g3 run. Writes data/l1_*.csv and data/l1_summary.json.

a010 revision of a009 (harness only): loss compared as dc_n + dc_t (a009 used
dc_t - dc_n by mistake); fourth-particle z compared with the exact isolated
response z_iso(t) instead of expecting zero (uniform broadcast drives z);
exit code 1 when any check fails; accepted row carries value 1.0.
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
sys.path.insert(0, str(REPO / "Atomic_Robot_Execution_Kit" / "Atomic_Robot_Execution_Kit"))
from common_t008 import write_csv_x, write_json_x  # noqa: E402
import tw_rms  # noqa: E402
import physicsN as pn  # noqa: E402
import physics3 as p3  # noqa: E402
import engine3_c as e3  # noqa: E402
import engineN as eN  # noqa: E402
from atomlab.material import internal as author_internal  # noqa: E402

TOL = dict(x=1e-5, v=1e-3, w=1e-2, z=1e-5)


def load_params():
    return json.loads((ROOT / "params" / "params4p.json").read_text(encoding="ascii"))


def field_arrays_from_state(st, N):
    return (np.asarray(st["x"], float).reshape(N, 3),
            np.asarray(st["v"], float).reshape(N, 3),
            np.asarray(st["w"], float).reshape(N, 3),
            np.asarray(st["z"], float).reshape(N),
            np.asarray(st["c"], float).reshape(N, 4),
            np.asarray(st["gamma"], float).reshape(N), float(st["u"]))


def assemble_U(x, z, c, p):
    vol = pn.particle_vol(p)
    U = vol * float(np.sum(c[:, 3] * z * z / 2.0))
    for (i, j) in pn.pair_list(len(x)):
        d = float(np.linalg.norm(x[j] - x[i]))
        U += pn.pair_potential(d, float(z[i]), float(z[j]), float(c[i, 0]),
                               float(c[j, 0]), p)
    return U


def assemble_static(x, v, w, z, c, gamma, u, p):
    vol = pn.particle_vol(p)
    N = len(x)
    U = vol * float(np.sum(c[:, 3] * z * z / 2.0))
    F = np.zeros((N, 3))
    Fc = np.zeros((N, 3))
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
        Fc[i] += g[0] * n
        Fc[j] -= g[0] * n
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
    return dict(U=U, F=F, Fc=Fc, T=T, grad=grad, drive=drive, rate=rate,
                dc_n=dc_n_tot, dc_t=dc_t_tot)


def rel_diff(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    den = max(float(np.max(np.abs(b))), float(np.max(np.abs(a))), 1e-300)
    return float(np.max(np.abs(a - b)) / den)


def layer1a(params):
    p = params["physics"]
    rows = []
    for name in ("SQ", "SQ2"):
        st = params["static_states"][name]
        x, v, w, z, c, gamma, u = field_arrays_from_state(st, 4)
        o = assemble_static(x, v, w, z, c, gamma, u, p)
        a = author_internal(x, v, w, z, c, u, gamma, p)
        checks = [("potential", o["U"], a["energy"], 1e-12),
                  ("force", o["F"], a["force"], 1e-12),
                  ("moment", o["T"], a["moment"], 1e-12),
                  ("grad", o["grad"], a["grad"], 1e-12),
                  ("drive", o["drive"], a["drive"], 1e-12),
                  ("rate", o["rate"], a["rate"], 1e-12),
                  ("loss", o["dc_n"] + o["dc_t"], a["loss"], 1e-12),
                  ("power", float(o["drive"] @ o["rate"]), a["power"], 1e-12)]
        for qname, mine, ref, thr in checks:
            mine = np.asarray(mine, float)
            ref = np.asarray(ref, float)
            rd = rel_diff(mine, ref)
            rows.append(dict(state=name, quantity=qname, rel_diff=rd, threshold=thr,
                             passed=bool(rd <= thr)))
        # self + six pair potentials decomposition
        vol = pn.particle_vol(p)
        u_self = vol * float(np.sum(c[:, 3] * z * z / 2.0))
        u_pairs = []
        for (i, j) in pn.pair_list(4):
            d = float(np.linalg.norm(x[j] - x[i]))
            u_pairs.append(pn.pair_potential(d, float(z[i]), float(z[j]),
                                             float(c[i, 0]), float(c[j, 0]), p))
        tot = u_self + sum(u_pairs)
        rows.append(dict(state=name, quantity="pair_decomposition",
                         rel_diff=rel_diff(tot, o["U"]), threshold=1e-14,
                         passed=bool(rel_diff(tot, o["U"]) <= 1e-14)))
        rows.append(dict(state=name, quantity="dissipation_nonnegative",
                         rel_diff=max(0.0, -min(o["dc_n"], o["dc_t"])), threshold=0.0,
                         passed=bool(o["dc_n"] >= 0.0 and o["dc_t"] >= 0.0)))
        # finite-difference gradient of U wrt x and z
        h = 1e-7
        gx = np.zeros((4, 3))
        for i in range(4):
            for k in range(3):
                xp = x.copy()
                xm = x.copy()
                xp[i, k] += h
                xm[i, k] -= h
                gx[i, k] = (assemble_U(xp, z, c, p) - assemble_U(xm, z, c, p)) / (2.0 * h)
        err_x = float(np.max(np.abs(gx + o["Fc"])) / max(1e-300, float(np.max(np.abs(o["Fc"])))))
        rows.append(dict(state=name, quantity="fd_force_x", rel_diff=err_x, threshold=1e-6,
                         passed=bool(err_x <= 1e-6)))
        gz = np.zeros(4)
        for i in range(4):
            zp = z.copy()
            zm = z.copy()
            zp[i] += h
            zm[i] -= h
            gz[i] = (assemble_U(x, zp, c, p) - assemble_U(x, zm, c, p)) / (2.0 * h)
        err_z = float(np.max(np.abs(gz - o["grad"])) / max(1e-300, float(np.max(np.abs(o["grad"])))))
        rows.append(dict(state=name, quantity="fd_grad_z", rel_diff=err_z, threshold=1e-6,
                         passed=bool(err_z <= 1e-6)))
    write_csv_x("data/l1_static.csv", list(rows[0].keys()), rows)
    return rows


def hessian_mech(x, z, c, p):
    N = len(x)
    m = pn.particle_mass(p)
    H = np.zeros((3 * N, 3 * N))
    for (i, j) in pn.pair_list(N):
        d = float(np.linalg.norm(x[j] - x[i]))
        n = (x[j] - x[i]) / d
        sc = pn.pair_scalars(d, float(z[i]), float(z[j]), float(c[i, 0]),
                             float(c[j, 0]), p)
        u_d = sc["u_d"]
        u_dd = sc["u_dd"]
        A = (u_dd - u_d / d) * np.outer(n, n) + (u_d / d) * np.eye(3)
        si = slice(3 * i, 3 * i + 3)
        sj = slice(3 * j, 3 * j + 3)
        H[si, si] += A
        H[sj, sj] += A
        H[si, sj] -= A
        H[sj, si] -= A
    Hm = H / m
    Hm = 0.5 * (Hm + Hm.T)
    return H, Hm


def layer1b(params):
    p = params["physics"]
    rng = np.random.default_rng(20261224)
    rows = []
    states = []
    while len(states) < 50:
        x = rng.normal(size=(4, 3))
        rad = rng.uniform(0.030, 0.060, size=(4, 1))
        x = x / np.linalg.norm(x, axis=1)[:, None] * rad
        z = rng.uniform(-0.2, 0.2, size=4)
        ok = True
        for (i, j) in pn.pair_list(4):
            if float(np.linalg.norm(x[j] - x[i])) < 0.036:
                ok = False
        if not ok:
            continue
        x = x - x.mean(axis=0)
        c = np.array([params["materials"]["MAT_S"], params["materials"]["MAT_D"],
                      params["materials"]["MAT_S"], params["materials"]["MAT_D"]])
        states.append((x, z, c))
    worst_om = 0.0
    worst_la = 0.0
    for idx, (x, z, c) in enumerate(states):
        b = pn.analytic_boundsN(x, z, c, p)
        H, Hm = hessian_mech(x, z, c, p)
        ev = np.linalg.eigvalsh(Hm)
        omega_full = math.sqrt(float(max(0.0, float(np.max(np.abs(ev))))))
        omega_loc = float(b["omega_loc"])
        ratio_om = omega_loc / max(1e-300, omega_full)
        ok_om = bool(omega_full <= omega_loc * (1.0 + 1e-10))
        Hzz = np.asarray(b["Hzz"], float)
        vol = pn.particle_vol(p)
        eta = c[:, 2]
        M = Hzz / (vol * eta[:, None])
        eigm = np.linalg.eigvals(M)
        rho_full = float(np.max(np.abs(eigm)))
        lam_loc = float(b["lambda_loc"])
        ratio_la = lam_loc / max(1e-300, rho_full)
        ok_la = bool(rho_full <= lam_loc * (1.0 + 1e-10))
        # neighbor-count consistency: each particle sums over exactly 3 neighbors
        inc = b["mech_incident"]
        recomputed = [0.0] * 4
        for pid, pr in b["pairs"].items():
            recomputed[pr["i"]] += pr["h_r_norm"]
            recomputed[pr["j"]] += pr["h_r_norm"]
        inc_err = max(abs(inc[i] - recomputed[i]) for i in range(4))
        neigh_ok = all(sum(1 for pr in b["pairs"].values() if pr["i"] == i or pr["j"] == i) == 3
                       for i in range(4))
        rows.append(dict(state_idx=idx, omega_loc=omega_loc, omega_full=omega_full,
                         ratio_omega=ratio_om, omega_pass=ok_om,
                         lambda_loc=lam_loc, rho_full=rho_full, ratio_lambda=ratio_la,
                         lambda_pass=ok_la, inc_err=inc_err,
                         neighbors_ok=bool(neigh_ok), q_min=float(min(b["qs"]))))
        worst_om = max(worst_om, omega_full / max(1e-300, omega_loc))
        worst_la = max(worst_la, rho_full / max(1e-300, lam_loc))
    # finite-difference check of assembled mechanical Hessian on state 0
    x, z, c = states[0]
    H, _ = hessian_mech(x, z, c, p)
    h = 1e-7
    Hfd = np.zeros_like(H)
    Fc0 = assemble_static(x, np.zeros((4, 3)), np.zeros((4, 3)), z, c,
                          np.ones(4), 0.0, p)["Fc"]

    def fc_of(xx):
        return assemble_static(xx, np.zeros((4, 3)), np.zeros((4, 3)), z, c,
                               np.ones(4), 0.0, p)["Fc"].reshape(-1)

    for j in range(12):
        xx = x.reshape(-1).copy()
        xx[j] += h
        fp = fc_of(xx.reshape(4, 3))
        xx[j] -= 2.0 * h
        fm = fc_of(xx.reshape(4, 3))
        Hfd[:, j] = -(fp - fm) / (2.0 * h)
    hess_err = float(np.max(np.abs(H - Hfd)) / max(1e-300, float(np.max(np.abs(H)))))
    rows.append(dict(state_idx=-1, omega_loc=0.0, omega_full=0.0, ratio_omega=0.0,
                     omega_pass=bool(hess_err <= 1e-6), lambda_loc=0.0, rho_full=0.0,
                     ratio_lambda=0.0, lambda_pass=True, inc_err=0.0, neighbors_ok=True,
                     q_min=0.0))
    write_csv_x("data/l1_bounds.csv", list(rows[0].keys()), rows)
    meta = dict(worst_omega_full_over_loc=worst_om, worst_rho_over_loc=worst_la,
                hessian_fd_rel_err=hess_err, n_states=len(states))
    return rows, meta


def make_case_from_state(st, u_val, gamma=None, pair_order=None):
    N = len(st["x"])
    return dict(c=np.asarray(st["c"], float).reshape(N, 4),
                gamma=np.asarray(st["gamma"] if gamma is None else gamma, float),
                u_fn=(lambda t: float(u_val)), u_kinks=[], dissipation_enabled=True,
                pair_order=(tuple((i, j) for i in range(N) for j in range(i + 1, N))
                            if pair_order is None else pair_order),
                dt_nom_current=1.5625e-4)


def layer1c(params):
    p = params["physics"]
    settings = dict(params["solver"])
    rows = []
    states = []
    for nm in ("SQ", "SQ2"):
        st = params["static_states"][nm]
        d = dict(x=st["x"], v=st["v"], w=st["w"], z=st["z"])
        states.append((nm, d, st["c"], st["gamma"], st["u"]))
    q5 = params["cases"]["Q5"]
    states.append(("Q5_init", q5["initial_state"], q5["c"], q5["gamma"], 0.0))
    k_cell = params["grids"][1]["k_max"]
    for nm, d, c, gamma, u_val in states:
        stt = dict(x=np.asarray(d["x"], float), v=np.asarray(d["v"], float),
                   w=np.asarray(d["w"], float), z=np.asarray(d["z"], float))
        N = len(stt["x"])
        for kk in (k_cell, k_cell / 8.0):
            case = make_case_from_state(dict(x=d["x"], c=c, gamma=gamma), u_val)
            res = pn.attempt_substepN(stt, 0.0, kk, case, p, settings)
            ok_run = bool(res.get("accepted"))
            if not ok_run:
                rows.append(dict(state=nm, k=kk, quantity="accepted", value=0.0,
                                 scale=1.0, ratio=1.0, threshold=0.0,
                                 passed=False, note=res.get("kind", "")))
                continue
            r = res["row"]
            diag = res["diag"]
            F = diag["F"]
            F_scale = max(1e-30, float(np.max(np.abs(F))))
            fsum = float(np.linalg.norm(F.sum(axis=0)))
            torque = np.zeros(3)
            T_scale = 1e-30
            for i in range(N):
                torque += np.cross(diag["xb"][i], F[i]) + diag["tau"][i]
                T_scale = max(T_scale, float(np.linalg.norm(F[i])) * float(np.linalg.norm(diag["xb"][i]))
                              + float(np.linalg.norm(diag["tau"][i])))
            tsum = float(np.linalg.norm(torque))
            ws = max(float(r["work_scale"]), 1e-30)
            u_scale = max(abs(float(r["Upair_pre"])), abs(float(r["Upair_post"])),
                          abs(float(r["Upair_post"] - r["Upair_pre"])), 1e-30)
            gap = abs(float(r["delta_E"]) - (float(r["W_drive"]) - float(r["D_resp"])
                                             - float(r["D_contact_n"])
                                             - float(r["D_contact_t"])))
            dc_sum_n = sum(float(r["D_cn_" + pid]) for pid in pn.pair_ids(N))
            dc_sum_t = sum(float(r["D_ct_" + pid]) for pid in pn.pair_ids(N))
            checks = [
                ("accepted", 1.0, 1.0, 0.0, 1.0, True),
                ("sum_force_over_Fscale", fsum, F_scale, fsum / F_scale, 1e-12,
                 fsum <= 1e-12 * F_scale),
                ("sum_torque_over_Tscale", tsum, T_scale, tsum / T_scale, 1e-12,
                 tsum <= 1e-12 * T_scale),
                ("dg_resid_over_work", abs(float(r["dg_work_pair_resid"])), ws,
                 abs(float(r["dg_work_pair_resid"])) / ws, 1e-12,
                 abs(float(r["dg_work_pair_resid"])) <= 1e-12 * ws),
                ("dg_resid_over_upair", abs(float(r["dg_work_pair_resid"])), u_scale,
                 abs(float(r["dg_work_pair_resid"])) / u_scale, 1e-12,
                 abs(float(r["dg_work_pair_resid"])) <= 1e-12 * u_scale),
                ("damp_power_resid_over_work", abs(float(r["damp_power_resid"])), ws,
                 abs(float(r["damp_power_resid"])) / ws, 1e-12,
                 abs(float(r["damp_power_resid"])) <= 1e-12 * ws),
                ("ledger_gap_over_work", gap, ws, gap / ws, 1e-12, gap <= 1e-12 * ws),
                ("resid_nonneg_D_resp", min(0.0, float(r["D_resp"])), 1.0,
                 max(0.0, -float(r["D_resp"])), 0.0, float(r["D_resp"]) >= 0.0),
                ("resid_nonneg_D_cn", min(0.0, float(r["D_contact_n"])), 1.0,
                 max(0.0, -float(r["D_contact_n"])), 0.0,
                 float(r["D_contact_n"]) >= 0.0),
                ("resid_nonneg_D_ct", min(0.0, float(r["D_contact_t"])), 1.0,
                 max(0.0, -float(r["D_contact_t"])), 0.0,
                 float(r["D_contact_t"]) >= 0.0),
                ("pairs_sum_Dcn", abs(dc_sum_n - float(r["D_contact_n"])), ws,
                 abs(dc_sum_n - float(r["D_contact_n"])) / max(1.0, ws), 1e-12,
                 abs(dc_sum_n - float(r["D_contact_n"])) <= 1e-12 * max(1.0, ws)),
                ("pairs_sum_Dct", abs(dc_sum_t - float(r["D_contact_t"])), ws,
                 abs(dc_sum_t - float(r["D_contact_t"])) / max(1.0, ws), 1e-12,
                 abs(dc_sum_t - float(r["D_contact_t"])) <= 1e-12 * max(1.0, ws)),
                ("newton_resid", float(r["newton_scaled_resid"]), 1.0,
                 float(r["newton_scaled_resid"]), 1e-12,
                 float(r["newton_scaled_resid"]) <= 1e-12)]
            for qname, val, scale, ratio, thr, ok in checks:
                rows.append(dict(state=nm, k=kk, quantity=qname, value=float(val),
                                 scale=float(scale), ratio=float(ratio),
                                 threshold=float(thr), passed=bool(ok), note=""))
    # forward vs reversed pair order step
    st = params["static_states"]["SQ2"]
    stt = dict(x=np.asarray(st["x"], float), v=np.asarray(st["v"], float),
               w=np.asarray(st["w"], float), z=np.asarray(st["z"], float))
    kk = k_cell
    case_f = make_case_from_state(dict(x=st["x"], c=st["c"], gamma=st["gamma"]),
                                  st["u"], pair_order=tuple(pn.pair_list(4)))
    case_r = make_case_from_state(dict(x=st["x"], c=st["c"], gamma=st["gamma"]),
                                  st["u"], pair_order=tuple(reversed(pn.pair_list(4))))
    rf = pn.attempt_substepN(stt, 0.0, kk, case_f, p, settings)
    rr = pn.attempt_substepN(stt, 0.0, kk, case_r, p, settings)
    po_rows = []
    if rf.get("accepted") and rr.get("accepted"):
        keys = ["delta_E", "W_drive", "D_resp", "D_contact_n", "D_contact_t"]
        for kx in keys:
            a = float(rf["row"][kx])
            b = float(rr["row"][kx])
            den = max(abs(a), abs(b), 1e-300)
            po_rows.append(dict(quantity=kx, fwd=a, rev=b, rel_diff=abs(a - b) / den,
                                passed=bool(abs(a - b) <= 1e-12 * den)))
        for fld in ("x", "v", "w", "z"):
            a = np.asarray(rf["state_p"][fld])
            b = np.asarray(rr["state_p"][fld])
            den = max(float(np.max(np.abs(a))), float(np.max(np.abs(b))), 1e-300)
            po_rows.append(dict(quantity="state_" + fld, fwd=float(np.max(np.abs(a))),
                                rev=float(np.max(np.abs(b))),
                                rel_diff=float(np.max(np.abs(a - b)) / den),
                                passed=bool(np.max(np.abs(a - b)) <= 1e-12 * den)))
    else:
        po_rows.append(dict(quantity="accepted", fwd=0.0, rev=0.0, rel_diff=1.0,
                            passed=False))
    write_csv_x("data/l1_pairorder.csv", list(po_rows[0].keys()), po_rows)
    write_csv_x("data/l1_singlestep.csv", list(rows[0].keys()), rows)
    return rows, po_rows


def load_sealed_nominal(path):
    """Read T009 3-particle nominal_states CSV into t,x,v,w,z arrays."""
    rows = list(csv.DictReader(open(path, "r", encoding="ascii", newline="")))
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
    return dict(t=t, x=x, v=v, w=w, z=z)


def load_generic_nominal(path, N, ncmp):
    rows = list(csv.DictReader(open(path, "r", encoding="ascii", newline="")))
    n = len(rows)
    t = np.zeros(n)
    x = np.zeros((n, N, 3))
    v = np.zeros((n, N, 3))
    w = np.zeros((n, N, 3))
    z = np.zeros((n, N))
    for ri, r in enumerate(rows):
        t[ri] = float(r["t"])
        for i in range(N):
            for k in range(3):
                x[ri, i, k] = float(r["x%d_%d" % (i, k)])
                v[ri, i, k] = float(r["v%d_%d" % (i, k)])
                w[ri, i, k] = float(r["w%d_%d" % (i, k)])
            z[ri, i] = float(r["z%d" % i])
    return dict(t=t, x=x, v=v, w=w, z=z)


def z_iso(t, c_row, gamma, u, z0=0.0):
    """Exact isolated-particle internal response of the author kernel:
    dz/dt = (chi*gamma*u - kappa*z)/eta  ->  z_eq + (z0 - z_eq)*exp(-kappa*t/eta)."""
    chi = float(c_row[1])
    eta = float(c_row[2])
    kappa = float(c_row[3])
    z_eq = chi * gamma * u / kappa
    return z_eq + (z0 - z_eq) * math.exp(-kappa * t / eta)


def layer1d(params):
    p = dict(params["physics"])
    solver = dict(params["solver"])
    pr = dict(physics=p, solver=solver, common_solver=params["common_solver"])
    rows = []
    deg = params["cases"]["DEG_3P4"]
    N = 4
    x = np.asarray(deg["initial_state"]["x"], float)
    v = np.asarray(deg["initial_state"]["v"], float)
    w = np.asarray(deg["initial_state"]["w"], float)
    z = np.asarray(deg["initial_state"]["z"], float)
    c = np.asarray(deg["c"], float)
    # single step N4 vs physics3 on the projection
    case3 = dict(c=case_c3(c), gamma=np.asarray(deg["gamma"][:3], float),
                 u_fn=lambda t: 0.15, u_kinks=[], dissipation_enabled=True,
                 pair_order=p3.PAIRS_FWD, dt_nom_current=7.8125e-5)
    case4 = dict(c=c, gamma=np.asarray(deg["gamma"], float), u_fn=lambda t: 0.15,
                 u_kinks=[], dissipation_enabled=True, pair_order=pn.pair_list(4),
                 dt_nom_current=7.8125e-5)
    k = 7.8125e-5
    st3 = dict(x=x[:3], v=v[:3], w=w[:3], z=z[:3])
    st4 = dict(x=x, v=v, w=w, z=z)
    r3 = p3.attempt_substep3(st3, 0.0, k, case3, p, solver)
    r4 = pn.attempt_substepN(st4, 0.0, k, case4, p, solver)
    if r3.get("accepted") and r4.get("accepted"):
        for fld in ("x", "v", "w"):
            a = np.asarray(r4["state_p"][fld])[:3]
            b = np.asarray(r3["state_p"][fld])
            dmax = float(np.max(np.abs(a - b)))
            rows.append(dict(check="single_step_" + fld, metric=dmax, threshold=1e-10,
                             passed=bool(dmax <= 1e-10)))
        dzmax = float(np.max(np.abs(np.asarray(r4["state_p"]["z"])[:3]
                                    - np.asarray(r3["state_p"]["z"]))))
        rows.append(dict(check="single_step_z", metric=dzmax, threshold=1e-10,
                         passed=bool(dzmax <= 1e-10)))
        inert = dict(
            x=float(np.max(np.abs(np.asarray(r4["state_p"]["x"])[3] - x[3]))),
            v=float(np.max(np.abs(np.asarray(r4["state_p"]["v"])[3]))),
            w=float(np.max(np.abs(np.asarray(r4["state_p"]["w"])[3]))))
        for kx, val in inert.items():
            rows.append(dict(check="single_step_fourth_inert_" + kx, metric=val,
                             threshold=1e-15, passed=bool(val <= 1e-15)))
        z4 = float(np.asarray(r4["state_p"]["z"])[3])
        zref = z_iso(k, c[3], float(deg["gamma"][3]), 0.15, float(z[3]))
        zrel = abs(z4 - zref) / max(abs(zref), 1e-300)
        rows.append(dict(check="single_step_fourth_iso_z_rel", metric=zrel,
                         threshold=1e-8, passed=bool(zrel <= 1e-8)))
    else:
        rows.append(dict(check="single_step_accepted", metric=0.0, threshold=1.0,
                         passed=False))
    # full 5 ms G3 run: N4 engine on DEG_3P4 and 3-particle engine3_c on projection
    runs_dir = ROOT / "data" / "runs"
    runs_dir.mkdir(parents=True, exist_ok=True)
    g3 = params["grids"][2]
    k_cell = g3["k_max"]
    lims = dict(lim_omega=g3["lim_omega"], lim_lambda=g3["lim_lambda"],
                lim_rel_motion=g3["lim_rel_motion"])
    case4_full = dict(case_id="DEG_3P4", T=0.005, t0=0.0, c=deg["c"],
                      gamma=deg["gamma"], initial_state=deg["initial_state"],
                      u_spec=deg["u_spec"], u_kinks=[], dissipation_enabled=True,
                      pair_order="fwd")
    case3_full = dict(case_id="DEG_3P", T=0.005, t0=0.0, c=deg["c"][:3],
                      gamma=deg["gamma"][:3],
                      initial_state=dict(x=deg["initial_state"]["x"][:3],
                                         v=deg["initial_state"]["v"][:3],
                                         w=deg["initial_state"]["w"][:3],
                                         z=deg["initial_state"]["z"][:3]),
                      u_spec=deg["u_spec"], u_kinks=[], dissipation_enabled=True,
                      pair_order="fwd")
    sN = eN.run_trajectory_c("deg_n4_g3", 3, k_cell, lims, case4_full, pr,
                             label="a009_L1d_N4")
    s3 = e3.run_trajectory_c("deg_n3_g3", 3, k_cell, lims, case3_full, pr,
                             label="a009_L1d_N3fresh")
    rows.append(dict(check="run_n4_status", metric=0.0, threshold=0.0,
                     passed=bool(sN["status"] == "COMPLETED")))
    rows.append(dict(check="run_n3_status", metric=0.0, threshold=0.0,
                     passed=bool(s3["status"] == "COMPLETED")))
    n4 = load_generic_nominal(ROOT / "data" / "runs" / "deg_n4_g3_nominal_states.csv", 4, 9)
    n3 = load_generic_nominal(ROOT / "data" / "runs" / "deg_n3_g3_nominal_states.csv", 3, 9)
    # nominal times identical (exact multiples of k_cell)
    if len(n4["t"]) != len(n3["t"]) or np.max(np.abs(n4["t"] - n3["t"])) > 1e-15:
        rows.append(dict(check="nominal_time_match", metric=1.0, threshold=0.0, passed=False))
    else:
        rows.append(dict(check="nominal_time_match", metric=0.0, threshold=0.0, passed=True))
        for fld in ("x", "v", "w", "z"):
            D = (n4[fld][:, :3] - n3[fld]).reshape(len(n4["t"]), -1)
            rms = tw_rms.plain_rms(D)
            twv = tw_rms.tw_rms_trap(n4["t"], D)
            rows.append(dict(check="n4_vs_n3fresh_rms_" + fld, metric=rms,
                             threshold=TOL[fld], passed=bool(rms <= TOL[fld])))
            rows.append(dict(check="n4_vs_n3fresh_tw_" + fld, metric=twv,
                             threshold=TOL[fld], passed=bool(twv <= TOL[fld])))
        dispx = float(np.max(np.abs(n4["x"][:, 3] - x[3])))
        rows.append(dict(check="fourth_displacement_full", metric=dispx, threshold=1e-15,
                         passed=bool(dispx <= 1e-15)))
        for fld in ("v", "w"):
            val = float(np.max(np.abs(n4[fld][:, 3])))
            rows.append(dict(check="fourth_zero_" + fld, metric=val, threshold=1e-15,
                             passed=bool(val <= 1e-15)))
        z4f = float(n4["z"][-1, 3])
        zreff = z_iso(float(n4["t"][-1]), c[3], float(deg["gamma"][3]), 0.15,
                      float(z[3]))
        zrelf = abs(z4f - zreff) / max(abs(zreff), 1e-300)
        rows.append(dict(check="fourth_iso_z_final_rel", metric=zrelf,
                         threshold=1e-8, passed=bool(zrelf <= 1e-8)))
    # sealed T009 a002 g3 vs fresh N4 run and fresh 3p run
    sealed = load_sealed_nominal(REPO / "runs" / "T009" / "a002" / "data" / "runs"
                                 / "p1_exp5_g3_nominal_states.csv")
    if len(sealed["t"]) == len(n4["t"]) and np.max(np.abs(sealed["t"] - n4["t"])) <= 1e-15:
        rows.append(dict(check="sealed_time_match", metric=0.0, threshold=0.0, passed=True))
        for fld in ("x", "v", "w", "z"):
            D = (n4[fld][:, :3] - sealed[fld]).reshape(len(n4["t"]), -1)
            rms = tw_rms.plain_rms(D)
            twv = tw_rms.tw_rms_trap(n4["t"], D)
            rows.append(dict(check="n4_vs_sealed_g3_rms_" + fld, metric=rms,
                             threshold=TOL[fld], passed=bool(rms <= TOL[fld])))
            rows.append(dict(check="n4_vs_sealed_g3_tw_" + fld, metric=twv,
                             threshold=TOL[fld], passed=bool(twv <= TOL[fld])))
            D3 = (n3[fld] - sealed[fld]).reshape(len(n3["t"]), -1)
            rms3 = tw_rms.plain_rms(D3)
            rows.append(dict(check="n3fresh_vs_sealed_g3_rms_" + fld, metric=rms3,
                             threshold=TOL[fld], passed=bool(rms3 <= TOL[fld])))
    else:
        rows.append(dict(check="sealed_time_match", metric=1.0, threshold=0.0, passed=False))
    write_csv_x("data/l1_degeneracy.csv", list(rows[0].keys()), rows)
    return rows, sN, s3


def case_c3(c):
    return np.asarray(c, float)[:3]


def main():
    params = load_params()
    rows_a = layer1a(params)
    rows_b, meta_b = layer1b(params)
    rows_c, rows_po = layer1c(params)
    rows_d, sN, s3 = layer1d(params)
    all_rows = []
    for r in rows_a:
        all_rows.append(bool(r["passed"]))
    for r in rows_b:
        all_rows.append(bool(r["omega_pass"]))
        all_rows.append(bool(r["lambda_pass"]))
        all_rows.append(bool(r["neighbors_ok"]))
    for r in rows_c:
        all_rows.append(bool(r["passed"]))
    for r in rows_po:
        all_rows.append(bool(r["passed"]))
    for r in rows_d:
        all_rows.append(bool(r["passed"]))
    n_total = len(all_rows)
    n_fail = sum(1 for x in all_rows if not x)
    summ = dict(task="T010", attempt="a009", part="Layer 1 validation",
                checks_total=n_total, checks_failed=n_fail,
                failed=[i for i, x in enumerate(all_rows) if not x],
                bounds_meta=meta_b,
                runs=dict(deg_n4=sN["status"], deg_n3fresh=s3["status"],
                          deg_n4_substeps=sN["n_substeps"], deg_n3_substeps=s3["n_substeps"],
                          deg_n4_wall=sN["wall_time_s"], deg_n3_wall=s3["wall_time_s"]),
                files=["data/l1_static.csv", "data/l1_bounds.csv",
                       "data/l1_singlestep.csv", "data/l1_pairorder.csv",
                       "data/l1_degeneracy.csv"])
    write_json_x("data/l1_summary.json", summ)
    print("L1_DONE checks", n_total, "failed", n_fail)
    for tag, rows in (("static", rows_a), ("single", rows_c), ("pairorder", rows_po),
                      ("degen", rows_d)):
        for r in rows:
            if not r["passed"]:
                print("FAIL", tag, {k: r[k] for k in list(r)[:6]})
    for r in rows_b:
        if not (r["omega_pass"] and r["lambda_pass"] and r["neighbors_ok"]):
            print("FAIL bound", r)
    print("BOUNDS worst omega_full/loc %.4f rho/loc %.6f hess_fd %.2e" % (
        meta_b["worst_omega_full_over_loc"], meta_b["worst_rho_over_loc"],
        meta_b["hessian_fd_rel_err"]))
    print("DEG runs N4", sN["status"], sN["n_substeps"], "wall %.2f" % sN["wall_time_s"],
          "N3fresh", s3["status"], s3["n_substeps"], "wall %.2f" % s3["wall_time_s"])
    for r in rows_d:
        print("DEG", r["check"], "%.3e" % r["metric"], r["passed"])
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
