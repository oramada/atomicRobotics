"""Pre-freeze isolated control-flow smoke test for a004 engine_abc.py using a synthetic stub.

NEVER calls T006 physics, NEVER writes into runs/T007/a004/data (sets T007_A004_ROOT to an
external OS temporary directory and deletes it after passing). Verifies plumbing only.
"""
import sys
sys.dont_write_bytecode = True

import csv
import math
import os
import shutil
import tempfile
from pathlib import Path

import numpy as np

SRC_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SRC_DIR))
A004_DIR = SRC_DIR.parent
import common_a004 as ca  # noqa: E402
import engine_abc as ea  # noqa: E402
import time_grid_bounds as tb_real  # noqa: E402

ALL_SUB_KEYS = ea.SUB_FIELDS_BASE


def clean_sub_row(t_start, k, q_pre, q_stage, q_post, k_omega=0.05, k_lambda=0.05, iters=2, resid=1e-14):
    row = {kk: 0.0 for kk in ALL_SUB_KEYS}
    row.update(t_start=t_start, t_end=t_start + k, k=k, dt_nom=k,
               q_pre=q_pre, q_stage=q_stage, q_post=q_post,
               d_pre=0.06, d_stage=0.06, d_post=0.06,
               E_pre=1.0, E_post=1.0, delta_E=0.0, W_drive=0.0, D_resp=0.0,
               D_contact_n=0.0, D_contact_t=0.0, D_contact_total=0.0, R_disc=0.0,
               work_scale=1.0, newton_iters=iters, newton_scaled_resid=resid,
               k_omega=k_omega, k_lambda=k_lambda, pred_rel_motion=1e-6, actual_rel_motion=1e-6,
               Lx_pre=0.0, Ly_pre=0.0, Lz_pre=0.0, Lx_post=0.0, Ly_post=0.0, Lz_post=0.0,
               Px_pre=0.0, Py_pre=0.0, Pz_pre=0.0, Px_post=0.0, Py_post=0.0, Pz_post=0.0)
    return row


class StubDG:
    def __init__(self, behavior):
        self.behavior = behavior

    def make_runtime_case(self, case_j, dt_nom):
        out = dict(case_j)
        out["u_fn"] = lambda t: 0.0
        out["dt_nom_current"] = dt_nom
        return out

    def stage_q_from_arrays(self, x0, x1, z0, z1, p):
        return float(np.linalg.norm(np.asarray(x1, float) - np.asarray(x0, float))) / 0.05

    def stage_q_from_state(self, st, p):
        return self.stage_q_from_arrays(st["x"][0], st["x"][1], st["z"][0], st["z"][1], p)

    def node_quantities(self, x0, x1, v0, v1, w0, w1, z0, z1, c, p):
        e = 0.5 * (float(np.dot(v0, v0)) + float(np.dot(v1, v1)))
        return dict(ke_tr=e, ke_sp=0.0, w_pot=0.0, u_pair=0.0, e_tot=e,
                    P=np.zeros(3), L_tot=np.zeros(3))

    def _initial_node_row(self, t, st, c, p):
        r = dict(sub_index=0, t=repr(float(t)))
        for pi in range(2):
            for k in range(3):
                r[f"x{pi}_{k}"] = repr(float(st["x"][pi][k]))
                r[f"v{pi}_{k}"] = repr(float(st["v"][pi][k]))
                r[f"w{pi}_{k}"] = repr(float(st["w"][pi][k]))
        r.update(z0=repr(float(st["z"][0])), z1=repr(float(st["z"][1])), ke_tr="0.0", ke_sp="0.0",
                 W="0.0", U_pair="0.0", E_tot="1.0", q=repr(self.stage_q_from_state(st, p)), d="0.06",
                 Px="0.0", Py="0.0", Pz="0.0", Lx="0.0", Ly="0.0", Lz="0.0")
        return r

    def attempt_substep(self, state_m, t_start, k, case, p, settings):
        return self.behavior(self, state_m, t_start, k, case, p, settings)


def make_state_p(st, k, v_step=0.01):
    x0 = np.asarray(st["x"][0], float)
    x1 = np.asarray(st["x"][1], float)
    dx = np.array([k * v_step, 0.0, 0.0])
    return dict(x=[x0 + dx, x1 + dx], v=[np.asarray(st["v"][0], float), np.asarray(st["v"][1], float)],
                w=[np.asarray(st["w"][0], float), np.asarray(st["w"][1], float)], z=[st["z"][0], st["z"][1]])


def ok_resp(dg, st, t_start, k, p, switch=False):
    st_p = make_state_p(st, k)
    q_pre = dg.stage_q_from_state(st, p)
    q_post = q_pre + (0.01 if switch else 0.0)
    q_stage = 0.5 * (q_pre + q_post)
    if switch:
        q_stage = 0.5 if q_pre >= 1.0 else 1.5  # ensure flags disagree for switch test
    row = clean_sub_row(t_start, k, q_pre, q_stage, q_post)
    return dict(accepted=True, state_p=st_p, row=row, k=k, t_start=t_start,
                reasons=["contact_switch"] if switch else [],
                contact_flags=(q_pre < 1.0, q_stage < 1.0, q_post < 1.0), cutoff_flags=(False, False, False),
                q_pre=q_pre, q_stage=q_stage, q_post=q_post)


def nf_resp(k, t_start, q_pre=1.2):
    return dict(accepted=False, kind="newton_failure", newton_reason="linesearch_failed",
                n_iter=3, scaled_resid=1e-3, k=k, t_start=t_start, q_pre=q_pre)


def domain_resp(k, t_start, q_pre=1.0):
    return dict(accepted=False, kind="core_separation_fault", k=k, t_start=t_start,
                q_pre=q_pre, d_plus=0.03, d_mid=0.03)


def make_case(t0=0.0, T=0.004):
    st0 = dict(x=[[0.0, 0.0, 0.0], [0.06, 0.0, 0.0]], v=[[0.01, 0.0, 0.0], [0.01, 0.0, 0.0]],
               w=[[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], z=[0.0, 0.0])
    return dict(id="stub_case", t0=t0, T=T, c=[[0.5, 0.8, 1.5, 2.0], [0.5, 0.8, 1.5, 2.0]],
                gamma=[1.0, 1.0], u_kinks=[], u_max_abs_bound=0.0, dissipation_enabled=True,
                initial_state=st0, initial_d=0.06, initial_q=1.2)


def read_csv(p):
    with open(p, "r", encoding="ascii", newline="") as fh:
        return list(csv.DictReader(fh))


def assert_chain(tmp, run_id, core):
    sub = read_csv(tmp / "data" / "runs" / f"{run_id}_substeps.csv")
    prev = 0.0
    for sr in sub:
        assert abs(float(sr["t_start"]) - prev) <= 1e-12, "chain gap"
        prev = float(sr["t_end"])
    assert abs(prev - core["t_reached"]) <= 1e-12, (prev, core["t_reached"])


def main():
    tmp = Path(tempfile.mkdtemp(prefix="t007_a004_smoke_")).resolve()
    a004_data_before = sorted(p.name for p in (A004_DIR / "data").iterdir()) if (A004_DIR / "data").exists() else []
    old_env = os.environ.get("T007_A004_ROOT")
    orig_bounds = ea.tb.analytic_bounds
    try:
        os.environ["T007_A004_ROOT"] = str(tmp)
        (tmp / "params").mkdir(parents=True)
        shutil.copyfile(A004_DIR / "params" / "a004_params.json", tmp / "params" / "a004_params.json")
        a004p = ca.load_a004_params()
        pr = dict(physics=dict(h=0.025, rho=8.0, K=20000.0, Gamma=0.25, delta=0.2, lam=0.12, **{"lambda": 0.12},
                              mu=0.65, epsilon=0.005),
                  solver=dict(newton_tol=1e-12, event_max_depth=10))

        # Scenario 1: Scheme A immediate abort on Newton failure, 1 solve call only
        s1_calls = []
        def beh1(dg, st, t, k, case, p, settings):
            s1_calls.append((t, k))
            return nf_resp(k, t)
        a1 = ea.run_trajectory_scheme("A", "stub_case", 1, 0.001, None, make_case(), pr, a004p, StubDG(beh1))
        assert a1["status"] == "FAILED" and a1["failure_reason"] == "newton_failure", a1["status"]
        assert a1["stats"]["n_solve_calls"] == 1 and a1["stats"]["n_newton_bisect_splits"] == 0
        assert a1["stats"]["n_newton_fail_candidates"] == 1 and len(s1_calls) == 1
        assert math.isfinite(a1["wall_time_s"]) and (tmp / "data/runs/A_stub_case_g1_summary_core.json").is_file()
        print("Scenario 1 PASS: Scheme A immediate abort on Newton failure (1 solve, 0 bisections)")

        # Scenario 2: Scheme B always-fails -> 16 extra bisections cap on left spine (17 calls)
        def beh2(dg, st, t, k, case, p, settings):
            return nf_resp(k, t)
        b2 = ea.run_trajectory_scheme("B", "stub_case", 1, 0.001, None, make_case(), pr, a004p, StubDG(beh2))
        assert b2["status"] == "FAILED" and b2["failure_reason"] == "numerical_fault_newton_after_16_extra_bisections"
        assert b2["stats"]["n_solve_calls"] == 17 and b2["stats"]["n_newton_bisect_splits"] == 16, b2["stats"]["n_solve_calls"]
        rej2 = read_csv(tmp / "data/runs/B_stub_case_g1_rejected.csv")
        nf16 = [r for r in rej2 if r["reject_stage"] == "newton_failure" and int(r["nf_depth"]) == 16]
        assert len(nf16) == 1 and nf16[0] == rej2[-1]
        assert abs(float(nf16[0]["k"]) - 0.001 / (2 ** 16)) <= 1e-20
        assert_chain(tmp, "B_stub_case_g1", b2)
        print("Scenario 2 PASS: Scheme B 16-bisection cap -> terminal fault after 17 left-spine solves")

        # Scenario 3: Scheme B recovers via real half-steps; Scheme A still fails immediately
        def beh3(dg, st, t, k, case, p, settings):
            return nf_resp(k, t) if k >= 0.0005 - 1e-20 else ok_resp(dg, st, t, k, p)
        a3 = ea.run_trajectory_scheme("A", "stub_case", 2, 0.001, None, make_case(), pr, a004p, StubDG(beh3))
        assert a3["status"] == "FAILED" and a3["stats"]["n_solve_calls"] == 1
        b3 = ea.run_trajectory_scheme("B", "stub_case", 2, 0.001, None, make_case(), pr, a004p, StubDG(beh3))
        assert b3["status"] == "COMPLETED" and b3["n_substeps"] == 16, (b3["status"], b3["n_substeps"])
        assert b3["stats"]["n_newton_bisect_splits"] == 12 and b3["stats"]["n_cells_recovered_from_newton_failure"] == 4
        assert_chain(tmp, "B_stub_case_g2", b3)
        print("Scenario 3 PASS: Scheme B recovers with 16 real quarter-step leaves over 4 cells; A aborts")

        # Scenario 4: non-Newton domain fault aborts immediately for both A and B
        def beh4(dg, st, t, k, case, p, settings):
            return domain_resp(k, t)
        for sch in ("A", "B"):
            r4 = ea.run_trajectory_scheme(sch, "stub_case", 3, 0.001, None, make_case(), pr, a004p, StubDG(beh4))
            assert r4["status"] == "FAILED" and r4["failure_reason"] == "core_separation_fault"
            assert r4["stats"]["n_solve_calls"] == 1 and r4["stats"]["n_newton_bisect_splits"] == 0
        print("Scenario 4 PASS: non-Newton domain fault immediate abort without bisection in A and B")

        # Scenario 5: switch split increases ev_depth independently of nf_depth
        def beh5(dg, st, t, k, case, p, settings):
            return ok_resp(dg, st, t, k, p, switch=(k > 0.000125 + 1e-20))
        b5 = ea.run_trajectory_scheme("B", "stub_case", 4, 0.001, None, make_case(), pr, a004p, StubDG(beh5))
        assert b5["status"] == "COMPLETED", b5["status"]
        sub5 = read_csv(tmp / "data/runs/B_stub_case_g4_substeps.csv")
        assert max(int(r["ev_depth"]) for r in sub5) == 3, set(int(r["ev_depth"]) for r in sub5)
        assert all(int(r["nf_depth"]) == 0 for r in sub5)
        assert_chain(tmp, "B_stub_case_g4", b5)
        print("Scenario 5 PASS: switch split uses ev_depth (max 3) independently of nf_depth (all 0)")

        # Scenario 6: Scheme C pre-screen reject/bisect then pass; post-screen min-step floor fault
        lims_c = dict(lim_omega=0.2, lim_lambda=0.2, lim_rel_motion=0.0025)
        call_ct = {"n": 0}
        def fake_bounds_pass_after_two(x0, x1, z0, z1, c, p, b0, b1):
            call_ct["n"] += 1
            om = 1e6 if call_ct["n"] <= 2 else 1.0
            return dict(omega_loc=om, lambda_loc=1.0, q=1.2)
        ea.tb.analytic_bounds = fake_bounds_pass_after_two
        def beh6c(dg, st, t, k, case, p, settings):
            r = ok_resp(dg, st, t, k, p, switch=False)
            r["row"]["k_omega"] = 0.05
            r["row"]["k_lambda"] = 0.05
            return r
        c6a = ea.run_trajectory_scheme("C", "stub_case", 1, 0.001, lims_c, make_case(T=0.002), pr, a004p, StubDG(beh6c))
        assert c6a["status"] == "COMPLETED" and c6a["stats"]["n_pre_screen_rejects"] == 2, (c6a["status"], c6a["stats"])
        assert_chain(tmp, "C_stub_case_g1", c6a)
        print("Scenario 6a PASS: Scheme C pre-screen reject and bisection path works")

        ea.tb.analytic_bounds = lambda *args, **kw: dict(omega_loc=1e12, lambda_loc=1e6, q=1.2)
        c6b = ea.run_trajectory_scheme("C", "stub_case", 2, 0.001, lims_c, make_case(T=0.002), pr, a004p, StubDG(beh6c))
        assert c6b["status"] == "FAILED" and c6b["failure_reason"] == "local_screen_fault_at_min_substep", c6b["failure_reason"]
        assert c6b["stats"]["n_pre_screen_rejects"] >= 20
        print("Scenario 6b PASS: Scheme C persistent screen failure reaches k_min_floor fault cleanly")

        ea.tb.analytic_bounds = orig_bounds
        assert sorted(p.name for p in (A004_DIR / "data").iterdir()) == a004_data_before, "smoke wrote into a004/data!"
        print("ALL SMOKE SCENARIOS PASSED (zero files written into a004/data).")
        return 0
    finally:
        ea.tb.analytic_bounds = orig_bounds
        if old_env is None:
            os.environ.pop("T007_A004_ROOT", None)
        else:
            os.environ["T007_A004_ROOT"] = old_env
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    raise SystemExit(main())
