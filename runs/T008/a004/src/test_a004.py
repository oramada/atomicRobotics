"""Unit and regression tests for T008 a004 Layer 2 engine and parameters."""
import sys
sys.dont_write_bytecode = True

import copy
import hashlib
import json
import math
import os
import tempfile
import unittest
from pathlib import Path

import numpy as np

from common_t008 import attempt_root, load_json
import engine3_c as eng
import physics3


def aucase(params, cid):
    return copy.deepcopy(params["cases"][cid])


class TestA004(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.params = load_json("params/experiment_params.json")
        cls.pr = dict(physics=cls.params["physics"], solver=cls.params["solver"],
                      common_solver=cls.params["common_solver"])

    def test_01_ascii_sources_importable(self):
        for rel in ("src/common_t008.py", "src/physics3.py", "src/ref3.py",
                    "src/engine3_c.py", "src/experiment_defs.py",
                    "params/experiment_params.json"):
            raw = (attempt_root() / rel).read_bytes()
            raw.decode("ascii")
            if rel.endswith(".py"):
                compile(raw.decode("ascii"), rel, "exec")
        self.assertTrue(callable(eng.run_trajectory_c))
        self.assertTrue(callable(physics3.attempt_substep3))

    def test_02_experiment_params_legality_and_plan(self):
        p = self.params
        self.assertEqual(len(p["grids"]), 3)
        self.assertEqual(p["n_formal_runs"], 30)
        self.assertEqual(p["n_invariance_runs"], 8)
        self.assertEqual(len(p["run_plan"]), 38)
        h = p["physics"]["h"]
        for cid, c in p["cases"].items():
            st = c["initial_state"]
            x = np.array(st["x"], float)
            self.assertEqual(x.shape, (3, 3))
            for i in range(3):
                for j in range(i + 1, 3):
                    d = float(np.linalg.norm(x[j] - x[i]))
                    self.assertGreater(d, 1.4 * h, cid)
            for row in c["c"]:
                self.assertTrue(0.0 <= row[0] <= 1.0)
                self.assertTrue(0.0 <= row[1] <= 1.0)
                self.assertTrue(0.25 <= row[2] <= 4.0)
                self.assertTrue(0.5 <= row[3] <= 2.0)
            for z in st["z"]:
                self.assertLess(abs(z), 1.0)
            if c["u_spec"]["type"] == "const":
                self.assertLessEqual(abs(c["u_spec"]["value"]), 1.0)
            else:
                self.assertEqual(c["u_spec"]["type"], "ramp_hold")
                self.assertLessEqual(abs(c["u_spec"]["u_max"]), 1.0)
                self.assertLessEqual(abs(c["u_spec"]["slew"]), 8.0)
            for g in p["grids"]:
                n = (c["T"] - c["t0"]) / g["k_max"]
                self.assertLess(abs(n - round(n)), 1e-9, (cid, g["grid"]))
            self.assertEqual(len(c["gamma"]), 3)
        self.assertIn("exp1_enter", p["cases"])
        self.assertIn("exp1_drive_near", p["cases"])
        self.assertIn("exp5_friction_spin", p["cases"])
        self.assertEqual(len(p["invariance"]["permutations"]), 6)

    def test_03_u_function_and_event_classification(self):
        fn = eng.make_u_fn({"type": "ramp_hold", "u_max": 0.6, "slew": 6.0, "t_kink": 0.1})
        self.assertAlmostEqual(fn(-0.01), 0.0)
        self.assertAlmostEqual(fn(0.0), 0.0)
        self.assertAlmostEqual(fn(0.05), 0.3)
        self.assertAlmostEqual(fn(0.1), 0.6)
        self.assertAlmostEqual(fn(0.3), 0.6)
        fc = eng.make_u_fn({"type": "const", "value": -0.25})
        self.assertAlmostEqual(fc(0.0), -0.25)
        self.assertAlmostEqual(fc(1.0), -0.25)
        self.assertEqual(eng.classify_event("contact", (False, True, True))[1], "contact_entry")
        self.assertEqual(eng.classify_event("contact", (True, False, False))[1], "contact_exit")
        self.assertEqual(eng.classify_event("contact", (True, False, True))[1],
                         "contact_stage_excursion")
        self.assertEqual(eng.classify_event("cutoff", (False, True, True))[1], "cutoff_entry")
        self.assertEqual(eng.classify_event("cutoff", (True, True, False))[1], "cutoff_exit")
        # synthetic linear 3-particle state relative motion helpers
        st = dict(x=np.array([[0.0, 0.0, 0.0], [0.05, 0.0, 0.0], [0.0, 0.05, 0.0]]),
                  v=np.array([[0.1, 0.0, 0.0], [0.0, 0.2, 0.0], [0.0, 0.0, 0.0]]),
                  w=np.zeros((3, 3)), z=np.zeros(3))
        self.assertAlmostEqual(eng.max_rel_speed_pairs(st), math.hypot(0.1, 0.2))

    def test_04_engine_smoke_one_cell_writes_outputs(self):
        p = self.params
        grid = p["grids"][0]
        lims = dict(lim_omega=grid["lim_omega"], lim_lambda=grid["lim_lambda"],
                    lim_rel_motion=grid["lim_rel_motion"])
        cj = aucase(p, "exp2_symmetric_squeeze")
        cj["T"] = float(grid["k_max"])
        cj["t0"] = 0.0
        tmp = Path(tempfile.mkdtemp(prefix="test_smoke_", dir=str(attempt_root() / "data")))
        old = os.environ.get("T008_ATTEMPT_ROOT")
        os.environ["T008_ATTEMPT_ROOT"] = str(tmp)
        try:
            s = eng.run_trajectory_c("smoke_one_cell", 1, grid["k_max"], lims, cj, self.pr,
                                     label="unit smoke")
        finally:
            if old is None:
                os.environ.pop("T008_ATTEMPT_ROOT", None)
            else:
                os.environ["T008_ATTEMPT_ROOT"] = old
        self.assertEqual(s["status"], "COMPLETED", s.get("failure_detail"))
        self.assertEqual(s["n_cells_completed"], 1)
        self.assertGreaterEqual(s["n_substeps"], 1)
        self.assertIn("max_nf_depth_attempted", s["stats"])
        self.assertIn("max_nf_depth_accepted", s["stats"])
        self.assertIn("n_newton_bisect_splits", s["stats"])
        self.assertLessEqual(s["max_newton_scaled_resid"], 1e-12)
        self.assertLessEqual(s["max_k_omega"], lims["lim_omega"] * (1.0 + 1e-12))
        self.assertLessEqual(s["max_k_lambda"], lims["lim_lambda"] * (1.0 + 1e-12))
        norm_gap = abs(s["ledger_identity_gap"]) / (1.0 + s["total_abs_work"])
        self.assertLessEqual(norm_gap, 1e-10)
        base = tmp / "data" / "runs" / "smoke_one_cell"
        for suffix in ("_substeps.csv", "_trajectory.csv", "_nominal_states.csv",
                       "_cells.csv", "_rejected.csv", "_events.json", "_summary_core.json",
                       "_newton_failures.json", "_splits.json"):
            self.assertTrue(Path(str(base) + suffix).is_file(), suffix)
        for rel in ("_substeps.csv", "_trajectory.csv", "_nominal_states.csv", "_cells.csv"):
            txt = Path(str(base) + rel).read_text(encoding="ascii")
            self.assertNotIn("np.float64(", txt)
            self.assertNotIn("np.bool_(", txt)

    def test_05_regression_max_nf_depth_attempted(self):
        p = self.params
        grid = p["grids"][0]
        lims = dict(lim_omega=1e9, lim_lambda=1e9, lim_rel_motion=1e9)
        cj = aucase(p, "exp2_symmetric_squeeze")
        cj["T"] = float(grid["k_max"])
        cj["t0"] = 0.0
        calls = [0]

        def fail_once(state, t, k, case, pp, settings):
            calls[0] += 1
            if calls[0] == 1:
                return dict(accepted=False, kind="newton_failure", newton_reason="stub_fail",
                            n_iter=0, scaled_resid=1.0, q_pre=1.0)
            return physics3.attempt_substep3(state, t, k, case, pp, settings)

        s1 = eng.run_trajectory_c("stub_once", 1, grid["k_max"], lims, cj, self.pr,
                                  attempt_fn=fail_once, save_csv=False)
        self.assertEqual(s1["status"], "COMPLETED")
        self.assertEqual(s1["stats"]["n_newton_fail_candidates"], 1)
        self.assertEqual(s1["stats"]["n_newton_bisect_splits"], 1)
        self.assertEqual(s1["stats"]["max_nf_depth_attempted"], 1)
        self.assertEqual(s1["stats"]["max_nf_depth_accepted"], 1)
        self.assertEqual(s1["stats"]["max_nf_depth_failed_candidate"], 0)
        self.assertGreaterEqual(s1["n_substeps"], 2)

        def fail_always(state, t, k, case, pp, settings):
            return dict(accepted=False, kind="newton_failure", newton_reason="stub_fail",
                        n_iter=0, scaled_resid=1.0, q_pre=1.0)

        s2 = eng.run_trajectory_c("stub_always", 1, grid["k_max"], lims, cj, self.pr,
                                  attempt_fn=fail_always, save_csv=False)
        self.assertEqual(s2["status"], "FAILED")
        self.assertEqual(s2["failure_reason"], "numerical_fault_newton_after_16_extra_bisections")
        self.assertEqual(s2["stats"]["max_nf_depth_attempted"], 16)
        self.assertEqual(s2["stats"]["max_nf_depth_accepted"], 0)
        self.assertEqual(s2["stats"]["n_newton_bisect_splits"], 16)
        self.assertEqual(s2["stats"]["n_newton_fail_candidates"], 17)
        self.assertEqual(s2["stats"]["n_terminal_newton_faults"], 1)

    def test_06_pre_screen_bisection_fault(self):
        p = self.params
        grid = p["grids"][0]
        lims = dict(lim_omega=1e-12, lim_lambda=1e-12, lim_rel_motion=1e-12)
        cj = aucase(p, "exp2_symmetric_squeeze")
        cj["T"] = float(grid["k_max"])
        cj["t0"] = 0.0
        s = eng.run_trajectory_c("prescreen_fault", 1, grid["k_max"], lims, cj, self.pr,
                                 save_csv=False)
        self.assertEqual(s["status"], "FAILED")
        self.assertEqual(s["failure_reason"], "local_screen_fault_at_min_substep")
        self.assertEqual(s["stats"]["n_solve_calls"], 0)
        self.assertEqual(s["stats"]["max_scr_depth_attempted"], 20)
        self.assertGreater(s["stats"]["n_pre_screen_rejects"], 20)

    def test_07_argument_and_ascii_guards(self):
        p = self.params
        grid = p["grids"][0]
        lims = dict(lim_omega=grid["lim_omega"], lim_lambda=grid["lim_lambda"],
                    lim_rel_motion=grid["lim_rel_motion"])
        cj = aucase(p, "exp2_symmetric_squeeze")
        cj["T"] = float(2 * grid["k_max"])
        bad = copy.deepcopy(self.pr)
        bad["solver"]["newton_tol"] = 1e-8
        with self.assertRaises(RuntimeError):
            eng.run_trajectory_c("bad_tol", 1, grid["k_max"], lims, cj, bad, save_csv=False)
        cj2 = copy.deepcopy(cj)
        cj2["T"] = float(1.5 * grid["k_max"])
        with self.assertRaises(ValueError):
            eng.run_trajectory_c("bad_T", 1, grid["k_max"], lims, cj2, self.pr, save_csv=False)


if __name__ == "__main__":
    unittest.main(verbosity=2)
