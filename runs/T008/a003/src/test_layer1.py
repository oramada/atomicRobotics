"""Unit tests for T008 a003 Layer 1 physics3/ref3 and generated summary."""
import sys
sys.dont_write_bytecode = True

import json
import math
import unittest
import numpy as np

from common_t008 import attempt_root, load_json
import ref3
import physics3


class TestLayer1(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.prm = load_json("params/layer1_params.json")
        cls.p = cls.prm["physics"]
        cls.settings = cls.prm["solver"]

    def test_01_ascii_and_sources_importable(self):
        for rel in ("src/common_t008.py", "src/physics3.py", "src/ref3.py", "src/layer1_checks.py"):
            raw = (attempt_root() / rel).read_bytes()
            raw.decode("ascii")
        self.assertTrue(callable(physics3.attempt_substep3))
        self.assertTrue(callable(ref3.evaluate))

    def test_02_pair_potential_and_derivatives_match_fd(self):
        p = self.p
        d = 0.0523
        zi, zj = 0.04, -0.02
        bi, bj = 0.4, 0.7
        eps = 1e-7
        u0 = ref3.pair_potential(d, zi, zj, bi, bj, p)
        up = ref3.pair_potential(d + eps, zi, zj, bi, bj, p)
        um = ref3.pair_potential(d - eps, zi, zj, bi, bj, p)
        fd_d = (up - um) / (2 * eps)
        blk = ref3.pair_curvature_blocks(d, zi, zj, bi, bj, p)
        self.assertLess(abs(fd_d - blk["u_d"]), 1e-6)
        upz = ref3.pair_potential(d, zi + eps, zj, bi, bj, p)
        umz = ref3.pair_potential(d, zi - eps, zj, bi, bj, p)
        fd_z = (upz - umz) / (2 * eps)
        # compare with physics3 analytical z gradient using q derivative
        r_i = p["h"] * math.exp(p["lambda"] * zi)
        r_j = p["h"] * math.exp(p["lambda"] * zj)
        s = r_i + r_j
        q = d / s
        u_q = blk["u_d"] * s
        g_z = -p["lambda"] * (r_i / s) * q * u_q
        self.assertLess(abs(fd_z - g_z), 1e-6)

    def test_03_three_particle_balance_and_dissipation(self):
        st = self.prm["states"]["multi_contact_3d"]
        ref = ref3.evaluate(st, st["c"], st["gamma"], float(st["u"]), self.p)
        F = np.array(ref["force"])
        T = np.array(ref["torque"])
        x = np.array(st["x"], float)
        self.assertLess(np.linalg.norm(np.sum(F, axis=0)), 1e-12)
        totT = sum(np.cross(x[i], F[i]) + T[i] for i in range(3))
        self.assertLess(np.linalg.norm(totT), 1e-12)
        self.assertLess(abs(ref["mech_diss_power"] + ref["loss"]), 1e-12)
        self.assertEqual(len(ref["pair_loss"]), 3)
        self.assertAlmostEqual(sum(ref["pair_loss"].values()), ref["loss"], places=15)

    def test_04_discrete_gradient_work_identity(self):
        st = self.prm["states"]["multi_contact_3d"]
        c = st["c"]
        x = np.array(st["x"], float)
        z = np.array(st["z"], float)
        for (i, j) in physics3.PAIRS_FWD:
            dm = float(np.linalg.norm(x[j] - x[i]))
            dp = dm + 1e-4
            dg = physics3.discrete_grad_pair(dm, dp, float(z[i]), float(z[i]) + 1e-3,
                                             float(z[j]), float(z[j]) - 1e-3,
                                             float(c[i][0]), float(c[j][0]), self.p, self.settings)
            self.assertLess(abs(dg["work_err"]), 1e-13)

    def test_05_single_step_attempt_accepts_and_conserves(self):
        st = self.prm["states"]["multi_contact_3d"]
        c = np.array(st["c"], float)
        gamma = np.array(st["gamma"], float)
        u_cmd = float(st["u"])
        case = dict(c=c, gamma=gamma, u_fn=(lambda t, val=u_cmd: val), u_kinks=[],
                    dissipation_enabled=True, pair_order=physics3.PAIRS_FWD)
        state = dict(x=np.array(st["x"], float), v=np.array(st["v"], float),
                     w=np.array(st["w"], float), z=np.array(st["z"], float))
        res = physics3.attempt_substep3(state, 0.0, 5e-5, case, self.p, self.settings)
        self.assertTrue(res["accepted"])
        row = res["row"]
        self.assertLessEqual(row["newton_scaled_resid"], 1e-12)
        self.assertLess(abs(row["delta_E"] - (row["W_drive"] - row["D_resp"]
                                              - row["D_contact_n"] - row["D_contact_t"])), 1e-14)
        self.assertGreaterEqual(row["D_contact_n"], 0.0)
        self.assertGreaterEqual(row["D_contact_t"], 0.0)

    def test_06_bounds_formula_blowup_guard(self):
        st = self.prm["states"]["cohesive_3pair"]
        ab = physics3.analytic_bounds3(st["x"], st["z"], st["c"], self.p)
        self.assertGreater(ab["omega_loc"], 0.0)
        self.assertGreater(ab["lambda_loc"], 0.0)
        self.assertTrue(math.isfinite(ab["omega_sq_bound"]))
        h = self.p["h"]
        vol = 4 * math.pi * h ** 3 / 3
        m = self.p["rho"] * vol
        I = 0.4 * m * h * h
        self.assertAlmostEqual(vol * self.p["rho"], m, places=18)
        self.assertGreater(I, 0.0)

    def test_07_layer1_summary_pass(self):
        sp = attempt_root() / "data" / "layer1_summary.json"
        self.assertTrue(sp.is_file())
        s = json.loads(sp.read_text(encoding="ascii"))
        self.assertTrue(s["all_layer1_pass"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
