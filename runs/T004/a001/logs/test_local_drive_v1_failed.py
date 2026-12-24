"""T004 local-drive regression tests (diagnostic; not a production solver test)."""
import os
import unittest

import numpy as np

import local_drive as ld

HERE = os.path.dirname(os.path.abspath(__file__))
ATTEMPT = os.path.abspath(os.path.join(HERE, ".."))
PARAMS = ld.load_params(os.path.join(ATTEMPT, "params", "t004_params.json"))
PHYS = PARAMS["physics"]
VOL = 4.0 * np.pi * PHYS["h"] ** 3 / 3.0
T = float(PARAMS["time"]["final_time"])


def single_kernel(z, u):
    x = np.zeros((1, 3))
    c = ld.c_matrix(1, PARAMS["material_defaults"])
    return ld.kernel(x, np.array([z]), c, u, 1.0, PHYS)


def run(name, dt):
    cfg = PARAMS["cases"][name]
    n = int(round(T / dt))
    rows, clip_events, clip_total = ld.run_case(name, cfg, PARAMS, dt, n, VOL)
    arr = ld.as_arrays(rows)
    w = ld.simpson(arr["power"], dt)
    d = ld.simpson(arr["diss"], dt)
    loss = ld.simpson(arr["loss"], dt)
    r = float(arr["energy"][-1] - arr["energy"][0] - w + d + loss)
    return arr, r, clip_events


class LocalDrive(unittest.TestCase):
    def test_static_sign_and_saturation(self):
        z0 = single_kernel(0.0, 0.0)
        self.assertAlmostEqual(float(z0["rate"][0]), 0.0, delta=1e-15)
        self.assertAlmostEqual(float(z0["power"]), 0.0, delta=1e-15)
        self.assertAlmostEqual(float(z0["energy"]), 0.0, delta=1e-15)

        plus = single_kernel(0.0, 1.0)
        minus = single_kernel(0.0, -1.0)
        self.assertAlmostEqual(float(plus["rate"][0]), 1.0, delta=1e-12)
        self.assertAlmostEqual(float(minus["rate"][0]), -1.0, delta=1e-12)
        self.assertAlmostEqual(float(plus["power"]), VOL, delta=1e-12)
        self.assertAlmostEqual(float(minus["power"]), VOL, delta=1e-12)

        self.assertAlmostEqual(float(single_kernel(1.0, 1.0)["rate"][0]), 0.0, delta=1e-12)
        self.assertAlmostEqual(float(single_kernel(1.0, 1.0)["power"]), 0.0, delta=1e-12)
        self.assertAlmostEqual(float(single_kernel(-1.0, -1.0)["rate"][0]), 0.0, delta=1e-12)
        self.assertAlmostEqual(float(single_kernel(1.0, -1.0)["rate"][0]), -2.0, delta=1e-12)
        self.assertAlmostEqual(float(single_kernel(-1.0, 1.0)["rate"][0]), 2.0, delta=1e-12)

    def test_input_bounds_rejected(self):
        x = np.zeros((1, 3))
        c = ld.c_matrix(1, PARAMS["material_defaults"])
        with self.assertRaises(ValueError):
            ld.kernel(x, np.array([0.0]), c, 1.0 + 1e-7, 1.0, PHYS)
        with self.assertRaises(ValueError):
            ld.kernel(x, np.array([1.0 + 1e-7]), c, 0.0, 1.0, PHYS)
        ld.kernel(x, np.array([0.0]), c, 1.0, 1.0, PHYS)  # must not raise

    def test_single_energy_identity_fine(self):
        arr, r, clips = run("Splus", 0.02)
        self.assertEqual(clips, 0)
        self.assertLess(abs(r), 1e-8)
        exact = 1.0 - np.exp(-2.0)
        self.assertLess(abs(float(arr["z1"][-1]) - exact), 1e-6)
        self.assertGreater(float(arr["W_drive"][-1]), 0.0)
        self.assertGreater(float(arr["diss"][-1]), 0.0)

    def test_pair_and_single_stay_separate(self):
        single, r_s, c_s = run("S05", 0.02)
        far, r_f, c_f = run("Pfar05", 0.02)
        near, r_n, c_n = run("Pnear05", 0.02)
        self.assertEqual((c_s, c_f, c_n), (0, 0, 0))
        self.assertLess(abs(r_s), 1e-8)
        self.assertLess(abs(r_f), 1e-8)
        self.assertLess(abs(r_n), 1e-8)
        self.assertLessEqual(float(np.max(np.abs(far["z1"] - single["z1"]))), 1e-12)
        self.assertLessEqual(float(np.max(np.abs(far["z2"] - single["z1"]))), 1e-12)
        self.assertLessEqual(float(np.max(np.abs(far["U_pair"]))), 1e-15)
        self.assertGreater(float(np.max(np.abs(near["U_pair"]))), 1e-6)
        self.assertGreater(float(np.max(np.abs(near["z1"] - single["z1"]))), 1e-3)

    def test_active_saturation_clips_and_sticks(self):
        arr, r, clips = run("Spush", 0.02)
        self.assertGreaterEqual(clips, 1)
        self.assertLessEqual(float(np.max(np.abs(np.concatenate([arr["z1"], arr["z1"]])))), 1.0)
        self.assertAlmostEqual(float(arr["z1"][-1]), 1.0, delta=1e-12)
        self.assertAlmostEqual(float(arr["dz1"][-1]), 0.0, delta=1e-12)


if __name__ == "__main__":
    unittest.main()
