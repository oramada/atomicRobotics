"""Regression tests for T005 frozen local-contact properties (a002 only)."""
import json
import math
import sys
import unittest
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
ROOT = BASE.parents[2]
KIT = ROOT / "Atomic_Robot_Execution_Kit" / "Atomic_Robot_Execution_Kit"
sys.path.insert(0, str(KIT))
sys.path.insert(0, str(BASE / "src"))

import numpy as np  # noqa: E402
from atomlab import material  # noqa: E402
import ref_contact as ref  # noqa: E402


class T005ContactRegression(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.params = json.loads((BASE / "params/t005_params.json").read_text(encoding="utf-8"))
        cls.proto = json.loads((KIT / "protocol.json").read_text(encoding="utf-8"))["physics"]
        cls.summary = json.loads((BASE / "data/summary.json").read_text(encoding="utf-8"))
        cls.raw = json.loads((BASE / "data/raw_outputs.json").read_text(encoding="utf-8"))
        cls.cases = json.loads((BASE / "params/cases.json").read_text(encoding="utf-8"))["cases"]

    def test_01_full_suite_all_pass(self):
        self.assertTrue(self.summary["all_pass"])
        self.assertEqual(self.summary["counts"]["gate_failed"], 0)
        self.assertEqual(self.summary["counts"]["cases_passed"], 34)
        self.assertEqual(self.summary["counts"]["symmetry_passed"], 9)

    def test_02_conservation_recomputed_from_raw_json(self):
        for cid, rc in self.raw["cases"].items():
            if "author" not in rc:
                self.assertIn("guard_exception_type", rc, cid)
                continue
            au, ba = rc["author"], rc["baseline"]
            dF = [[au["force"][i][k] - ba["force"][i][k] for k in range(3)] for i in range(2)]
            dT = [[au["moment"][i][k] - ba["moment"][i][k] for k in range(3)] for i in range(2)]
            self.assertGreaterEqual(au["loss"], -1e-12, cid)
            for k in range(3):
                self.assertAlmostEqual(dF[0][k] + dF[1][k], 0.0, delta=1e-11, msg=cid)
            # Power delivered to particles equals -loss within scale-aware tolerance.
            pm = 0.0
            ps = abs(au["loss"])
            for i in range(2):
                st_v = rc["state"]["v"][i]
                st_w = rc["state"]["spin"][i]
                pf = sum(dF[i][k] * st_v[k] for k in range(3))
                pt = sum(dT[i][k] * st_w[k] for k in range(3))
                pm += pf + pt
                ps += abs(pf) + abs(pt)
            self.assertLessEqual(abs(pm + au["loss"]), 1e-12 + 1e-11 * ps, cid)

    def test_03_direct_kernel_recheck_frozen_representatives(self):
        by_id = {c["id"]: c for c in self.cases}
        for cid in ("N_app_asym_q085", "N_sep_q090", "T_pure_oblique", "Spin_both_3d", "B_above_one_cohesive"):
            st = by_id[cid]["state"]
            out = material.internal(np.array(st["x"]), np.array(st["v"]), np.array(st["spin"]),
                                    np.array(st["z"]), np.array(st["c"]), st["u"], st["gamma"], self.proto)
            st_ref = {"x": st["x"], "v": st["v"], "spin": st["spin"], "z": st["z"], "b": st["b"], "kappa": st["kappa"]}
            r = ref.evaluate_state(st_ref, self.proto)
            np.testing.assert_allclose(out["moment"], np.array([r["T0"], r["T1"]]), atol=1e-12, rtol=1e-11)
            self.assertAlmostEqual(out["loss"], r["loss_ref"], delta=1e-12 + 1e-11 * abs(r["loss_ref"]))

    def test_04_monotone_sweep_in_raw_data(self):
        bundle = json.loads((BASE / "params/cases.json").read_text(encoding="utf-8"))
        norms = []
        losses = []
        for sid in bundle["meta"]["sweep_case_ids"]:
            au = self.raw["cases"][sid]["author"]
            ba = self.raw["cases"][sid]["baseline"]
            dF0 = [au["force"][0][k] - ba["force"][0][k] for k in range(3)]
            norms.append(math.sqrt(sum(x * x for x in dF0)))
            losses.append(au["loss"])
        for k in range(len(norms) - 1):
            self.assertLessEqual(norms[k] - norms[k + 1], 1e-11)
            self.assertLessEqual(losses[k] - losses[k + 1], 1e-12)
        self.assertEqual(norms[0], 0.0)
        self.assertEqual(losses[0], 0.0)

    def test_05_frozen_files_unchanged_vs_prereg_hashes(self):
        self.assertEqual(self.summary["frozen_hashes"]["pre_registration.md"],
                         "0e3b5fa81bc07d0f07b9f2f324fc9101237c92daae4dc8537df7fb5b54f7dd92")
        self.assertEqual(self.summary["frozen_hashes"]["params/cases.json"],
                         "fbe421fbaaab1c977b9a673474e651e8cd698c5244b6d37f080a019ffa8eda61")


if __name__ == "__main__":
    unittest.main()
