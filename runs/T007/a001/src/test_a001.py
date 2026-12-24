"""Unit and integrity tests for T007 a001. Run with locked python -B -m unittest."""
import sys
sys.dont_write_bytecode = True

import ast
import json
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common_a001 import REPO_ROOT, T006_ROOT, attempt_root, sha256_file


class TestA001(unittest.TestCase):
    def test_01_frozen_inputs_unchanged(self):
        with open(attempt_root() / "params" / "a001_params.json", "r", encoding="ascii") as fh:
            cfg = json.load(fh)
        ti = cfg["t006_inputs"]
        self.assertEqual(sha256_file(T006_ROOT / "src" / "dg_solver.py"), ti["dg_solver_sha256"])
        self.assertEqual(sha256_file(T006_ROOT / "params" / "cases.json"), ti["cases_json_sha256"])
        self.assertEqual(sha256_file(T006_ROOT / "params" / "t006_params.json"), ti["t006_params_sha256"])
        for tag, h_exp in ti["drive_near_summary_sha256"].items():
            self.assertEqual(sha256_file(T006_ROOT / f"data/trajectories/{tag}_summary_core.json"), h_exp)
        mat_path = REPO_ROOT / "Atomic_Robot_Execution_Kit" / "Atomic_Robot_Execution_Kit" / "atomlab" / "material.py"
        self.assertEqual(sha256_file(mat_path), "7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c")

    def test_02_part1_certificates(self):
        with open(attempt_root() / "data" / "part1_summary.json", "r", encoding="ascii") as fh:
            s = json.load(fh)
        self.assertTrue(s["all_reconstructions_passed"])
        self.assertTrue(s["all_traces_identical_to_unmodified"])
        self.assertLessEqual(s["fixed_branch_identity_max_err"], 1e-12)
        for tag in ("drive_near_dt1", "drive_near_dt2", "drive_near_dt3"):
            c = s["cases"][tag]
            self.assertTrue(c["trace_certificate"]["identical"])
            self.assertEqual(c["reconstruction"]["unmodified_reason"], "linesearch_failed")
            self.assertGreater(len(c["local_halving_ladder"]), 0)

    def test_03_part4_independence_and_results(self):
        src_path = attempt_root() / "src" / "drive_far_analytic.py"
        tree = ast.parse(src_path.read_text(encoding="ascii"))
        forbidden_modules = {"material", "substrates", "dg_solver", "probes"}
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    root_mod = alias.name.split(".")[0]
                    self.assertNotIn(root_mod, forbidden_modules)
                    self.assertNotIn("dg_solver", alias.name)
            elif isinstance(node, ast.ImportFrom):
                mod = (node.module or "")
                self.assertNotIn(mod.split(".")[0], forbidden_modules)
                self.assertNotIn("dg_solver", mod)
        with open(attempt_root() / "data" / "part4_drive_far_analytic.json", "r", encoding="ascii") as fh:
            out = json.load(fh)
        self.assertTrue(out["all_diagnostic_checks_pass"], out["checks"])
        self.assertTrue(out["geometric_proof"]["proven_non_interaction_for_all_t_ge_0"])
        for tag in ("drive_far_dt1", "drive_far_dt2", "drive_far_dt3"):
            cmp_t = out["t006_comparison"][tag]
            self.assertTrue(cmp_t["frozen_gate_kept_failed"])
            self.assertFalse(cmp_t["frozen_gate_neg_lt_minus1e8_passed"])
            self.assertTrue(cmp_t["pass_wneg_vs_cont_rel_2pct"])
            self.assertTrue(cmp_t["pass_wneg_vs_exz_rel_2pct"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
