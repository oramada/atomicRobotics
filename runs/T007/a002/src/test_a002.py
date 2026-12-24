"""Unit and integrity tests for T007 a002 (drive_far independent check)."""
import sys
sys.dont_write_bytecode = True

import ast
import json
import subprocess
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common_a002 import A001_ROOT, T006_ROOT, attempt_root, sha256_file


class TestA002(unittest.TestCase):
    def test_01_inputs_and_a001_seal_intact(self):
        with open(attempt_root() / "params" / "a002_part4_params.json", "r", encoding="ascii") as fh:
            cfg = json.load(fh)
        self.assertEqual(sha256_file(T006_ROOT / "src" / "dg_solver.py"), cfg["t006_dg_solver_sha256"])
        self.assertEqual(sha256_file(T006_ROOT / "params" / "cases.json"), cfg["t006_cases_sha256"])
        self.assertEqual(sha256_file(T006_ROOT / "params" / "t006_params.json"), cfg["t006_params_sha256"])
        self.assertEqual(sha256_file(A001_ROOT / "SHA256SUMS.txt"), cfg["a001_manifest_sha256"])
        proc = subprocess.run(["sha256sum", "-c", "SHA256SUMS.txt"], cwd=str(A001_ROOT), capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0)
        ok_count = sum(1 for ln in proc.stdout.splitlines() if ln.endswith(": OK"))
        self.assertEqual(ok_count, 26)

    def test_02_part4_independence_and_results(self):
        src_path = attempt_root() / "src" / "drive_far_analytic.py"
        tree = ast.parse(src_path.read_text(encoding="ascii"))
        forbidden_modules = {"material", "substrates", "dg_solver", "probes"}
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    self.assertNotIn(alias.name.split(".")[0], forbidden_modules)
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
