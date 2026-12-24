"""Read-only unittest checks over frozen inputs and produced T006 tables.

Run from attempt root:  python -B -m unittest discover -s src -p "test_t006.py" -v
Writes nothing to disk.
"""
import csv
import hashlib
import json
import math
import sys
import unittest

sys.dont_write_bytecode = True

from common_paths import attempt_root, kit_root, repo_root, load_json


def read_csv(path):
    with open(path, "r", encoding="ascii", newline="") as fh:
        return list(csv.DictReader(fh))


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


class T006Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = attempt_root()
        cls.pr = load_json("params/t006_params.json")

    def test_01_frozen_inputs_and_code_snapshot_unchanged(self):
        with open(self.root / "data" / "code_hashes.json", "r", encoding="ascii") as fh:
            ch = json.load(fh)
        self.assertGreater(len(ch["files"]), 10)
        for rel, exp in ch["files"].items():
            self.assertEqual(sha256_file(self.root / rel), exp, rel)
            if rel.startswith("src/") and rel.endswith(".py"):
                self.assertEqual(sha256_file(self.root / "code_snapshot" / rel), exp, "snapshot " + rel)
        self.assertFalse((self.root / "src" / "__pycache__").exists())

    def test_02_expected_case_ids_and_run_order_present(self):
        rs = load_json("data/run_summaries.json")
        expected = {f"trajectory_{cid}_dt_{k}" for cid in
                    ("free", "cons_ctrl", "norm_app", "tan_spin", "enter", "exit", "drive_far", "drive_near")
                    for k in (1, 2, 3)}
        self.assertEqual(set(rs.keys()), expected)
        self.assertEqual(len(rs), 24)

    def test_03_layer1_pass_and_limit_gate(self):
        l1 = load_json("data/layer1_summary.json")
        self.assertTrue(l1["all_pass"])
        self.assertEqual(l1["n_gates_passed"], l1["n_gates"])
        self.assertLessEqual(l1["limit_ratio_last_over_first"],
                             self.pr["gates"]["layer1"]["limit_error_ratio_max_last_over_first"])
        grows = read_csv(self.root / "data" / "layer1_gates.csv")
        self.assertTrue(all(r["passed"] == "True" for r in grows))

    def test_04_raw_substep_telescoping_and_time_continuity(self):
        rs = load_json("data/run_summaries.json")
        for rk, core in rs.items():
            cid = core["case_id"]
            idx = int(rk.rsplit("_", 1)[1])
            prefix = self.root / "data" / "trajectories" / f"{cid}_dt{idx}"
            subs = read_csv(str(prefix) + "_substeps.csv")
            tr = read_csv(str(prefix) + "_trajectory.csv")
            self.assertEqual(len(tr), len(subs) + 1, rk)
            if subs:
                de_sum = math.fsum(float(r["delta_E"]) for r in subs)
                e_span = float(tr[-1]["E_tot"]) - float(tr[0]["E_tot"])
                self.assertLess(abs(de_sum - e_span), 1e-13, rk)
                for j in range(len(subs) - 1):
                    dt_gap = abs(float(subs[j]["t_end"]) - float(subs[j + 1]["t_start"]))
                    self.assertLess(dt_gap, 1e-14, rk)
                self.assertAlmostEqual(float(subs[-1]["t_end"]), core["t_reached"], delta=1e-14)
            for row in tr:
                self.assertLess(abs(float(row["z0"])), 1.0, rk)
                self.assertLess(abs(float(row["z1"])), 1.0, rk)
                self.assertGreaterEqual(float(row["d"]), 1.4 * self.pr["physics"]["h"] - 1e-15, rk)

    def test_05_q1_normal_damping_switch_and_cons_ctrl_zero_contact_loss(self):
        rs = load_json("data/run_summaries.json")
        for rk, core in rs.items():
            cid = core["case_id"]
            idx = int(rk.rsplit("_", 1)[1])
            subs = read_csv(str(self.root / "data" / "trajectories" / f"{cid}_dt{idx}_substeps.csv"))
            for r in subs:
                dcn = float(r["D_contact_n"])
                dct = float(r["D_contact_t"])
                self.assertGreaterEqual(dcn, 0.0)
                self.assertGreaterEqual(dct, 0.0)
                self.assertEqual(float(r["P_proj"]), 0.0)
                if float(r["q_stage"]) >= 1.0 or float(r["wn_stage"]) >= 0.0:
                    self.assertEqual(dcn, 0.0, rk)
                if cid == "cons_ctrl":
                    self.assertEqual(dcn + dct, 0.0, rk)

    def test_06_event_brackets_valid(self):
        evs = read_csv(self.root / "data" / "contact_events.csv")
        for e in evs:
            tl, tr, te = float(e["t_left"]), float(e["t_right"]), float(e["t_est"])
            bw = float(e["bracket_width"])
            self.assertGreater(bw, 0.0)
            self.assertLess(abs((tr - tl) - bw), 1e-14)
            self.assertGreaterEqual(te, tl - 1e-15)
            self.assertLessEqual(te, tr + 1e-15)
            self.assertEqual(e["termination_reason"], "bracketed_to_min_substep_accepted")

    def test_07_gate_flags_and_summary_all_pass_consistent(self):
        rows = read_csv(self.root / "data" / "run_summaries_gates.csv")
        self.assertGreater(len(rows), 400)
        for r in rows:
            comp = r["comparator"]
            val = float(r["value"])
            if comp == "custom":
                continue
            lim = float(r["limit"])
            if comp == "<=":
                actual = val <= lim
            elif comp == "<":
                actual = val < lim
            elif comp == ">=":
                actual = val >= lim
            elif comp == ">":
                actual = val > lim
            elif comp == "==":
                actual = val == lim
            else:
                self.fail("unknown comparator " + comp)
            self.assertEqual(actual, r["passed"] == "True", r["gate_name"] + " " + r["run_key"])

        summary = load_json("data/summary.json")
        conv_rows = read_csv(self.root / "data" / "convergence_table.csv")
        conv_ok = all(r["case_convergence_pass"] == "True" for r in conv_rows)
        run_ok = all(r["passed"] == "True" for r in rows)
        expected_all = bool(summary["layer1_pass"] and run_ok and conv_ok and summary["all_runs_completed"])
        self.assertEqual(summary["all_pass"], expected_all)
        self.assertEqual(summary["all_run_gates_pass"], run_ok)
        self.assertEqual(summary["all_convergence_pass"], conv_ok)

    def test_08_author_material_hash_unchanged(self):
        mat = kit_root() / "atomlab" / "material.py"
        self.assertEqual(sha256_file(mat), "7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c")
        a001 = repo_root() / "runs" / "T006" / "a001"
        if a001.is_dir():
            sealed = {
                "data/layer1_summary.json": "b5e2db41e74a154beb15c67e744bec37494fb3bd5282ee252e1b2110ea8146f6",
                "data/layer1_gates.csv": "b689c6f97df479cd848ca5853215c3b953ec0bb9b700cf7454d13eae78e7dae9",
                "data/layer1_state_details.csv": "3a339a542fda70ac134bc13941949f4a25e55b28e408d7debf27ab0f65d71558",
                "data/layer1_limit_sequence.csv": "3ba032469248426e21202022f4a903faf46af76e210eac1af24021f432cb8a7e",
                "logs/layer1_exit.txt": "53c234e5e8472b6ac51c1ae1cab3fe06fad053beb8ebfd8977b010655bfdd3c3",
                "src/layer1_checks.py": "e3a7f36daa0a796e1518cd3f59aa7b4fa4454f10846c661ee01c42703b1713d6",
            }
            for rel, exp in sealed.items():
                self.assertEqual(sha256_file(a001 / rel), exp, "sealed a001 " + rel)
        a002 = repo_root() / "runs" / "T006" / "a002"
        if a002.is_dir():
            sealed2 = {
                "data/layer1_summary.json": "21b2da0f5c5d3efb58d87304429a60dea0695cd19cec47677b3b2906c9989bce",
                "data/layer1_gates.csv": "be8e9547e6d2048c4b8c38bbad3e04ca0ad13f39d3698179e664937ce0c2105f",
                "data/layer1_state_details.csv": "3b57dadb82d5f64a6e0f02943e319972cf25d3d99c52b118664666410102fae4",
                "data/layer1_limit_sequence.csv": "3ba032469248426e21202022f4a903faf46af76e210eac1af24021f432cb8a7e",
                "logs/layer1_exit.txt": "53c234e5e8472b6ac51c1ae1cab3fe06fad053beb8ebfd8977b010655bfdd3c3",
                "src/layer1_checks.py": "aba398359c2236046ef7ade52d9570d9fab908fac74f4b8797cfdf79a6c6c9bc",
                "data/code_hashes.json": "77bec0b39b55d40a4756f1ea7298e8bed2389f294915416ee1e77ba125296d3c",
                "data/environment_record.json": "22151b164e12fcf88cd0e226d682b7246241dc7ccf7cf128f5c585c4c8de5868",
            }
            for rel, exp in sealed2.items():
                self.assertEqual(sha256_file(a002 / rel), exp, "sealed a002 " + rel)
        a003 = repo_root() / "runs" / "T006" / "a003"
        if a003.is_dir():
            sealed3 = {
                "data/layer1_summary.json": "ea1659ec58fea40f9fda867a97a10763167b47580fe1f4bdf5937d989426e249",
                "data/code_hashes.json": "a4bce85e8b6285e56d205268ba0cc0ce95e5d9e474b10de36543df9d15980075",
                "data/environment_record.json": "136e389979e297a1cb2a38a00350f8182d9907bf94ac63fd9c76790303d6e3eb",
                "logs/trajectories_stdout.txt": "9bb0cead1afcb150927007bad59a7ae9595c9435b7928184cab24dd6b0888f91",
                "logs/trajectories_stderr.txt": "97745d8d192b3ea574480354238535e10eef4245ad2f243ee1f9bb2f460940cf",
                "logs/trajectories_exit.txt": "4355a46b19d348dc2f57c046f8ef63d4538ebb936000f3c9ee954a27460dd865",
                "data/trajectories/free_dt1_substeps.csv": "3444c8cceda8342a6b849bc6ee4f01969b3d9bce1115025f8f0d3f741deff446",
                "src/dg_solver.py": "206eb9ecc051de9b5e62fc7540f958be6fe49364331f258aa418aa1659b0ef5f",
            }
            for rel, exp in sealed3.items():
                self.assertEqual(sha256_file(a003 / rel), exp, "sealed a003 " + rel)
        a004 = repo_root() / "runs" / "T006" / "a004"
        if a004.is_dir():
            sealed4 = {
                "data/summary.json": "177b22bde671dc1423ee89ecf463bbe2d1e00da7788380da28a747f8030f6aa4",
                "data/run_summaries.json": "0ebb11eec29b4e6b6784b9e7d18001547ba0a950a489db9c2fc2e9eaf90a7539",
                "data/run_summaries_gates.csv": "db7ff1940cb25149db2fdb6977efbf0c2eafeae1ec3d9c9271f6a8178e0c76e2",
                "data/convergence_table.csv": "908274e919d3e4645fac717175a1db519802d8575cfc7237420259cd4d0d25db",
                "data/contact_events.csv": "96b7d8ddf093a89488951930d9b2c04783aa8cd9e76a6fe890bd36726821f337",
                "data/subdivision_summary.csv": "dcadce18526b6f01809c720a1f26f38cc8552155a2fb3b1321a62db31c9efaba",
                "data/code_hashes.json": "3e78261d67d401f66c04552ada9c32338cb6dcf833418b9cad3450f91b1fdbb4",
                "logs/trajectories_exit.txt": "1121cfccd5913f0a63fec40a6ffd44ea64f9dc135c66634ba001d10bcf4302a2",
                "src/dg_solver.py": "fc35a33397533d1eda05b85fee78a732c4f96cf488468c0a7c47cfc113f7740a",
                "src/run_trajectories.py": "5cbe4b4088afd7d5a72a91fcdd6ced158280a38cb312cacbe1c039daff02810a",
            }
            for rel, exp in sealed4.items():
                self.assertEqual(sha256_file(a004 / rel), exp, "sealed a004 " + rel)


if __name__ == "__main__":
    unittest.main()
