"""Frozen unit tests for T007 a005 (analysis-only on sealed a004 trajectories) (run AFTER formal runs with unittest -B)."""
import sys
sys.dont_write_bytecode = True

import csv
import json
import math
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common_a005 import (KIT_ROOT, EXP_A004_ROOT, T006_ROOT, attempt_root, load_a005_params, verify_a004_seal,
                         load_t006_cases_and_pr, sha256_file)


def read_csv(p):
    with open(p, "r", encoding="ascii", newline="") as fh:
        return list(csv.DictReader(fh))


class TestA005Frozen(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = attempt_root()
        cls.a005p = load_a005_params()
        cls.cases_j, cls.pr = load_t006_cases_and_pr()
        with open(EXP_A004_ROOT / "data" / "summary_core.json", "r", encoding="ascii") as fh:
            cls.sum_core = json.load(fh)
        cls.all_core = cls.sum_core["runs"]

    def test_01_frozen_input_sha256(self):
        fi = self.a005p["frozen_inputs"]
        paths = {
            "t006_dg_solver_sha256": T006_ROOT / "src" / "dg_solver.py",
            "t006_cases_json_sha256": T006_ROOT / "params" / "cases.json",
            "t006_params_sha256": T006_ROOT / "params" / "t006_params.json",
            "author_material_sha256": KIT_ROOT / "atomlab" / "material.py",
            "author_tex_sha256": KIT_ROOT / "protocol" / "Atomic_Robot_Mechanism_Discovery.tex",
        }
        for key, p in paths.items():
            self.assertEqual(sha256_file(p), fi[key], f"frozen input hash changed: {p}")
        with open(self.root / "data" / "code_hashes.json", "r", encoding="ascii") as fh:
            ch = json.load(fh)
        for rel, exp in ch["files_sha256"].items():
            self.assertEqual(sha256_file(self.root / rel), exp, f"frozen a003 file changed: {rel}")

    def test_02_preflight_passed(self):
        with open(EXP_A004_ROOT / "data" / "preflight_bounds.json", "r", encoding="ascii") as fh:
            pf = json.load(fh)
        self.assertTrue(pf["all_preflight_pass"], "preflight bounds did not pass")

    def test_03_scheme_a_reproduces_t006(self):
        rows_cmp = read_csv(self.root / "data" / "scheme_a_vs_t006.csv")
        self.assertEqual(len(rows_cmp), 12)
        self.assertTrue(all(r["exact_pass"] == "True" for r in rows_cmp),
                        "scheme_a_vs_t006 exact_pass not True for all 12 runs")
        for cid in self.a005p["case_ids"]:
            for g in (1, 2, 3):
                core = self.all_core[f"A_{cid}_g{g}"]
                t6p = T006_ROOT / "data" / "trajectories" / f"{cid}_dt{g}"
                with open(str(t6p) + "_summary_core.json", "r", encoding="ascii") as fh:
                    t6 = json.load(fh)
                self.assertEqual(core["status"], t6["status"])
                self.assertEqual(core["n_substeps"], t6["n_substeps"])
                self.assertLessEqual(abs(core["t_reached"] - t6["t_reached"]), 1e-20)
                for grp in ("x", "v", "w"):
                    for pi in range(2):
                        for k in range(3):
                            self.assertLessEqual(abs(core["final_state"][grp][pi][k] - t6["final_state"][grp][pi][k]), 1e-20)
                for k in range(2):
                    self.assertLessEqual(abs(core["final_state"]["z"][k] - t6["final_state"]["z"][k]), 1e-20)
                for lk in t6["ledger_totals"]:
                    self.assertLessEqual(abs(core["ledger_totals"][lk] - t6["ledger_totals"][lk]), 1e-20)
                # also compare raw substeps CSV numeric fields
                r_ours = read_csv(EXP_A004_ROOT / "data" / "runs" / f"A_{cid}_g{g}_substeps.csv")
                r_t6 = read_csv(Path(str(t6p) + "_substeps.csv"))
                self.assertEqual(len(r_ours), len(r_t6))
                for ao, at in zip(r_ours, r_t6):
                    for col in at:
                        try:
                            self.assertLessEqual(abs(float(ao[col]) - float(at[col])), 1e-20)
                        except ValueError:
                            self.assertEqual(str(ao[col]), str(at[col]))

    def test_04_accepted_chain_and_ledger(self):
        for run_id, core in self.all_core.items():
            with self.subTest(run_id=run_id):
                sub = read_csv(EXP_A004_ROOT / "data" / "runs" / f"{run_id}_substeps.csv")
                tr = read_csv(EXP_A004_ROOT / "data" / "runs" / f"{run_id}_trajectory.csv")
                t0 = float(self.cases_j[core["case_id"]]["t0"])
                self.assertEqual(len(tr), len(sub) + 1)
                prev_end = t0
                sum_dE = 0.0
                sum_led = dict(W_drive=0.0, D_resp=0.0, D_contact_n=0.0, D_contact_t=0.0)
                for j, sr in enumerate(sub):
                    ts, te, kk = float(sr["t_start"]), float(sr["t_end"]), float(sr["k"])
                    self.assertLessEqual(abs(ts - prev_end), 1e-12, f"chain gap at sub {j}")
                    self.assertLessEqual(abs((te - ts) - kk), 1e-15)
                    self.assertLessEqual(float(sr["newton_scaled_resid"]), 1e-12)
                    self.assertLessEqual(abs((float(sr["E_post"]) - float(sr["E_pre"])) - float(sr["delta_E"])), 1e-15)
                    sum_dE += float(sr["delta_E"])
                    for lk in sum_led:
                        sum_led[lk] += float(sr[lk])
                    prev_end = te
                self.assertLessEqual(abs(prev_end - core["t_reached"]), 1e-12)
                self.assertLessEqual(abs(sum_dE - (float(tr[-1]["E_tot"]) - float(tr[0]["E_tot"]))), 1e-15)
                for pi in range(2):
                    for k in range(3):
                        self.assertLessEqual(abs(float(tr[-1][f"x{pi}_{k}"]) - core["final_state"]["x"][pi][k]), 1e-20)
                        self.assertLessEqual(abs(float(tr[-1][f"v{pi}_{k}"]) - core["final_state"]["v"][pi][k]), 1e-20)
                        self.assertLessEqual(abs(float(tr[-1][f"w{pi}_{k}"]) - core["final_state"]["w"][pi][k]), 1e-20)
                    self.assertLessEqual(abs(float(tr[-1][f"z{pi}"]) - core["final_state"]["z"][pi]), 1e-20)
                for lk, lv in sum_led.items():
                    self.assertLessEqual(abs(lv - core["ledger_totals"][lk]), 1e-24)

    def test_05_rejected_not_in_ledger_and_depth_rules(self):
        for run_id, core in self.all_core.items():
            with self.subTest(run_id=run_id):
                sub = read_csv(EXP_A004_ROOT / "data" / "runs" / f"{run_id}_substeps.csv")
                rej = read_csv(EXP_A004_ROOT / "data" / "runs" / f"{run_id}_rejected.csv")
                committed = {(float(r["t_start"]), float(r["k"]), float(r["t_end"])) for r in sub}
                for rr in rej:
                    key = (float(rr["t_start"]), float(rr["k"]), float(rr["t_end"]))
                    self.assertNotIn(key, committed, "rejected candidate interval found in committed substeps")
                scheme = core["scheme"]
                nf_rej = [rr for rr in rej if rr["reject_stage"] == "newton_failure"]
                if scheme == "A":
                    for rr in rej:
                        self.assertEqual(int(rr["nf_depth"]), 0)
                    self.assertEqual(core["stats"]["n_newton_bisect_splits"], 0)
                else:
                    nf16 = [rr for rr in nf_rej if int(rr["nf_depth"]) == 16]
                    nf_lt16 = [rr for rr in nf_rej if int(rr["nf_depth"]) < 16]
                    self.assertEqual(len(nf_lt16), core["stats"]["n_newton_bisect_splits"])
                    if nf16:
                        self.assertEqual(len(nf16), 1)
                        self.assertEqual(nf16[0], rej[-1], "nf_depth=16 failure must be final rejection before immediate abort")
                        self.assertEqual(core["status"], "FAILED")
                        self.assertEqual(core["failure_reason"], "numerical_fault_newton_after_16_extra_bisections")
                        fd = core["failure_detail"]
                        self.assertLessEqual(abs(float(nf16[0]["t_start"]) - float(fd["t_start"])), 1e-12)
                        self.assertLessEqual(abs(float(nf16[0]["k"]) - float(fd["k"])), 1e-15)

    def test_06_scheme_c_grids_and_screens(self):
        gate_map = {(r["run_id"], r["gate_name"]): r
                    for r in read_csv(self.root / "data" / "run_summaries_gates.csv")}
        for g in (1, 2, 3):
            cg = self.a005p["c_grids"][g - 1]
            for cid in self.a005p["case_ids"]:
                run_id = f"C_{cid}_g{g}"
                core = self.all_core[run_id]
                self.assertEqual(core["k_cell"], float(cg["k_max"]))
                self.assertEqual(core["c_lims"]["lim_omega"], float(cg["lim_omega"]))
                self.assertEqual(core["c_lims"]["lim_lambda"], float(cg["lim_lambda"]))
                self.assertEqual(core["c_lims"]["lim_rel_motion"], float(cg["lim_rel_motion"]))
                sub = read_csv(EXP_A004_ROOT / "data" / "runs" / f"{run_id}_substeps.csv")
                for sr in sub:
                    self.assertLessEqual(float(sr["an_k_omega_post_max"]), cg["lim_omega"])
                    self.assertLessEqual(float(sr["an_k_lambda_post_max"]), cg["lim_lambda"])
                    self.assertLess(float(sr["pred_rel_motion"]), cg["lim_rel_motion"])
                    self.assertLess(float(sr["actual_rel_motion"]), cg["lim_rel_motion"])
                if core["status"] == "COMPLETED":
                    for gname in ("k_omega_max", "k_lambda_max", "pred_rel_motion_max_m", "actual_rel_motion_max_m"):
                        self.assertEqual(gate_map[(run_id, gname)]["passed"], "True",
                                         f"{run_id} T006 screen reference gate {gname} failed")

    def test_07_cross_scheme_table_consistency(self):
        rows = read_csv(self.root / "data" / "cross_scheme_comparison.csv")
        self.assertGreater(len(rows), 0)
        cell_cache = {}

        def ok_cells(run_id):
            if run_id not in cell_cache:
                cell_cache[run_id] = [r for r in read_csv(EXP_A004_ROOT / "data" / "runs" / f"{run_id}_cells.csv")
                                      if r["status"] in ("OK", "INITIAL")]
            return cell_cache[run_id]

        for r in rows:
            self.assertEqual(r["row_kind"], "exact_cell_time")
            t = float(r["t"])
            self.assertLessEqual(abs(float(r["t_cell_end_1"]) - t), 1e-13)
            self.assertLessEqual(abs(float(r["t_cell_end_2"]) - t), 1e-13)
            s1, s2 = r["pair"].split("_vs_")
            g = int(r["grid_index"])
            cid = r["case_id"]
            id1 = f"{s1}_{cid}_g{g}"
            id2 = f"{s2}_{cid}_g{g}"
            self.assertTrue(any(abs(float(c["t_cell_end"]) - t) <= 1e-13 for c in ok_cells(id1)))
            self.assertTrue(any(abs(float(c["t_cell_end"]) - t) <= 1e-13 for c in ok_cells(id2)))

    def test_08_snapshot_and_code_hashes_frozen(self):
        src_files = sorted(p.name for p in (self.root / "src").glob("*.py"))
        snap_files = sorted(p.name for p in (self.root / "code_snapshot").glob("*.py"))
        self.assertEqual(src_files, snap_files)
        for nm in src_files:
            self.assertEqual((self.root / "src" / nm).read_bytes(), (self.root / "code_snapshot" / nm).read_bytes())


    def test_09_scheme_a_no_newton_bisection_in_data(self):
        for run_id, core in self.all_core.items():
            if core["scheme"] != "A":
                continue
            with self.subTest(run_id=run_id):
                rej = read_csv(EXP_A004_ROOT / "data" / "runs" / f"{run_id}_rejected.csv")
                nf_rows = [r for r in rej if r["reject_stage"] == "newton_failure"]
                self.assertEqual(core["stats"]["n_newton_bisect_splits"], 0)
                if core["failure_reason"] == "newton_failure":
                    self.assertEqual(core["status"], "FAILED")
                    self.assertEqual(core["stats"]["n_newton_fail_candidates"], 1)
                    self.assertEqual(len(nf_rows), 1)
                    self.assertLessEqual(abs(float(nf_rows[0]["t_start"]) - float(core["failure_detail"]["t_start"])), 1e-15)
                    self.assertEqual(nf_rows[-1], rej[-1])


    def test_10_a004_sealed_input_manifest_intact(self):
        n = verify_a004_seal(self.a005p)
        self.assertEqual(n, self.a005p["a004_manifest_file_count"])
        self.assertEqual(n, 359)


if __name__ == "__main__":
    unittest.main()
