"""Generate English handoff.md strictly from a003 result data and frozen hashes."""
import csv
import hashlib
import json
import os
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
ROOT = BASE.parents[2]
KIT = ROOT / "Atomic_Robot_Execution_Kit" / "Atomic_Robot_Execution_Kit"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def md_table(headers, rows):
    out = ["| " + " | ".join(headers) + " |", "|" + "|".join("---" for _ in headers) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    return "\n".join(out)


def main():
    s = json.loads((BASE / "data/summary.json").read_text(encoding="utf-8"))
    cases = list(csv.DictReader((BASE / "data/case_results.csv").open(encoding="utf-8")))
    syms = list(csv.DictReader((BASE / "data/symmetry_results.csv").open(encoding="utf-8")))
    if not s["all_pass"]:
        raise SystemExit("refusing to build passing handoff from failed summary")

    cdict = {r["case_id"]: r for r in cases}
    f = lambda v: f"{float(v):.6e}"

    cat_rows = [[k, v["passed"], v["total"], "PASS" if v["passed"] == v["total"] else "FAIL"]
                for k, v in s["per_category"].items()]
    cat_rows.append(["symmetry_specs", s["counts"]["symmetry_passed"], s["counts"]["symmetry_total"], "PASS"])
    cat_rows.append(["all_gates", s["counts"]["gate_passed"], s["counts"]["gate_total"], "PASS"])

    pick_ids = ["S_rest_q090", "N_app_sym_q090", "N_sep_q090", "T_pure_t1", "Spin_pure_i",
                "Z_common_translation", "B_below_one", "B_exact_one", "B_above_one_cohesive",
                "B_mid_cohesive", "B_q120_cutoff", "B_far_noncontact_q125"]
    pick_rows = []
    for cid in pick_ids:
        r = cdict[cid]
        pick_rows.append([cid, f(r["q_ref"]), f(r["loss_author"]), f(r["loss_ref"]), r["pass"]])

    sweep_rows = [[row["case_id"], row["lam"], f(row["dF0_norm"]), f(row["loss"])] for row in s["sweep_table"]]

    err = s["max_abs_errors"]
    res = s["max_conservation_residuals"]

    lines = []
    A = lines.append
    A("# T005 handoff: contact force, moment and dissipation check on law D")
    A("")
    A("Status: READY_FOR_REVIEW. Actor WB. Final attempt `runs/T005/a003`. Prior attempts `runs/T005/a001` and `runs/T005/a002` are preserved unchanged and sealed with their own SHA256 manifests.")
    A("")
    A("## Question")
    A("")
    A("Within legal manuscript states and parameters, does author `atomlab.material.internal()` for the dilation law D produce two-point contact force, spin moment and contact loss (`loss`) consistent with the long-manuscript contact formulas? Scope is instantaneous fixed-state evaluation only: positions `x`, velocities `v`, spin `omega` and internal state `z` are inputs held fixed during each kernel call. We do NOT integrate time, update positions/spin/`z`, include external scene contacts, move boundaries, run robot missions, or implement a production midpoint / discrete-gradient solver.")
    A("")
    A("## Source")
    A("")
    A("- Manuscript `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/protocol/Atomic_Robot_Mechanism_Discovery.tex` sha256 `" + sha(KIT / "protocol/Atomic_Robot_Mechanism_Discovery.tex") + "`. Contact formulas at lines 543-570 (`c_ij`, lever arms, `w`, `w_n`, `w_t`, `N_ij = K h^3[-A'(q)]/s_ij`, `c_n = .5 h^2 sqrt(rho K)`, `epsilon = .005`, `mu = .65`, force on i for `q<1` and `f^d=0` outside compression, moments `(c-x_i) x f^d`, Proposition `-f^d.w` dissipation power). Conservative law at lines 526-539. Legal parameter ranges at lines 489-490.")
    A("- `protocol.json` sha256 `" + sha(KIT / "protocol.json") + "` (`h=0.025, rho=8, K=20000, Gamma=0.25, delta=0.2, lambda=0.12, mu=0.65, epsilon=0.005`).")
    A("- Kernel `atomlab/material.py` sha256 `" + sha(KIT / "atomlab/material.py") + "` (byte-identical to `atomicRobotics/atomlab/material.py`; imported only from `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit`). Verified locked environment: Python 3.13.14, NumPy 2.3.5, SciPy 1.17.0 via `runs/T002/a003/.venv/Scripts/python.exe` run with `-B`.")
    A("- Mandatory corrections carried: (1) line 41 literally contains `/s` in `-p[\"mu\"]*k*a/s/np.sqrt(...)*wt`; the earlier T004 missing-`/s` allegation is withdrawn (E000110, E000113) and was NOT treated as a defect. (2) T004 `Spush` residual did not isolate discrete normal-cone projection dissipation, and nothing in T005 claims to measure projection dissipation.")
    A("- Frozen files in final attempt (identical byte-for-byte across a001, a002 and a003):")
    A(f"  - `pre_registration.md` sha256 `{sha(BASE / 'pre_registration.md')}`")
    A(f"  - `source_correspondence.md` sha256 `{sha(BASE / 'source_correspondence.md')}`")
    A(f"  - `params/t005_params.json` sha256 `{sha(BASE / 'params/t005_params.json')}`")
    A(f"  - `params/cases.json` sha256 `{sha(BASE / 'params/cases.json')}`")
    A(f"  - `src/ref_contact.py` sha256 `{sha(BASE / 'src/ref_contact.py')}`")
    A("- Existing test coverage from read-only source inspection (`source_correspondence.md` section 11): Kit `test_contracts.py` and `test_v2.py` are contract/administrative only; `atomicRobotics/tests/test_pair_physics.py` calls `internal` only at zero velocity and zero spin and never checks `loss` or contact spin moments. Existing tests do not cover T005 contact behavior.")
    A("")
    A("## Method")
    A("")
    A("1. Before running any author contact test, we froze `source_correspondence.md`, `t005_params.json`, deterministic `cases.json` (generated by stdlib-only `build_cases.py`), independent reference `ref_contact.py`, and English `pre_registration.md` with all gates, formulas, tolerances and stop rules. Their SHA256 values were recorded in ledger events E000117-E000118 before the first contact run.")
    A("2. Independent reference (`src/ref_contact.py`) uses Python `math` and 3-tuples only (no numpy, no atomlab, never calls author functions for expected values). It builds the contact point `c = x0 + (r0/s)*(x1-x0)` explicitly, lever arms `arm = c - x_center`, surface velocities `v + omega x arm`, `N_ij` from `-A'(q)`, normal term `c_n[-w_n]_+(-n)` for `q<1`, tangential term `mu N_ij w_t/sqrt(|w_t|^2+eps^2)`, and `loss_ref = c_n[-w_n]_+^2 + mu N_ij |w_t|^2/sqrt(|w_t|^2+eps^2)`. It passed reference-only arithmetic self-checks (`data/ref_selfcheck.json`) before author tests.")
    A("3. Author `material.internal` was called with the actual `(x,v,spin)` state and with a `(v=0, spin=0)` baseline sharing identical `x, z, c, u, gamma`. Baseline-subtracted `dF` and `dT` isolate dissipative force and torque from central conservative forces. We checked full and baseline-subtracted force/moment against reference, `loss` against `loss_ref`, `loss` nonnegativity, finite outputs, force sum zero, total orbital+spin moment about two fixed origins near zero, mechanical power `sum(dF.v + dT.omega) = -loss`, and energy matching `E_ref` independent of motion.")
    A("4. Coverage: 34 frozen two-point states in 8 categories (static contact, normal approach, normal separation, pure tangential, spin-induced slip, combined translation+spin including unequal z/radii and `u` variants, zero-slip kinematics plus a 6-point regularized slip sweep, and boundary/non-contact cases at `q=1-1e-6`, exact float `q=1`, `1+1e-6`, `1.08` with cohesion, `1.2`, `1.25`, `1.3`, plus core-separation guard at `q=0.6` expecting `ValueError`). Nine symmetry specs cover label swap, proper rigid rotation (`det R = +1`) of positions about an offset origin with velocities and spins, and common velocity boost on 3 representative states. Also checked invariance of `force`, `moment`, `loss` to changing `u` from 0 to 0.65 at fixed `z`.")
    A("5. Tolerances were fixed pre-run from float64 roundoff (`atol/rtol = 1e-11` force, `1e-12/1e-11` torque and loss, conservation residuals `1e-12` to `1e-13` absolute budgets plus scale-relative terms). They were never relaxed.")
    A("")
    A("## Expected vs observed")
    A("")
    A("Expected: dissipation only during compression (`q<1`) with approaching normal motion for normal damping and `N_ij` tangential load; friction on i along `w_t`; spin enters slip via surface velocity at contact point; forces equal and opposite; orbital plus spin moments conserve total angular moment; `loss` equals positive dissipation rate `-P_mech`; zero slip gives zero dissipative force and loss even if particles move together; outside compression `q>=1` contact dissipation is zero even though cohesive conservative attraction remains for `1<q<1.2`.")
    A("")
    A("Observed in final attempt `runs/T005/a003`: all gates pass. `first_discrepancy` in `summary.json` is `null`.")
    A("")
    A(md_table(["check group", "passed", "total", "status"], cat_rows))
    A("")
    A("Max absolute errors of author kernel against independent reference across all 33 non-fault states:")
    A("")
    A(f"- full force `{f(err['force_full'])}`, baseline-subtracted dissipative force `{f(err['force_dissip'])}`")
    A(f"- full spin moment `{f(err['moment_full'])}`, baseline-subtracted spin moment `{f(err['moment_dissip'])}`")
    A(f"- loss `{f(err['loss'])}`, energy `{f(err['energy'])}`")
    A("")
    A("Maximum conservation residuals on baseline-subtracted dissipative parts across all 33 non-fault states:")
    A("")
    A(f"- resultant force residual `{f(res['force_sum'])}`")
    A(f"- total moment (orbital about fixed origins plus spin moment) `{f(res['moment_sum'])}`")
    A(f"- mechanical power plus loss `{f(res['power'])}`")
    A("")
    A("Representative case values (from `data/case_results.csv`):")
    A("")
    A(md_table(["case_id", "q_ref", "loss_author", "loss_ref", "pass"], pick_rows))
    A("")
    A("Regularized small-slip sweep (q=0.9, pure tangential slip amplitude `lam`, `wn=0`; linear small-slip ratio at `lam=1e-5` passed its pre-registered `[0.999, 1.001]` window):")
    A("")
    A(md_table(["case", "lam", "abs_dF_0", "loss"], sweep_rows))
    A("")
    A("Notable behavior confirmed: at exact `q=1` (`B_exact_one`, moving and spinning inputs), `loss`, dissipative force, spin moment and conservative radial force are all zero while binding energy `W + U_pair` is nonzero and unchanged by motion. Just above `q=1` and at `q=1.08` (`B_above_one_cohesive`, `B_mid_cohesive`), dissipative force and `loss` are zero while conservative cohesive attraction remains nonzero and pulls the particles together. Pure spin gives tangential friction and a spin moment whose power removes mechanical energy from the spinning particle.")
    A("")
    A("Added regression tests: `src/test_contact_prereg.py` 5/5 tests pass (exit 0, logs in `logs/test_contact_prereg_*`).")
    A("")
    A("Workflow discrepancies during T005 (test-script issues only, NOT author physics discrepancies; preserved and documented in `errata_a001_harness.md`):")
    A("")
    A("- `runs/T005/a001` (exit 1, sealed, 28-entry manifest sha256 `26d207ff6a04e04a4fe4ec8451d0e2979badbe1cc249d7ef513ea7e8a9418283`): 14 harness failures out of 691 gates, all passing reference/conservation comparisons. Caused by (a) descriptive tag `mixed_active` hitting the strict unknown-tag branch although pre-registration gave it no extra tag gate beyond G1-G12, and (b) inverted monotonicity comparison `next <= prev + tol` instead of pre-registered non-decreasing `prev <= next + tol`. Fixed only in harness in `a002`; frozen files and tolerances unchanged.")
    A("- `runs/T005/a002` (main run passed 34/34 cases and 687/687 gates, then optional `test_contact_prereg.py` exited 1): string typo `N_app_sym_q085` instead of frozen id `N_app_asym_q085` raised `KeyError` in `test_03` (other 4 tests passed). `a002` sealed (27-entry manifest sha256 `734c47375f32e9bb1b704307a1e2a4190b50f44a6460f79f4a4e980642383706`). Corrected only that test-case string in self-contained `runs/T005/a003` and reran the full matrix from scratch.")
    A("")
    A("## First discrepancy")
    A("")
    A("No discrepancy between author `material.internal` contact outputs and the manuscript formulas was found within the pre-registered states, parameters and tolerances. The only discrepancies encountered during T005 were the two WorkBuddy test-script/harness bugs and one test-case string typo above, each preserved in its original attempt and corrected without changing physics, parameters, tolerances or reference formulas.")
    A("")
    A("## Reproduce")
    A("")
    A("Do NOT run scripts directly inside the preserved `a001`, `a002` or final `a003` directories: result writers use exclusive mode `'x'` so they refuse to overwrite existing data. Instead, run inside a fresh review directory placed under `runs/T005/` of this workspace (so relative paths to Kit and the locked venv resolve identically):")
    A("")
    A("```bash")
    A("cd <workspace_root>")
    A("RD=runs/T005/review_t005_copy")
    A("mkdir -p \"$RD/data\" \"$RD/logs\"")
    A("cp -r runs/T005/a003/params runs/T005/a003/src runs/T005/a003/pre_registration.md runs/T005/a003/source_correspondence.md \"$RD/\"")
    A("cp runs/T005/a003/data/ref_selfcheck.json \"$RD/data/\"")
    A("PY=\"$(pwd)/runs/T002/a003/.venv/Scripts/python.exe\"")
    A("(cd \"$RD\" && \"$PY\" -B src/verify_inputs.py)")
    A("(cd \"$RD\" && \"$PY\" -B src/run_contact_checks.py)")
    A("(cd \"$RD/src\" && \"$PY\" -B -m unittest test_contact_prereg -v)")
    A("```")
    A("")
    A("`data/ref_selfcheck.json` is copied because `verify_inputs.py` verifies its frozen hash; alternatively run `\"$PY\" -B src/ref_selfcheck.py` in the fresh review dir before `verify_inputs.py` (it regenerates the identical file). Expected: verify exit 0, main exit 0 with `all_pass: true`, counts 34/34 cases, 9/9 symmetries, 687/687 gates, and unittest 5/5 OK.")
    A("")
    A("## Evidence")
    A("")
    A(f"- Final attempt directory: `runs/T005/a003`. Environment: `{s['environment']['python']}` NumPy `{s['environment']['numpy']}`, module tested `{os.path.relpath(s['environment']['material_module_file'], ROOT).replace(chr(92), '/')}` (sha256 `{s['environment']['material_module_sha256']}`).")
    A("- `pre_registration.md` (English, frozen), `params/t005_params.json`, `params/cases.json`, `source_correspondence.md` (English, ASCII), `errata_a001_harness.md` (English errata covering a001/a002 test-script issues), `src/` (reference, matrix builder, self-check, input verifier, main runner, regression tests, builders), `data/` (raw per-state author and baseline arrays plus reference arrays in `raw_outputs.json`, `case_results.csv`, `gate_results.csv`, `symmetry_results.csv`, `input_verification.json`, `ref_selfcheck.json`, `summary.json`), `logs/` (full stdout, stderr, exit codes, environment and preserved a002 failed test artifacts), `SHA256SUMS.txt` (excludes itself and the manifest runner's own live stdout/stderr/exit meta logs to avoid self-reference races).")
    A("- Old attempts `runs/T005/a001` and `runs/T005/a002` remain sealed and byte-verified. No Git commit or push, no author code/protocol/manuscript edit, no new packages installed.")
    A("")
    A("## Question for Omar")
    A("")
    A("This instantaneous check confirms that `material.internal` contact forces, spin moments and `loss` on D-law pairs match the manuscript contact model within roundoff. Before coupling it into the full production solvers, please confirm two solver-layer boundaries outside this kernel: (1) how your reference solver handles the hard contact on/off transition of dissipative damping at `q=1` (normal damping and friction switch off at `q>=1` even as normal approach or slip rates are nonzero) and whether contact-onset subdivision (manuscript line 1173) plus single shared contact point and stage surface velocities are sufficient to keep integrated contact energy residuals within the `1e-3` acceptance tolerance; (2) whether external fixture/scene contacts are meant to use the same single `mu` and `c_n` regularization or separate parameters at the boundary wrapper. Conclusion boundary: this round verifies only the instantaneous two-point contact calculation covered above, not a full simulator, production solver or robot capability.")

    text = "\n".join(lines) + "\n"
    text.encode("ascii")
    with open(BASE / "handoff.md", "x", encoding="ascii", newline="\n") as fh:
        fh.write(text)
    print("wrote handoff.md", len(text), "chars, ascii OK")


if __name__ == "__main__":
    main()
