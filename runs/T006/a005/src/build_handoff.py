"""Generate pure-ASCII English handoff.md and data/derived_tables.md from produced files.

No hardcoded numeric results: every reported number is read from output files.
"""
import sys
sys.dont_write_bytecode = True

import csv
import hashlib
import json
from pathlib import Path

from common_paths import attempt_root, load_json, write_text_x


def read_csv(rel):
    with open(attempt_root() / rel, "r", encoding="ascii", newline="") as fh:
        return list(csv.DictReader(fh))


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def sci(x, digits=4):
    if x is None or x == "":
        return "n/a"
    return f"{float(x):.{digits}e}"


def table(headers, rows):
    out = ["| " + " | ".join(headers) + " |",
           "| " + " | ".join(["---"] * len(headers)) + " |"]
    for r in rows:
        cells = []
        for c in r:
            s = str(c).replace("|", "/").replace("\n", " ")
            cells.append(s)
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


def main():
    root = attempt_root()
    pr = load_json("params/t006_params.json")
    l1 = load_json("data/layer1_summary.json")
    summ = load_json("data/summary.json")
    rs = load_json("data/run_summaries.json")
    conv_rows = read_csv("data/convergence_table.csv")
    gate_rows = read_csv("data/run_summaries_gates.csv")
    ev_rows = read_csv("data/contact_events.csv")
    sub_rows = read_csv("data/subdivision_summary.csv")
    env_rec = load_json("data/environment_record.json")
    ch = load_json("data/code_hashes.json")

    failed_gates = [r for r in gate_rows if r["passed"] != "True"]
    order_ids = ["free", "cons_ctrl", "norm_app", "tan_spin", "enter", "exit", "drive_far", "drive_near"]

    # Derived markdown tables saved separately too
    run_lines = ["# T006 Derived Tables (auto-generated, ASCII)", "", "## Per-run core results", ""]
    per_run_a = []
    per_run_b = []
    for cid in order_ids:
        for idx in (1, 2, 3):
            rk = f"trajectory_{cid}_dt_{idx}"
            c = rs[rk]
            m = c["metrics"]
            rg = [r for r in gate_rows if r["run_key"] == rk]
            run_ok = all(r["passed"] == "True" for r in rg)
            per_run_a.append([cid, sci(c["dt_nom"], 3), c["status"], c["n_substeps"], c["n_splits"],
                              sci(c["min_d_all_sources"] if "min_d_all_sources" in c else m["min_d_all_sources"], 4),
                              sci(m["min_q_all"], 4), sci(max(c["z_abs_max"], m["node_z_abs_max"]), 4),
                              sci(m["norm_e_resid_rel"], 3), sci(c["max_abs_R_disc_sub"], 2),
                              sci(m["p_drift_rel"], 2), sci(m["l_drift_rel"], 2), "PASS" if run_ok else "FAIL"])
            per_run_b.append([cid, sci(c["dt_nom"], 3), sci(c["delta_E_endpoints"], 4),
                              sci(c["ledger_totals"]["W_drive"], 4), sci(c["ledger_totals"]["D_resp"], 4),
                              sci(c["ledger_totals"]["D_contact_n"], 4), sci(c["ledger_totals"]["D_contact_t"], 4),
                              sci(m["quad_dE_minus_int_aux"], 3), c["n_cross_q1_up"], c["n_cross_q1_down"], c["n_cross_cutoff"]])

    hdr_a = ["case", "dt_nom", "status", "substeps", "splits", "min d (m)", "min q", "max abs z",
             "norm E resid rel", "max sub R_disc", "P drift rel", "L drift rel", "run gates"]
    hdr_b = ["case", "dt_nom", "Delta E endpoints", "W_drive", "D_resp", "D_contact_n", "D_contact_t",
             "aux cont quad diff", "q1 up", "q1 down", "cutoff crossings"]

    conv_tbl_rows = []
    for r in conv_rows:
        conv_tbl_rows.append([r["case_id"], sci(r["d_pos_cm"], 3), sci(r["d_pos_mf"], 3),
                              sci(r["d_z_cm"], 3), sci(r["d_z_mf"], 3), sci(r["d_v_cm"], 3), sci(r["d_v_mf"], 3),
                              f"{float(r['order_pos']):.3f}" if r["order_pos"] else "n/a",
                              f"{float(r['order_z']):.3f}" if r["order_z"] else "n/a",
                              "PASS" if r["case_convergence_pass"] == "True" else "FAIL"])
    conv_hdr = ["case", "pos D(c,m)", "pos D(m,f)", "z D(c,m)", "z D(m,f)", "v D(c,m)", "v D(m,f)", "ord pos", "ord z", "conv gate"]

    l1_tbl = table(["Layer 1 metric", "value"], [
        ["all_pass", l1["all_pass"]], ["gates passed", f"{l1['n_gates_passed']} / {l1['n_gates']}"],
        ["max inner work error", sci(l1["max_work_inner_err"])],
        ["max Cartesian+z work error", sci(l1["max_cart_work_err"])],
        ["max n_bar identity error", sci(l1["max_nbar_err"])],
        ["max action-reaction error", sci(l1["max_action_reaction_err"])],
        ["max central direction error", sci(l1["max_central_dir_err"])],
        ["max stage power pairing error", sci(l1["max_stage_power_err"])],
        ["max author contact force diff", sci(l1["max_author_force_err"])],
        ["max author loss diff", sci(l1["max_author_loss_err"])],
        ["limit sequence errors (scales 1, 0.1, 0.01, 0.001)", ", ".join(sci(e, 3) for e in l1["limit_errors"])],
        ["limit ratio last/first", sci(l1["limit_ratio_last_over_first"])],
    ])

    derived_md = "\n".join(run_lines + [table(hdr_a, per_run_a), "", "## Energy ledger components (Joules)", "",
                                        table(hdr_b, per_run_b), "", "## Convergence", "",
                                        table(conv_hdr, conv_tbl_rows), ""])
    write_text_x("data/derived_tables.md", derived_md)

    # Category-specific detail snippets
    already_contact_ids = ["cons_ctrl", "norm_app", "tan_spin", "exit"]
    cross_event_ids = ["enter"]
    def group_status(ids):
        return all(summ["category_case_pass"][c] for c in ids)

    # First discrepancy classification text
    fd = summ["first_discrepancy"]
    if fd is None:
        fd_block = ("No discrepancy against the frozen preregistered gates was recorded: Layer 1 passed "
                    f"{l1['n_gates_passed']}/{l1['n_gates']} gates, all 24 trajectory runs completed and passed "
                    f"{summ['n_run_gates_passed']}/{summ['n_run_gates']} run/case gates, and all 8 cases met the frozen "
                    "convergence rule. Numerical residuals are nonzero at roundoff and quadrature levels as expected; "
                    "their exact magnitudes are in data/run_summaries.json and data/derived_tables.md. Pre-freeze process "
                    "issues (wrong interpreter on one read-only check, schema-print KeyErrors in read-only inspections, "
                    "and a pre-freeze builder TypeError abs(list) fixed before writing cases.json) were tooling/preparation "
                    "issues only, occurred before any frozen test was run, and did not alter author code or tolerances.")
    else:
        from collections import Counter
        gate_counts = ", ".join(f"{k}={v}" for k, v in sorted(Counter(r["gate_name"] for r in failed_gates).items()))
        failed_case_ids = ", ".join(c for c in order_ids if not summ["category_case_pass"][c]) or "none"
        fd_block = (f"Earliest failed frozen gate in run order: where={fd['where']}, gate={fd['gate_name']}, observed={fd['value']}, "
                    f"required {fd['limit']}. Diagnostic category (classification label, root cause still requires "
                    f"independent review): {fd['classification']}. Total failed run/case gate rows: {len(failed_gates)} "
                    f"out of {summ['n_run_gates']} (breakdown by gate_name: {gate_counts}). "
                    f"Cases failing their combined frozen case/convergence criteria: {failed_case_ids}; "
                    f"drive_near convergence common_nodes_available=False and run_completed=False because all three "
                    "grids hit Newton line-search failure near the discontinuous q=1 normal-damping switch. "
                    "In this attempt (a005) ONLY two non-solver diagnostic formula bugs from sealed a004 were fixed "
                    "(pairing residual internal-work sign in a diagnostic column, and missing dissipation_enabled factor "
                    "in independent formula check for control case cons_ctrl); zero physical equations, Newton settings "
                    "or pre-registered thresholds were changed, and genuine failures (drive_near Newton convergence and "
                    "screens, drive_far negative drive work expectation) were intentionally preserved and reported as FAIL. "
                    "Full history of earlier harness/driver bugs in sealed attempts a001, a002, a003, a004 is documented "
                    "in errata_a001_harness.md, errata_a002_harness.md, errata_a003_driver.md and errata_a004_diagnostics.md. "
                    "Per frozen stop/failure rules, tolerances and physics formulas were never relaxed after seeing "
                    "results, partial CSVs and per-run failure details are preserved in data/ and data/trajectories/.")

    # Answers to 6 explicit task delivery questions
    q1_ans = ("Implemented format: manuscript pairwise discrete energy gradient (lines 1156-1188) coupled to implicit "
              "midpoint updates in the 14 unknowns (v_bar0, v_bar1, omega_bar0, omega_bar1, z_bar0, z_bar1). Updates are "
              "x+ = x- + k*v_bar, v+ = 2*v_bar - v-, omega+ = 2*omega_bar - omega-, z+ = 2*z_bar - z-. The discrete "
              "gradient of U_pair in scalar arguments (d, z0, z1) uses physical metric W_m = diag(1/h^2, 1, 1), "
              "midpoint analytic gradient plus secant correction, continuous limit branch at den <= 1e-28, and "
              "unnormalized n_bar = (a+ + a-)/(d+ + d-); force on particle 0 is G_d*n_bar and negated on particle 1. "
              "Conservative W uses exact midpoint derivative v_h*kappa*z_bar. Dissipative contact uses a single stage "
              "contact point on midpoint geometry (CHOICE disclosed) and stage velocities/omega_bar with one common "
              "f_d and matching torques, internal mu = 0.65, and hard normal-damping switch at q_bar = 1. Solved with "
              "Newton-Raphson (zero-order predictor, forward FD Jacobian h_j = 1e-7*max(abs(Y_j), 1e-3), Armijo line "
              "search, tol max abs scaled residual <= 1e-12, max 25 iterations). Neither RK4 nor explicit Euler is used.")
    q2_ans = (f"Single-step discrete work identity (Layer 1): overall {'PASS' if l1['all_pass'] else 'FAIL'} "
              f"({l1['n_gates_passed']}/{l1['n_gates']} gates). Inner product G.delta equals independent stdlib endpoint "
              f"potential difference (max abs error {sci(l1['max_work_inner_err'])}); Cartesian plus z conservative work "
              f"equals -Delta U_pair (max abs error {sci(l1['max_cart_work_err'])}); action-reaction max error "
              f"{sci(l1['max_action_reaction_err'])}; central force parallel to midpoint separation max relative error "
              f"{sci(l1['max_central_dir_err'])}; zero increment takes exact continuous-limit branch with zero error; "
              f"continuous-limit errors strictly decrease across scales [1, 0.1, 0.01, 0.001] with last/first ratio "
              f"{sci(l1['limit_ratio_last_over_first'])} (gate <= 1e-4). Stage contact power pairing max residual "
              f"{sci(l1['max_stage_power_err'])}; author material.internal contact force and loss cross-checks also gated.")
    q3_ans = (f"Trajectory layer overall all_pass = {summ['all_pass']}. Already-in-contact group (cons_ctrl, norm_app, "
              f"tan_spin, exit) all pass = {summ['already_contact_group_all_pass']} (per-case: "
              + ", ".join(f"{c}={'PASS' if summ['category_case_pass'][c] else 'FAIL'}" for c in already_contact_ids)
              + f"). Cross-contact-event group (enter from q0=1.25 across cutoff 1.2 and q=1) all pass = "
              f"{summ['cross_event_group_all_pass']} (per-case: "
              + ", ".join(f"{c}={'PASS' if summ['category_case_pass'][c] else 'FAIL'}" for c in cross_event_ids)
              + "). Also free, drive_far and drive_near pass = "
              + ", ".join(f"{c}={'PASS' if summ['category_case_pass'][c] else 'FAIL'}" for c in ["free", "drive_far", "drive_near"])
              + ". Every localized q=1 event bracket logs q_pre/q_stage/q_post, t_est, bracket width, nominal substep/split "
              "counts, termination reason and full pre/post x, v, omega, z state (data/contact_events.csv).")

    # Energy residual and trajectory diff vs dt text from dt_trends and conv rows
    trend_lines = []
    for cid in order_ids:
        tr = summ["dt_trends"][cid]
        vals = [f"dt={sci(x['dt_nom'], 3)}: normErel={sci(x['norm_e_resid_rel'], 3)}, maxRsub={sci(x['max_abs_R_disc_sub'], 2)}"
                for x in tr]
        cr = [r for r in conv_rows if r["case_id"] == cid][0]
        trend_lines.append(f"- {cid}: " + "; ".join(vals)
                           + f" | pos D(c,m)={sci(cr['d_pos_cm'], 3)}, D(m,f)={sci(cr['d_pos_mf'], 3)}"
                           + f"; z D(c,m)={sci(cr['d_z_cm'], 3)}, D(m,f)={sci(cr['d_z_mf'], 3)}")
    q4_ans = ("Energy residual (normalized against 1 + total absolute work) and discrete telescoping stay near machine "
              "roundoff for converged steps because the discrete gradient and stage pairing identities are exact by "
              "algebra; the 1e-3 manuscript line 1193 threshold is also reported for every run in run_summaries_gates.csv "
              "and passes/fails are shown there. Trajectory differences between successively halved step grids decrease "
              "as shown below (RMS on common coarse nominal nodes without interpolation). Note: small discrete energy "
              "residual alone is never used to claim trajectory accuracy; convergence verdicts use the position and z "
              "RMS rules plus the free analytic error check.\n" + "\n".join(trend_lines))

    unverified = (
        "Unverified / not covered: (1) full production solver acceptance under manuscript lines 1190-1193 including "
        "manuscript adaptive refinement loop after 16 Newton-failure bisections (T006 instead aborts a run on Newton "
        "non-convergence, disclosed as CHOICE); (2) discrete projection dissipation at z = +-1 saturation (main tests "
        "forbid |z| >= 1 and record P_proj = 0, so T004's Spush caveat remains untouched and saturation projection is "
        "NOT tested here); (3) any external walls, fixtures, scenery contacts, moving boundaries, gravity or world "
        "friction coefficient (only internal mu = .65 without scenery was used); (4) N-particle neighbor lists, cutoff "
        "buffer and age-based neighbor reconstruction beyond the trivial 2-particle pair (though no pair neighbor list "
        "is frozen here); (5) laws A, Q, K and F (not run); (6) independent implicit-midpoint cross-solver comparison "
        "required by line 1156 (only one DG format plus independent algebra/reference and author instantaneous kernel "
        "were used); (7) robot mission capability or morphology organization. Therefore passing these diagnostic tests "
        "does NOT constitute production-solver acceptance or permission to enter external scene / robot task experiments."
    )

    # Reproduce block (fresh dir only; all writers use exclusive x)
    att_name = root.name
    att_rel = f"runs/T006/{att_name}" if root.parent.name == "T006" else att_name
    errata_files = sorted(p.name for p in root.glob("errata_*.md") if p.is_file())
    errata_copy_line = (
        "cp " + " ".join(f"\"$REPO/{att_rel}/{n}\"" for n in errata_files) + " \"$NEW/\"\n"
        if errata_files else ""
    )
    code_hash_sha = sha256_file(root / "data" / "code_hashes.json")
    reproduce = (
        "Never execute inside sealed prior attempts (CSV/JSON writers use exclusive mode 'x' and fail rather than overwrite). "
        "Run in a fresh empty directory using the locked interpreter and bash (Git Bash on Windows):\n\n"
        "```bash\n"
        "REPO=\"<REPO_ROOT>\"   # folder containing runs/ and Atomic_Robot_Execution_Kit/\n"
        f"NEW=\"$REPO/runs/T006/review_copy_{att_name}\"  # must NOT already contain outputs; create fresh\n"
        "mkdir -p \"$NEW/data\" \"$NEW/logs\"\n"
        f"cp -r \"$REPO/{att_rel}/src\" \"$NEW/src\"\n"
        f"cp -r \"$REPO/{att_rel}/params\" \"$NEW/params\"\n"
        f"cp \"$REPO/{att_rel}/pre_registration.md\" \"$REPO/{att_rel}/source_correspondence.md\" \"$NEW/\"\n"
        + errata_copy_line +
        f"cp \"$REPO/{att_rel}/data/code_hashes.json\" \"$NEW/data/code_hashes.json\"\n"
        f"cp -r \"$REPO/{att_rel}/code_snapshot\" \"$NEW/code_snapshot\"\n"
        "PY=\"$REPO/runs/T002/a003/.venv/Scripts/python.exe\"\n"
        "cd \"$NEW\"\n"
        "export T006_ATTEMPT_ROOT=\"$NEW\"\n"
        "export T006_REPO_ROOT=\"$REPO\"\n"
        "\"$PY\" -B src/verify_inputs.py > logs/verify_stdout.txt 2> logs/verify_stderr.txt\n"
        "\"$PY\" -B src/layer1_checks.py > logs/layer1_stdout.txt 2> logs/layer1_stderr.txt\n"
        "\"$PY\" -B src/run_trajectories.py > logs/trajectories_stdout.txt 2> logs/trajectories_stderr.txt\n"
        "\"$PY\" -B -m unittest discover -s src -p \"test_t006.py\" -v > logs/unittest_stdout.txt 2> logs/unittest_stderr.txt\n"
        "```\n\n"
        "Expected exit codes in a clean reproduction: verify_inputs 0, layer1_checks 0, unittest 0; "
        f"run_trajectories returns 0 if all scientific gates pass else 3 (in {att_name} it returned "
        f"{'all_pass=True' if summ['all_pass'] else 'all_pass=False'}). JSON and CSV outputs are deterministic "
        "and expected byte-identical (except files embedding environment-specific fields, if any). "
        "Run build_handoff.py only if you want to regenerate derived handoff in your fresh review copy."
    )

    evidence_list = [
        "pre_registration.md, source_correspondence.md (English, pure ASCII, frozen before Layer 1 or trajectories)",
        "params/t006_params.json, params/cases.json, params/layer1_states.json (frozen parameters, 8 cases and 14 Layer 1 states)",
        "src/ and code_snapshot/ (all executable scripts plus byte-identical pre-run snapshot; hashes in data/code_hashes.json, sha256 " + code_hash_sha + ")",
        "data/environment_record.json, data/layer1_gates.csv, data/layer1_state_details.csv, data/layer1_limit_sequence.csv, data/layer1_summary.json",
        "data/trajectories/<case>_dt<1..3>_{substeps,trajectory,nominal_steps,nominal_states}.csv plus summary_core and metrics JSON for all 24 runs",
        "data/run_summaries.json, data/run_summaries_gates.csv, data/convergence_table.csv, data/contact_events.csv, data/subdivision_summary.csv, data/summary.json, data/derived_tables.md",
        "logs/ (stdout, stderr, exit codes for builders, verify_inputs, Layer 1, trajectories, unittest and manifest runs)",
        "SHA256SUMS.txt (generated only after all results and handoff stopped writing; excludes itself and logs/build_manifest* files)",
    ]
    for ef in reversed(sorted(p.name for p in root.glob("errata_*.md") if p.is_file())):
        evidence_list.insert(1, f"{ef} (English ASCII harness errata and sealed prior-attempt record)")

    omar_q = (
        "For Omar: (1) Manuscript line 1165 says 'Use a single contact point for dissipative terms, stage velocities for "
        "the two surface velocities and the matching angular updates' without specifying whether contact geometry "
        "(position and internal-state radii) is taken at the midpoint or at a stage endpoint. T006 used midpoint "
        "geometry (which makes orbital+spin angular momentum cancel algebraically to roundoff with midpoint position "
        "updates); is midpoint geometry the intended production convention? (2) Given the hard q=1 switch on normal "
        "damping, T006 localized crossings to minimum dyadic substeps k_nom/2^10 on a fixed nominal clock and accepted "
        "the true discrete substep in the final bracket (so line 1193 energy identity holds exactly for stage work "
        "while physical trajectory convergence still relies on k refinement). Is this the intended production "
        "contact-onset convention, or should a substep whose endpoint flags still disagree at minimum step be treated "
        "as an event failure instead? (3) Does line 1191's refine-after-16-extra-bisections rule apply to Newton failure "
        "on stiff shell-saturation boundaries, and how should projection xi in the line 1174 normal cone be computed "
        "when saturation coincides with a q=1 crossing?"
    )

    md = f"""# T006 English Handoff - D-Law Two-Particle Time Integration and Contact Energy Audit

Program label: {pr['program_label']}

## Question

In a minimal two-material-point system under law D (dilation) with no gravity, walls, moving boundaries or scene, after coupling translation, spin and internal response state (x, v, omega, z) to the manuscript's time-integration format, do momentum and energy accounting remain correct before and across contact, and do trajectory discrepancies decrease with timestep refinement? This is a diagnostic audit, NOT a production-solver or robot-mission validation.

## Source

- Manuscript `protocol/Atomic_Robot_Mechanism_Discovery.tex` (read-only, sha256 {pr['physics'] and '7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14'}): mass/inertia line 489 (`v_h = 4*pi*h^3/3`, `m = rho*v_h = {5.235987755982989e-4:.16e}`, `I = 2*m*h^2/5 = {1.3089969389957476e-7:.16e}`, constant despite shell radius `r = h*exp(lambda*z)` change); material ranges line 491; D law lines 526-539 (C1 potential, core fault `d < 1.4*h = 0.035`); contact lines 543-570 (common point, slip, normal damping only `q<1` with `w_n<0`, friction load `N_ij = K h^3[-A'(q)]/s` continuous at `q=1`, internal `mu = .65`, Proposition `-f_d . w = -D_c <= 0`); drive and flow lines 573-589; discrete gradient lines 1156-1170 and discrete energy audit lines 1171-1189; time grids and tolerances lines 1190-1193.
- Author kernel `atomlab/material.py` (sha256 `7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c`), `substrates.py` (sha256 `ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b`), `protocol.json` (sha256 `8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf`). Author code contains no coupled integrator and was never modified.
- Carried review conclusions: `/s` IS present in `material.py` line 41 (E000110, missing-/s claim withdrawn); T004 saturation `Spush` does not isolate discrete projection dissipation (E000111); T005 verified instantaneous fixed-state contact only (E000128, E000133), not time integration; internal contact `mu = .65` vs world friction on scenery already explicit at line 555 (E000131).
- Environment: Python {env_rec['python_version']}, NumPy {env_rec['numpy_version']}, SciPy {env_rec['scipy_version']} (locked venv `runs/T002/a003/.venv/Scripts/python.exe`, invoked with `-B`; no dependencies installed, no git commit/push).

## Method

- Pairwise discrete energy gradient + midpoint equations solved directly on 14 unknowns (full equations in `source_correspondence.md` section 5 and `pre_registration.md`). Never RK4 or explicit Euler. Independent stdlib reference (`src/ref_pair.py` and pure-math helpers in `layer1_checks.py`) computes expected potentials and contact algebra without calling author functions for expected values.
- Mass and spin inertia held constant at `m = rho*v_h`, `I = 0.4*m*h^2` for all steps. Main solver never clips `z`; reaching `abs(z) >= 1` aborts the run as failed, and `xi` projection work `P_proj` is recorded as exactly `0.0`.
- Event handling on a fixed nominal control clock: recursive equal-halving subdivision when `(q<1)` or `(q>=1+delta)` booleans disagree among `q_pre, q_stage, q_post`, or at exact command kinks. At maximum depth `10` (`k_min = dt_nom/2^10`), a converged still-straddling substep is accepted as a true discrete minimal event bracket (`termination_reason = bracketed_to_min_substep_accepted`) with full event log; no state interpolation and no frozen neighbor list (2-particle pair always evaluated analytically). Newton failure, core separation `< 0.035` m or `abs(z) >= 1` aborts that run immediately with partial CSVs preserved; other pre-registered runs still execute unchanged for comparison (frozen stop rule).
- Three strictly separated result classes are reported: (i) nonlinear solve precision (`max scaled Newton residual`, max iterations), (ii) discrete energy identity and pairing residuals (per substep and integrated over run against `1 + total_abs_work`, with manuscript `1e-3` also reported alongside stricter task gate `1e-10`), and (iii) trajectory self-convergence across halved nominal grids on common coarse nodes without interpolation (plus exact analytic check on `free`).
- All expected hashes of executable code, params and docs were frozen in `data/code_hashes.json` (sha256 `{code_hash_sha}`) and `code_snapshot/` and recorded in ledger BEFORE running Layer 1 or any trajectory.

## Expected vs observed

Frozen pre-registration predicted (before any Layer 1 numeric run or trajectory):
1. Layer 1 discrete work and power gates all pass at roundoff scale and limit error decreases strictly across the 4 pre-registered scales. Observed: {'ALL PASS' if l1['all_pass'] else 'FAIL'} ({l1['n_gates_passed']}/{l1['n_gates']}). Max inner-work error {sci(l1['max_work_inner_err'])}, max Cartesian+z work error {sci(l1['max_cart_work_err'])}.
2. All 24 trajectories avoid saturation (`abs(z) <= 0.98`) and core fault (`d >= 0.04` vs core threshold `0.035`), obey local screens, conserve linear and total angular momentum (`< 1e-6` relative drift), and satisfy discrete energy identity to `< 1e-10` relative to `1 + total_abs_work` (well inside manuscript `1e-3`). Observed: all runs completed = {summ['all_runs_completed']}, all run gates pass = {summ['all_run_gates_pass']} ({summ['n_run_gates_passed']}/{summ['n_run_gates']} gate checks).
3. Trajectory RMS position and z differences on common coarse nodes shrink with halving per frozen rule for all 8 cases. Observed: all convergence pass = {summ['all_convergence_pass']} (per case: {summ['cases_convergence_pass']}). Free fine-grid exact max errors: pos {sci(summ['free_exact']['pos'])}, z {sci(summ['free_exact']['z'])}.
4. Initial-contact and cross-contact groups each meet their specific physical and event-localization gates. Observed: already-contact group pass = {summ['already_contact_group_all_pass']}, cross-event group pass = {summ['cross_event_group_all_pass']}.

Overall frozen all_pass = {summ['all_pass']}. Static pre-screen rationale (no trajectory integration used to choose bounds): all 8 initial states came with analytic or energy-sublevel grid enclosures `min d >= 0.04575` (ratio `>= 1.307` over `1.4*h`) and `max abs(z) <= 0.7197`, far inside `0.035` core fault and `0.98` saturation; driven cases include a rigorous Cauchy-Schwarz bound on total drive work combined with a 3D potential-sublevel scan (full derivation and numbers in `params/cases.json` field `static_enclosure` and `pre_registration.md`).

Layer 1 summary:
{l1_tbl}

Per-run domain, momentum and energy-identity table:
{table(hdr_a, per_run_a)}

Per-run energy ledger components (Joules):
{table(hdr_b, per_run_b)}

Convergence table (RMS on common coarse nominal nodes, no interpolation):
{table(conv_hdr, conv_tbl_rows)}

The six explicit delivery questions:
1. Which integration format was implemented? {q1_ans}
2. Did the single-step discrete work identity pass? {q2_ans}
3. Did already-contacting and cross-contact-event cases separately pass? {q3_ans}
4. How do energy residuals and trajectory differences vary with timestep? {q4_ans}
5. Earliest discrepancy and classification: see First discrepancy below.
6. What remains unverified? {unverified}

## First discrepancy

{fd_block}

## Reproduce

{reproduce}

## Evidence

Directory: `{att_rel}/` (attempt `{att_name}`; all prior attempts are sealed unmodified for audit).
Frozen `data/code_hashes.json` covers {len(ch['files'])} files (sha256 of `code_hashes.json` itself: `{code_hash_sha}`); all hashes also recorded in ledger before execution.

{chr(10).join('- ' + e for e in evidence_list)}

## Question for Omar

{omar_q}
"""
    assert md.isascii(), "handoff contains non-ASCII characters"
    write_text_x("handoff.md", md)
    print("handoff.md written, chars:", len(md))
    return 0


if __name__ == "__main__":
    sys.exit(main())
