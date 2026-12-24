"""Build T004 handoff.md and derived tables from stored raw outputs (ASCII only)."""
import csv
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ATTEMPT = os.path.abspath(os.path.join(HERE, ".."))
DATA = os.path.join(ATTEMPT, "data")


def load(name):
    with open(os.path.join(DATA, name), "r", encoding="ascii") as fh:
        return json.load(fh)


def f(x):
    return repr(float(x))


def table(headers, rows):
    lines = ["| " + " | ".join(headers) + " |",
             "|" + "|".join(["---"] * len(headers)) + "|"]
    for row in rows:
        lines.append("| " + " | ".join(str(v) for v in row) + " |")
    return "\n".join(lines)


def main():
    s = load("summary.json")
    params = s["params"]
    main_rows = []
    for case in ["S0", "Splus", "Sminus", "S05", "Pnear05", "Pfar05"]:
        for tag in ["coarse", "fine"]:
            m = s["main"][case + "|" + tag]
            main_rows.append([
                case, tag, f(m["dt"]), f(m["deltaE"]), f(m["W_drive"]),
                f(m["D_mat"]), f(m["D_contact"]), f(m["residual"]),
                f(m["max_abs_z"]), f(m["clip_events"]), f(m["max_abs_loss"]),
                f(m["final_z1"]),
                f(m["max_abs_exact"]) if "max_abs_exact" in m else "-",
            ])
    conv_rows = [[k, f(v["R_coarse"]), f(v["R_fine"]), f(v["ratio"])]
                 for k, v in sorted(s["convergence"].items())]
    cmp_rows = []
    for k in sorted(s["comparisons"]):
        v = s["comparisons"][k]
        cmp_rows.append([k, f(v["max_abs_z_diff"]),
                         f(v["delta_Upair"]) if "delta_Upair" in v else "",
                         f(v["max_abs_Upair"]) if "max_abs_Upair" in v else ""])
    b_rows = []
    for name in ["Snearplus", "Snearminus", "Spush"]:
        m = s["boundary"][name]
        b_rows.append([name, f(m["final_z1"]), f(m["final_dz1"]), f(m["residual"]),
                       f(m["clip_events"]), f(m["clip_total"]),
                       f(m["max_abs_exact"]) if "max_abs_exact" in m else "-"])
    with open(os.path.join(DATA, "kernel_checks.csv"), "r", encoding="ascii") as fh:
        krows = list(csv.DictReader(fh))
    k_pass = sum(1 for r in krows if r["passed"] == "True")

    conv = s["convergence"]
    main_m = s["main"]
    cmp_far = s["comparisons"]["Pfar05_vs_S05_fine"]
    cmp_near = s["comparisons"]["Pnear05_vs_S05_fine"]
    sp = s["boundary"]["Spush"]

    md = []
    md.append("# T004 handoff: local scalar drive and energy accounting on the dilation law")
    md.append("")
    md.append("Status: READY_FOR_REVIEW. Actor WB. Task T004, final attempt `runs/T004/a001`. "
              "Scope is the minimal fixed-position local-drive check only; not a production solver, "
              "not solver acceptance, not robot or module evidence.")
    md.append("")
    md.append("## Question")
    md.append("")
    md.append("Does the author `material.internal` + dilation law implement the manuscript local "
              "drive `p_i = v_h chi_i gamma_i u(t)`, saturation at `z=+-1`, internal eta damping, "
              "contact-dissipation sign, `W(z)` plus pair potential, and the continuous energy "
              "identity `dE/dt = sum p_i dz_i/dt - sum v_h eta_i (dz_i/dt)^2 - D_c`? "
              "Can a minimal diagnostic integration confirm the power balance and converge with "
              "step size without changing the author code?")
    md.append("")
    md.append("## Source")
    md.append("")
    md.append("- `protocol/Atomic_Robot_Mechanism_Discovery.tex` sha256 "
              "`7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14`.")
    md.append("- `protocol.json` sha256 "
              "`8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf`.")
    md.append("- `atomlab/material.py` sha256 "
              "`7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c`.")
    md.append("- `atomlab/substrates.py` sha256 "
              "`ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b`.")
    md.append("- `tests/test_pair_physics.py` sha256 "
              "`0680b6193e68439e029feb8843818829dc9228a8629d1efc38fa7103ffc9fd91`.")
    md.append("- Locked interpreter: `runs/T002/a003/.venv/Scripts/python.exe`, Python 3.13.14, "
              "NumPy 2.3.5, SciPy 1.17.0; author `atomlab` imported from the kit path.")
    md.append("- Source-audit facts (details in `data/source_audit.md`): `material.internal` computes "
              "`drive=vol*chi*gamma*u`, checks `|u|<=1` and `|z|<=1` but does not check `|u_dot|<=8` "
              "or response-parameter ranges; `response` suppresses outward rate at `z=+-1` but does "
              "not project a discrete step; `energy` is `W + sum U_ij` while `substrates.potential` "
              "is pair-only; `loss=slip*damp` has the sign of dissipated contact power; `internal` "
              "has no moving-boundary/external-work term and no discrete projection ledger. A static "
              "reading also finds the tangential contact coefficient lacks the paper's `1/s_ij` "
              "factor (source-only, contact was not run). Existing `test_pair_physics.py` covers "
              "only static pair energy/force, balance/relabeling, finite-difference gradient and "
              "one-sided joins; it does not cover time, drive, saturation, energy accounting, "
              "contacts or moving boundaries.")
    md.append("")
    md.append("## Method")
    md.append("")
    md.append("Pre-registration sha256 `6e43876c82b5b9acd3a528e553007f64f2f49dfb8a988abd4b684d8a36c6eb2e`; "
              "params sha256 `c8773d6388dd0d70d1f58d70f61d4f1f3a29b7e2334ce0f64d5eb7a7b549237c`. "
              "Both were frozen before any trajectory. Physics from `protocol.json`: "
              "h=0.025, rho=8.0, K=20000.0, Gamma=0.25, delta=0.2, lambda=0.12, mu=0.65, epsilon=0.005. "
              "Default material `b=1, chi=1, eta=1, kappa=1, gamma=1`; fixed positions, v=0, spin=0, "
              "no contacts, no boundary motion, no controller. Single particles use the origin; pairs "
              "use distance `d=2h q` along `(0.6,0.8,0)` with `q=1.1` (near, interacting) or `q=1.5` "
              "(far, noninteracting).")
    md.append("")
    md.append("Static kernel checks call `material.internal` once at specified `(z,u)`. Time runs use "
              "a small **diagnostic** fixed-position RK4 for z only (explicitly not a production "
              "midpoint or discrete-gradient solver), with stage/final clipping to `[-1,1]` counted; "
              "`T=2.0`, `dt=0.04` (50 steps) and `dt=0.02` (100 steps); power and dissipation are "
              "integrated by composite Simpson on stored nodes. Residual is "
              "`R = Delta E - integral(power) + integral(diss_internal) + integral(loss_contact)`. "
              "Gates: kernel 1e-12, zero 1e-15, single exact 1e-5, identity |R|<=1e-8, convergence "
              "ratio >=4 for Splus/Sminus/S05/Pnear05, contact loss <=1e-15, pair symmetry 1e-12.")
    md.append("")
    md.append("## Expected vs observed")
    md.append("")
    md.append(f"All pre-registered gates passed: `all_pass={s['all_pass']}`, failures={s['failures']}. "
              f"Static kernel checks passed {k_pass}/{len(krows)}. `S0` stayed exactly zero "
              f"(`R={f(main_m['S0|fine']['residual'])}`).")
    md.append("")
    kp = next(r for r in krows if r["check"] == "K_plus")
    km = next(r for r in krows if r["check"] == "K_minus")
    md.append(f"`Splus` final z: coarse `{f(main_m['Splus|coarse']['final_z1'])}`, fine "
              f"`{f(main_m['Splus|fine']['final_z1'])}` against exact `0.8646647167633873` "
              f"(max exact error coarse/fine `{f(main_m['Splus|coarse']['max_abs_exact'])}` / "
              f"`{f(main_m['Splus|fine']['max_abs_exact'])}`); `Sminus` is its negative. "
              f"Positive and negative commands both give positive drive power: static `K_plus` "
              f"rate/power `{kp['rate']}`/`{kp['power']}`, `K_minus` rate/power "
              f"`{km['rate']}`/`{km['power']}`.")
    md.append("")
    md.append("Main residual and exact-error table:")
    md.append("")
    md.append(table(["case", "dt_tag", "dt", "deltaE", "W_drive", "D_mat", "D_contact",
                     "R", "max_abs_z", "clips", "max_abs_loss", "final_z1", "max_exact"], main_rows))
    md.append("")
    md.append("Step convergence (expected ~16 for fourth-order error):")
    md.append("")
    md.append(table(["case", "R_coarse", "R_fine", "ratio"], conv_rows))
    md.append("")
    md.append(f"Pair checks: `Pfar05` matches the single-particle trajectory exactly "
              f"(max z diff `{f(cmp_far['max_abs_z_diff'])}`, max |U_pair| "
              f"`{f(cmp_far['max_abs_Upair'])}`). `Pnear05` differs strongly: final z "
              f"`{f(cmp_near['final_z_pair'])}` vs single `{f(cmp_near['final_z_single'])}`, "
              f"delta U_pair `{f(cmp_near['delta_Upair'])}`, while delta W relative to single "
              f"`{f(cmp_near['delta_Wpair'])}`. Its total deltaE is negative "
              f"(`{f(main_m['Pnear05|fine']['deltaE'])}`) even though drive work is positive, "
              "because attractive pair binding energy is released; this is exactly why pair "
              "potential cannot be attributed to local drive power.")
    md.append("")
    md.append("Boundary summary:")
    md.append("")
    md.append(table(["case", "final_z1", "final_rate", "R", "clips", "clip_total", "max_exact"],
                    b_rows))
    md.append("")
    md.append(f"`Snearplus`/`Snearminus` stay interior with no clipping and match the exact solution "
              f"(final errors `{f(s['boundary']['Snearplus']['final_abs_exact'])}` / "
              f"`{f(s['boundary']['Snearminus']['final_abs_exact'])}`). `Spush` (kappa=0.5, "
              f"equilibrium 2) clips {sp['clip_events']} events, ends at z=`{f(sp['final_z1'])}` "
              f"with rate `{f(sp['final_dz1'])}`; its naive residual is `{f(sp['residual'])}`, "
              "which is not an identity failure but shows the unrecorded projection term "
              "`-xi^T Delta z` that the manuscript says must be reported separately.")
    md.append("")
    md.append("Added local tests: `src/test_local_drive.py`, five unittest methods cover static "
              "sign/saturation, input rejection, single energy identity, pair/single separation and "
              "active saturation projection; all five pass with the locked interpreter. "
              "`tests/test_pair_physics.py` in the repository was not modified.")
    md.append("")
    md.append("## First discrepancy")
    md.append("")
    md.append("No discrepancy in the pre-registered local-drive behavior: the author kernel matched "
              "every static check and all interior energy residuals converged at fourth order. "
              "Two ancillary discrepancies were found: (1) the optional new test script first run "
              "had a test-only KeyError (`arr['W_drive']` vs `arr['power']`), preserved as "
              "`logs/test_local_drive_v1_failed*` and fixed before the v2 5/5 pass; no trajectory "
              "or summary changed. (2) Source-only and not executed: `material.py` line 41 uses "
              "`-mu*k*a/sqrt(...)` for tangential contact without the `1/s_ij` present in the "
              "paper's `N_ij=K h^3[-A'(q)]/s_ij`; this is a contact-term question and must not be "
              "reported as a proven physics failure without a contact test.")
    md.append("")
    md.append("## Reproduce")
    md.append("")
    md.append("```")
    md.append("cd runs/T004/a001")
    md.append("../../T002/a003/.venv/Scripts/python.exe -B src/verify_inputs.py")
    md.append("../../T002/a003/.venv/Scripts/python.exe -B src/kernel_checks.py")
    md.append("../../T002/a003/.venv/Scripts/python.exe -B src/run_all.py")
    md.append("cd src")
    md.append("../../../T002/a003/.venv/Scripts/python.exe -B -m unittest test_local_drive -v")
    md.append("cd ..")
    md.append("../../T002/a003/.venv/Scripts/python.exe -B src/build_handoff.py")
    md.append("../../T002/a003/.venv/Scripts/python.exe -B src/build_manifest.py")
    md.append("sha256sum -c SHA256SUMS.txt")
    md.append("```")
    md.append("")
    md.append("## Evidence")
    md.append("")
    md.append("- `pre_registration.md`, `params/t004_params.json`, `data/source_audit.md`")
    md.append("- `data/kernel_checks.csv`, `data/kernel_validation.json`")
    md.append("- `data/trajectory_<case>_<dt>.csv` for S0/Splus/Sminus/S05/Pnear05/Pfar05 at "
              "coarse/fine and Snearplus/Snearminus/Spush at fine")
    md.append("- `data/residuals.csv`, `data/boundary_summary.csv`, `data/summary.json`")
    md.append("- `logs/` (stdout/stderr/exit codes, including preserved failed first test run)")
    md.append("- `src/` all scripts including `local_drive.py`, `run_all.py`, `test_local_drive.py`")
    md.append("- `SHA256SUMS.txt` manifest generated after this handoff; its digest is in the "
              "final ledger event")
    md.append("")
    md.append("Conclusion for solver entry: this step is not sufficient to enter full production "
              "solver implementation. The minimal local-drive and energy-accounting boundary is "
              "now reproducible and clear, but a production solver would still require an "
              "independent implicit-midpoint/discrete-gradient pair, contact and moving-boundary "
              "work, projection accounting, dynamic positions, and resolution of the source-level "
              "question below; ask Omar before implementing it.")
    md.append("")
    md.append("## Question for Omar")
    md.append("")
    md.append("Before entering a full production solver, should we first resolve the source-level "
              "contact tangential-coefficient discrepancy (code `-mu*k*a/sqrt(...)` lacking the "
              "paper's `1/s_ij` in `N_ij=K h^3[-A'(q)]/s_ij`) and confirm that `|u_dot|<=8`, "
              "response-parameter bounds, and the discrete projection-dissipation ledger are "
              "intended to be enforced by the solver layer rather than `material.internal`?")
    md.append("")
    with open(os.path.join(ATTEMPT, "handoff.md"), "w", encoding="ascii") as fh:
        fh.write("\n".join(md) + "\n")

    tables = ["# T004 derived tables", ""]
    tables.append("## Main residuals")
    tables.append(table(["case", "dt_tag", "dt", "deltaE", "W_drive", "D_mat", "D_contact",
                         "R", "max_abs_z", "clips", "max_abs_loss", "final_z1", "max_exact"], main_rows))
    tables.append("")
    tables.append("## Convergence")
    tables.append(table(["case", "R_coarse", "R_fine", "ratio"], conv_rows))
    tables.append("")
    tables.append("## Comparisons")
    tables.append(table(["key", "max_abs_z_diff", "delta_Upair", "max_abs_Upair"], cmp_rows))
    tables.append("")
    tables.append("## Boundary")
    tables.append(table(["case", "final_z1", "final_rate", "R", "clips", "clip_total", "max_exact"],
                        b_rows))
    with open(os.path.join(DATA, "derived_tables.md"), "w", encoding="ascii") as fh:
        fh.write("\n".join(tables) + "\n")
    print("handoff.md and data/derived_tables.md written")


if __name__ == "__main__":
    main()
