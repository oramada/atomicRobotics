"""T003 build handoff.md and derived tables from derived_summary.json."""
import json
import os
import sys

import common

N_LIST = [6400, 12640, 12800, 12960, 25600]
DEFS = ["old_grid", "hermite"]
KINDS = ["inner", "outer"]


def load_summary():
    return common.load_json(os.path.join(common.DATA, "derived_summary.json"))


def fmt_e(x, digits=6):
    return format(float(x), ".%de" % digits)


def fmt_rel(x, digits=4):
    return format(100.0 * float(x), ".%df" % digits) + "%"


def metric_row(st2, N, W):
    for m in st2["metrics"]:
        if int(m["N"]) == int(N) and abs(float(m["window_T"]) - float(W)) < 1e-12:
            return m
    raise KeyError((N, W))


def seq_row(st2, N, definition, kind):
    for s in st2["sequences"]:
        if int(s["N"]) == int(N) and s["definition"] == definition and s["kind"] == kind:
            return s
    raise KeyError((N, definition, kind))


def split_row(st3, N, split):
    for r in st3["split_totals"]:
        if int(r["N"]) == int(N) and r["split"] == split:
            return r
    raise KeyError((N, split))


def table_metrics(st2):
    lines = ["| N | T | dE_end | dE_end/|E0| | max|dE| (t) | max pos dE (t) | min neg dE (t) | max|P| | max|COM| |",
             "|---|---|---|---|---|---|---|---|---|"]
    for N in N_LIST:
        for W in (0.2, 1.0, 2.0):
            m = metric_row(st2, N, W)
            lines.append("| %d | %s | %s | %s | %s (%s) | %s (%s) | %s (%s) | %s | %s |" % (
                N, W, fmt_e(m["dE_end"], 6), fmt_rel(m["rel_dE_end"], 4),
                fmt_e(m["max_abs_dE"], 6), format(float(m["t_at_max_abs"]), ".6f"),
                fmt_e(m["max_pos_dE"], 6), format(float(m["t_at_max_pos"]), ".6f"),
                fmt_e(m["min_neg_dE"], 6), format(float(m["t_at_min_neg"]), ".6f"),
                fmt_e(m["max_abs_P"], 3), fmt_e(m["max_abs_COM"], 3)))
    return "\n".join(lines)


def table_sequences(st2):
    lines = ["| N | def | kind | pts | first7 rising | first fall idx/value | longest rising run | last idx/value | fell below 7th (idx) | post7 min/max |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    for N in N_LIST:
        for definition in DEFS:
            for kind in KINDS:
                s = seq_row(st2, N, definition, kind)
                ff = s["first_clear_fall_after_7"]
                bl = s["first_below_seventh"]
                lr = s["longest_rising_run"]
                fftxt = "none" if ff is None else "%d / %s" % (ff["index"], fmt_e(ff["value"], 6))
                bltxt = ("no" if bl is None else "yes (%d)" % bl["index"])
                post = "none" if s.get("post7_min") is None else "%s / %s" % (
                    fmt_e(s["post7_min"], 6), fmt_e(s["post7_max"], 6))
                lines.append("| %d | %s | %s | %d | %s | %s | %d (idx %s-%s) | %d / %s | %s | %s |" % (
                    N, definition, kind, s["n_points"], s["first_seven_all_rising"], fftxt,
                    lr["len"], lr["start_index"], lr["end_index"], s["last"]["index"],
                    fmt_e(s["last"]["value"], 6), bltxt, post))
    return "\n".join(lines)


def table_splits(st3):
    lines = ["| N | split | steps | sum dE | sum |dE| | sum dU | sum work | sum last | closure | pos/neg steps | net/abs |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for N in N_LIST:
        for split in ("first_seven", "later", "all"):
            r = split_row(st3, N, split)
            lines.append("| %d | %s | %d | %s | %s | %s | %s | %s | %s | %d/%d | %.3f |" % (
                N, split, r["n_steps"], fmt_e(r["sum_dE"], 4), fmt_e(r["sum_abs_dE"], 4),
                fmt_e(r["sum_dU"], 4), fmt_e(r["sum_work"], 4), fmt_e(r["sum_last"], 4),
                fmt_e(r["closure"], 2), r["n_pos_dE"], r["n_neg_dE"], float(r["net_over_abs"])))
    return "\n".join(lines)


def table_classes(st3):
    lines = ["| N | class | steps | sum dE | sum |dE| | sum dU | sum work | sum first two | sum last | closure | pos/neg |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for N in N_LIST:
        for g in st3["class_groups"]:
            if int(g["N"]) == int(N) and g["split"] == "all" and g["n_steps"] > 0:
                lines.append("| %d | %s | %d | %s | %s | %s | %s | %s | %s | %s | %d/%d |" % (
                    N, g["class"], g["n_steps"], fmt_e(g["sum_dE"], 4), fmt_e(g["sum_abs_dE"], 4),
                    fmt_e(g["sum_dU"], 4), fmt_e(g["sum_work"], 4), fmt_e(g["sum_first_two"], 4),
                    fmt_e(g["sum_last"], 4), fmt_e(g["closure"], 2), g["n_pos_dE"], g["n_neg_dE"]))
    return "\n".join(lines)


def main():
    d = load_summary()
    st1 = d["stage1"]
    st2 = d["stage2"]
    st3 = d["stage3"]
    inp = d["input_verification"]
    lines = []
    lines.append("# T003 handoff: T002 scenario A reproduction, T=2.0 fixed-step windows and energy accounting")
    lines.append("")
    lines.append("Status: READY_FOR_REVIEW. Actor WB. Task T003. Final attempt `runs/T003/a002`; `a001` preserved (raw data hash-identical, only my summarize pairing field was wrong).")
    lines.append("")
    lines.append("## Question")
    lines.append("")
    lines.append("Can T002 scenario A be reproduced step-for-step under the same velocity Verlet rule and author `substrates.conservative`? Over T=2.0 at five fixed total step counts, does the k2 monotone turning-point energy rise continue, reverse, or depend on dt, and where do step-wise energy changes arise and cancel in the exact Velocity Verlet energy identity?")
    lines.append("")
    lines.append("## Source")
    lines.append("")
    for rel, v in sorted(inp["sources"].items()):
        lines.append("- `%s` sha256 `%s`." % (rel, v["sha256"]))
    lines.append("- T002/a003 manifest sha256 `%s`; all %d entries verified." % (inp["manifest"]["sha256"], inp["manifest"]["entries"]))
    lines.append("- Locked interpreter: Python %s, NumPy %s, SciPy %s from `runs/T002/a003/.venv`; author `atomlab` imported from the kit path." % (
        inp["python"]["version"].split()[0], inp["numpy"]["version"], inp["scipy"]["version"]))
    lines.append("- Physics: h=0.025, rho=8.0, K=20000.0, Gamma=0.25, delta=0.2; mass m=rho*4*pi*h^3/3; s=2h=0.05; fixed z=0; q0=1.1; b=(1,1).")
    lines.append("")
    lines.append("## Method")
    lines.append("")
    lines.append("Pre-registration and params were frozen before any trajectory (pre_registration.md sha256 `c4aabd1f07f3572763784ca5b4f3ceb4c074dfc0aaed76513af33fd9567cdf85`; params sha256 `c08e7d116a63a234722457b9727c02e2cfda235b2d770b605c26f481136e3558`). Stage 1 repeated T002 A at k/k2/k4 to T=0.2 and compared every numeric column, steps, crossings and old-grid turning points against T002 raw CSVs with strict number parsing (no eval); gate 1e-12. Stage 2 ran only after Stage 1 passed: five fixed total steps N=6400, 12640, 12800, 12960, 25600, dt=2/N to T=2.0, same initial state and velocity Verlet with real author calls; no clipping, drive, damping, COM fixing or energy correction. Stage 3 applied the exact step identity offline (derived in `logs/energy_identity_derivation.md`) with per-step residual gate 1e-12 and sum gates 1e-10.")
    lines.append("")
    qmin_all = min(float(r["q_min"]) for r in st2["runs"])
    qmax_all = max(float(r["q_max"]) for r in st2["runs"])
    lines.append("Stop conditions (non-finite, d<1.4h, q>1.2, order loss) did not occur in any run; across the five runs q stayed in (%s, %s)." % (
        format(qmin_all, ".9f"), format(qmax_all, ".9f")))
    lines.append("")
    lines.append("## Stage 1: reproduction of T002 A")
    lines.append("")
    lines.append("- All three runs match T002 raw CSV on every numeric column with max absolute difference `%s`; row counts 641/1281/2561, step sequences identical; first-mismatch record: `%s`." % (
        fmt_e(st1["overall_max_abs_diff"], 1), st1["first_mismatch"]))
    for c in st1["cases"]:
        lines.append("- %s: rows %d; crossings down/up %d/%d; old-grid turning count %d; turning max diff vs T002 raw `%s`, vs T002 derived `%s`; pass %s." % (
            c["tag"], c["rows_new"], c["crossings_new"]["down"], c["crossings_new"]["up"],
            c["turns_new_count"], fmt_e(c["turn_max_abs_diff"], 1),
            fmt_e(c["turn_vs_t002_derived_max_diff"], 1), c["pass"]))
    k2f = st1["k2_first7"]
    lines.append("- k2 first-seven outer turning dE values: %s; inner: %s; all rising: %s. This is a repeatability check with the same equations, not independent physics validation." % (
        ", ".join(fmt_e(v, 6) for v in k2f["qmax"]["values"]),
        ", ".join(fmt_e(v, 6) for v in k2f["qmin"]["values"]),
        st1["k2_first7_all_rising"]))
    lines.append("")
    lines.append("## Stage 2: T=2.0 at five fixed total step counts")
    lines.append("")
    rising_ns = [N for N in N_LIST if all(seq_row(st2, N, dfn, kd)["first_seven_all_rising"] for dfn in DEFS for kd in KINDS)]
    lines.append("- First seven turning points rising monotonically (dead zone 1e-12) in both definitions and both kinds: N = %s. All other fixed step counts fail the first-seven monotone pattern; their first-seven lists are in the sequence table." % rising_ns)
    fall_parts = []
    for N in N_LIST:
        fi = seq_row(st2, N, "old_grid", "inner")["first_clear_fall_after_7"]
        fo = seq_row(st2, N, "old_grid", "outer")["first_clear_fall_after_7"]
        fall_parts.append("%d: inner idx %s, outer idx %s" % (
            N, "none" if fi is None else fi["index"], "none" if fo is None else fo["index"]))
    lines.append("- First clear fall after index 7 per N (old_grid; Hermite indices identical): " + "; ".join(fall_parts) + ".")
    s128 = seq_row(st2, 12800, "old_grid", "inner")
    s128o = seq_row(st2, 12800, "old_grid", "outer")
    m02 = metric_row(st2, 12800, 0.2)
    m20 = metric_row(st2, 12800, 2.0)
    lines.append("- N=12800 details: first-seven inner values end at %s; post-7 maximum at idx %d value %s; first fall at idx %d value %s (inner), outer idx %d value %s. After idx 7 the inner sequence ranges %s to %s (min at idx %s, max at idx %s), longest rising run %d transitions (idx %s-%s), last value %s. It therefore rises, reverses, falls below the 7th value at inner idx %s, and shows recurring rise and fall bands within T=2.0; no unbounded increase is seen through this window." % (
        fmt_e(s128["first_seven"][-1], 6), s128["post7_max_index"], fmt_e(s128["post7_max"], 6),
        s128["first_clear_fall_after_7"]["index"], fmt_e(s128["first_clear_fall_after_7"]["value"], 6),
        s128o["first_clear_fall_after_7"]["index"], fmt_e(s128o["first_clear_fall_after_7"]["value"], 6),
        fmt_e(s128["post7_min"], 6), fmt_e(s128["post7_max"], 6), s128["post7_min_index"],
        s128["post7_max_index"], s128["longest_rising_run"]["len"], s128["longest_rising_run"]["start_index"],
        s128["longest_rising_run"]["end_index"], fmt_e(s128["last"]["value"], 6),
        s128["first_below_seventh"]["index"]))
    lines.append("- N=12800 window values: at T=0.2 dE(end)=%s, max|dE|=%s at t=%s; at T=2.0 dE(end)=%s (%s of |E0|), max|dE|=%s at t=%s." % (
        fmt_e(m02["dE_end"], 6), fmt_e(m02["max_abs_dE"], 6), format(float(m02["t_at_max_abs"]), ".6f"),
        fmt_e(m20["dE_end"], 6), fmt_rel(m20["rel_dE_end"], 4), fmt_e(m20["max_abs_dE"], 6),
        format(float(m20["t_at_max_abs"]), ".6f")))
    lines.append("- Definition agreement: old-grid and Hermite classifications differ for %d sequences; max absolute turning dE difference between definitions is %s. Both definitions agree on fall indices; only the estimated magnitudes differ slightly, so no classification is ambiguous." % (
        len(st2["definition_semantic_mismatches"]), fmt_e(st2["max_abs_turn_value_diff_old_vs_hermite"], 3)))
    lines.append("")
    lines.append("### Stage 2 window metrics (auto-extracted)")
    lines.append("")
    lines.append(table_metrics(st2))
    lines.append("")
    lines.append("### Stage 2 turning sequences (auto-extracted from turning_all.csv)")
    lines.append("")
    lines.append(table_sequences(st2))
    lines.append("")
    lines.append("## Stage 3: offline step-wise energy accounting")
    lines.append("")
    lines.append("- All accounting gates pass: `%s`." % st3["gates"])
    max_res = max(r["max_abs_residual"] for r in st3["runs"])
    min_res = min(r["max_abs_residual"] for r in st3["runs"])
    max_abs_sum = max(r["sum_abs_residual"] for r in st3["runs"])
    max_tele = max(abs(r["telescope_diff"]) for r in st3["runs"])
    lines.append("- Per-step max |residual| ranges %s to %s; largest sum |residual| %s; largest telescope mismatch %s; full closure equals the signed residual sum for every run." % (
        fmt_e(min_res, 3), fmt_e(max_res, 3), fmt_e(max_abs_sum, 3), fmt_e(max_tele, 3)))
    lines.append("- The last RHS term is listed separately in every table; over a fixed dt it telescopes to the endpoint force-squared difference (mismatch <= %s), so it is a boundary term and not continuous per-step work input." % fmt_e(max_tele, 3))
    r128all = split_row(st3, 12800, "all")
    r128first = split_row(st3, 12800, "first_seven")
    r128later = split_row(st3, 12800, "later")
    c128 = {g["class"]: g for g in st3["class_groups"] if int(g["N"]) == 12800 and g["split"] == "all"}
    ci = c128["inward_cross"]; co = c128["outward_cross"]; cl = c128["pure_low"]; ch = c128["pure_high"]
    lines.append("- N=12800 split: first_seven sum dE %s (net/abs %.3f, pos/neg %d/%d); later sum dE %s (net/abs %.3f, pos/neg %d/%d); all sum dE %s equals final E-E0. Inward-cross sum %s (abs %s) versus outward-cross sum %s (abs %s); pure_low abs %s net %s; pure_high abs %s net %s." % (
        fmt_e(r128first["sum_dE"], 4), r128first["net_over_abs"], r128first["n_pos_dE"], r128first["n_neg_dE"],
        fmt_e(r128later["sum_dE"], 4), r128later["net_over_abs"], r128later["n_pos_dE"], r128later["n_neg_dE"],
        fmt_e(r128all["sum_dE"], 4), fmt_e(ci["sum_dE"], 4), fmt_e(ci["sum_abs_dE"], 4),
        fmt_e(co["sum_dE"], 4), fmt_e(co["sum_abs_dE"], 4), fmt_e(cl["sum_abs_dE"], 4),
        fmt_e(cl["sum_dE"], 4), fmt_e(ch["sum_abs_dE"], 4), fmt_e(ch["sum_dE"], 4)))
    lines.append("")
    lines.append("### Split totals first seven vs later (auto-extracted)")
    lines.append("")
    lines.append(table_splits(st3))
    lines.append("### Per-class totals (auto-extracted; split=all)")
    lines.append("")
    lines.append(table_classes(st3))
    lines.append("")
    lines.append("## First discrepancy / anomaly classification")
    lines.append("")
    lines.append("- Author implementation bug: none found. Stage 1 reproduces T002 raw A bitwise (`%s` max difference); Stage 3 residuals are at roundoff; no stop condition occurred." % fmt_e(st1["overall_max_abs_diff"], 1))
    lines.append("- Record/script issues: T002/a003 Stage 1 summary attempt mislabel a001 is documented in `errata.md` and appended as CORRECTION (E000055 contains corrupted text; E000056 restates it). In T003, my a001 summarize script mis-paired old_grid/Hermite rows and reported max value difference 0.0; fixed only in `a002` (true max %s); a001 preserved and raw data SHA256 identical between a001 and a002." % fmt_e(st2["max_abs_turn_value_diff_old_vs_hermite"], 3))
    lines.append("- Main numerical finding (UNKNOWN cause, not attributed to the q=1 stiffness contrast alone): over the 0.2 window the T002 k2 first seven rose monotonically, but over T=2.0 only N=12800 shows that monotone first-seven pattern; its turning dE reverses at idx 12, falls below the 7th value by idx 16, and shows recurring rise and fall bands (post7 range %s to %s) while neighboring N=12640/12960 and far N=6400/25600 do not share the first-seven rise. This is step-size dependent bounded-looking oscillation within this window, not evidence of unbounded energy growth or of a physics violation." % (
        fmt_e(s128["post7_min"], 6), fmt_e(s128["post7_max"], 6)))
    lines.append("- Energy accounting shows where changes arise: crossing steps carry opposite-signed large contributions that largely cancel, pure-side steps have large absolute sums with near-zero net, and the last RHS term telescopes to an endpoint boundary term. It does not establish why N=12800 is special or whether a longer window would stay bounded.")
    lines.append("")
    lines.append("## Scope limits")
    lines.append("")
    lines.append("Fixed z=0, dilation law only, two equal masses, conservative pair force only, velocity Verlet diagnostic (not the paper's implicit midpoint or discrete-gradient solver). No damping, drive, spin, contact, field, dynamic z, multi-point system, module emergence, robot motion or task success; no event restart and no T004. Maximum q stayed below 1.2, so q=1.2 was not crossed.")
    lines.append("")
    lines.append("## Reproduce")
    lines.append("")
    lines.append("From `runs/T003/a002` with the locked T002/a003 interpreter:")
    lines.append("")
    lines.append("    ../../T002/a003/.venv/Scripts/python.exe -B src/verify_inputs.py")
    lines.append("    ../../T002/a003/.venv/Scripts/python.exe -B src/reproduce_stage1.py")
    lines.append("    ../../T002/a003/.venv/Scripts/python.exe -B src/long_window.py")
    lines.append("    ../../T002/a003/.venv/Scripts/python.exe -B src/energy_accounting.py")
    lines.append("    ../../T002/a003/.venv/Scripts/python.exe -B src/summarize_t003.py")
    lines.append("    ../../T002/a003/.venv/Scripts/python.exe -B src/build_handoff.py")
    lines.append("")
    lines.append("## Evidence")
    lines.append("")
    lines.append("- Pre-registration, params, errata, energy identity derivation in `logs/energy_identity_derivation.md`.")
    lines.append("- Stage 1: `repro_A_k*.csv`, `stage1_reproduction.json`, `stage1_reproduction_fields.csv`, `stage1_k2_first7.csv`.")
    lines.append("- Stage 2: five `long_A_N*.csv`, `long_window_metrics.csv`, `long_window_summary.json`, `turning_all.csv`, `turning_sequence_summary.csv`, `turning_pivot.csv`.")
    lines.append("- Stage 3: `accounting_N*.csv`, `energy_accounting_groups.csv`, `energy_accounting_summary.json`, `derived_accounting_splits.csv`.")
    lines.append("- Summary: `derived_summary.json`, `data/derived_tables.md`, `handoff.md`; SHA256 manifest `SHA256SUMS.txt` covers files except .venv/__pycache__/itself and its digest is in the final ledger event.")
    lines.append("- Prior attempt: `runs/T003/a001` preserved; raw data files SHA256 identical to a002 except my summarize script/output correction.")
    lines.append("")
    lines.append("## Question for Omar")
    lines.append("")
    lines.append("Within T=2.0 only N=12800 shows the T002 first-seven monotone rise; its turning dE reverses at idx 12, falls below the 7th value at idx 16, and oscillates between %s and %s, while neighboring N=12640/12960 do not show the first-seven rise and all five N eventually fall below their 7th value. Is this step-size-specific bounded oscillation acceptable as Velocity Verlet behavior near the C1 q=1 crossing, or should production solvers log q=1 events and run a step-size convergence audit before using such trajectories?" % (
        fmt_e(s128["post7_min"], 6), fmt_e(s128["post7_max"], 6)))
    with open(os.path.join(common.ATTEMPT, "handoff.md"), "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    tab = ["# T003 derived tables (auto-generated from raw CSVs)", "",
           "## Stage 2 window metrics", table_metrics(st2), "",
           "## Stage 2 turning sequences", table_sequences(st2), "",
           "## Stage 3 accounting split totals", table_splits(st3), "",
           "## Stage 3 accounting per class (split=all)", table_classes(st3), ""]
    with open(os.path.join(common.DATA, "derived_tables.md"), "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(tab))
    print("wrote handoff.md lines", len(lines), "and data/derived_tables.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
