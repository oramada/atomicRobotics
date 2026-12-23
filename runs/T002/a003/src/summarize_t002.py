"""T002: derive compact handoff tables and checks from raw CSVs (no manual numbers)."""
import csv
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ATTEMPT = os.path.abspath(os.path.join(HERE, ".."))
DATA = os.path.join(ATTEMPT, "data")


def read_csv(name):
    with open(os.path.join(DATA, name), newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def main():
    s1 = json.load(open(os.path.join(DATA, "stage1_summary.json"), encoding="utf-8"))

    # ---- Stage 1 derived ----
    sc = read_csv("stage1_scalar_compare.csv")
    nr = read_csv("stage1_norm_checks.csv")
    fd = read_csv("stage1_fd_compare.csv")
    br = read_csv("stage1_boundary_author.csv")
    cr = read_csv("stage1_cases_raw.csv")

    scalar_by_source = {}
    for src in sorted(set(r["source"] for r in sc)):
        sub = [r for r in sc if r["source"] == src]
        w = max(sub, key=lambda r: float(r["abs_diff"]))
        scalar_by_source[src] = dict(max_abs_diff=float(w["abs_diff"]), quantity=w["quantity"],
                                     b_case=w["b_case"], q_target=w["q_target"],
                                     all_pass=all(r["passed"] == "True" for r in sub), n=len(sub))
    scalar_max = max(sc, key=lambda r: float(r["abs_diff"]))
    norm_keys = [k for k in nr[0] if k.endswith("_norm") or k.endswith("_abs")]
    norm_max = {}
    for k in norm_keys:
        w = max(nr, key=lambda r: float(r[k]))
        norm_max[k] = dict(value=float(w[k]), b_case=w["b_case"], q_target=w["q_target"])
    fd_worst_abs = max(fd, key=lambda r: float(r["diff_author"]))
    fd_worst_ratio = max(fd, key=lambda r: float(r["diff_author"]) / float(r["tolerance"]))
    # boundary
    bU = max(br, key=lambda r: float(r["U_diff_b1"]))
    bF = max(br, key=lambda r: float(r["radial_diff_b1"]))
    finest = [r for r in br if r["offset_q"] == "1e-07"]
    finest_abs = max(finest, key=lambda r: abs(float(r["secant_minus_slope_limit"])))
    finest_by_group = {}
    for r in finest:
        finest_by_group[r["b_case"] + "|q0=" + r["q0"] + "|" + r["side"]] = float(r["secant_minus_slope_limit"])
    q0_rows = {}
    for r in br:
        key = r["b_case"] + "|q0=" + r["q0"]
        if key not in q0_rows:
            q0_rows[key] = dict(U_limit=float(r["U_limit_side"]), slope_limit=float(r["slope_limit_side"]),
                                U_author_q0=float(r["U_author"]), radial_author_q0=float(r["radial_force_author"]))
    internal_rate_rows = []
    for r in cr:
        if r["b_case"] == "b1_1" or r["q_target"] == "0.9":
            internal_rate_rows.append(dict(
                b_case=r["b_case"], q_target=float(r["q_target"]),
                rate_x=float(eval(r["internal_rate"])[0]),
                grad_x=float(eval(r["internal_grad"])[0]),
                drive_x=float(eval(r["internal_drive"])[0]),
                loss=float(r["internal_loss"]), power=float(r["internal_power"]),
                energy=float(r["internal_energy"]),
            ))

    stage1_derived = dict(
        scalar=dict(n=len(sc), all_pass=all(r["passed"] == "True" for r in sc),
                    max_row=dict(abs_diff=float(scalar_max["abs_diff"]), source=scalar_max["source"],
                                 quantity=scalar_max["quantity"], b_case=scalar_max["b_case"],
                                 q_target=scalar_max["q_target"]),
                    by_source=scalar_by_source),
        norms=dict(n=len(nr), all_pass=all(r["passed"] == "True" for r in nr), max_by_key=norm_max),
        fd=dict(n=len(fd), all_pass=all(r["passed"] == "True" for r in fd),
                max_abs=dict(value=float(fd_worst_abs["diff_author"]), b_case=fd_worst_abs["b_case"],
                             q_target=fd_worst_abs["q_target"], step_tag=fd_worst_abs["step_tag"],
                             particle=fd_worst_abs["particle"], component=fd_worst_abs["component"]),
                worst_ratio=dict(value=float(fd_worst_ratio["diff_author"]) / float(fd_worst_ratio["tolerance"]),
                                 b_case=fd_worst_ratio["b_case"], q_target=fd_worst_ratio["q_target"],
                                 step_tag=fd_worst_ratio["step_tag"], particle=fd_worst_ratio["particle"],
                                 component=fd_worst_ratio["component"])),
        boundary=dict(n=len(br), all_pass=all(r["passed"] == "True" for r in br) if "passed" in br[0] else True,
                      max_U_diff=dict(value=float(bU["U_diff_b1"]), b_case=bU["b_case"], q0=bU["q0"], side=bU["side"], offset=bU["offset_q"]),
                      max_radial_diff=dict(value=float(bF["radial_diff_b1"]), b_case=bF["b_case"], q0=bF["q0"], side=bF["side"], offset=bF["offset_q"]),
                      finest_max_abs=dict(value=abs(float(finest_abs["secant_minus_slope_limit"])),
                                          signed=float(finest_abs["secant_minus_slope_limit"]),
                                          b_case=finest_abs["b_case"], q0=finest_abs["q0"], side=finest_abs["side"]),
                      finest_by_group=finest_by_group, q0_rows=q0_rows),
        internal_rates=internal_rate_rows,
    )

    # ---- Stage 2 derived ----
    metrics = read_csv("release_metrics.csv")
    release = {}
    for m in metrics:
        key = m["case"] + "_" + m["dt_tag"]
        release[key] = dict(
            case=m["case"], dt_tag=m["dt_tag"], dt=float(m["dt"]),
            rows=int(m["n_steps_csv"]), t_final=float(m["t_final"]), E0=float(m["E0"]),
            max_abs_energy_drift=float(m["max_abs_energy_drift"]),
            max_signed_energy_dev=float(m["max_signed_energy_dev"]),
            max_positive_energy_dev=float(m["max_positive_energy_dev"]),
            relative_energy_drift_A=float(m["relative_energy_drift_A"]) if m["relative_energy_drift_A"] != "" else None,
            max_momentum_drift=float(m["max_momentum_drift"]),
            max_com_drift=float(m["max_com_drift"]),
            min_q=float(m["min_q"]), max_q=float(m["max_q"]),
            first_cross_step=(m["first_cross_step"] if m["first_cross_step"] != "" else None), first_cross_t_before=m["first_cross_t_before"],
            first_cross_t_after=m["first_cross_t_after"],
            first_cross_q_before=m["first_cross_q_before"], first_cross_q_after=m["first_cross_q_after"],
            downward_cross_count=int(m["downward_cross_count"]), upward_cross_count=int(m["upward_cross_count"]),
            anomaly=m["anomaly"], max_energy_call_asymmetry=float(m["max_energy_call_asymmetry"]),
            max_force_pair_sum_norm=float(m["max_force_pair_sum_norm"]),
        )
    A = {tag: release["A_" + tag] for tag in ["k", "k2", "k4"]}
    ratios = dict(
        k2_over_k=A["k2"]["max_abs_energy_drift"] / A["k"]["max_abs_energy_drift"] if A["k"]["max_abs_energy_drift"] else None,
        k4_over_k2=A["k4"]["max_abs_energy_drift"] / A["k2"]["max_abs_energy_drift"] if A["k2"]["max_abs_energy_drift"] else None,
        k4_over_k=A["k4"]["max_abs_energy_drift"] / A["k"]["max_abs_energy_drift"] if A["k"]["max_abs_energy_drift"] else None,
    )
    # Analytic turning point for A from its E0 and B.1 formula.
    p = json.load(open(os.path.join(DATA, "release_summary.json"), encoding="utf-8"))["physics"]
    h = p["h"]; K = p["K"]; G = p["Gamma"]
    e0 = A["k"]["E0"]
    comp = math.sqrt((e0 + G * h * h) / (0.5 * K * h ** 3))
    q_turn_analytic = 1.0 / (1.0 + comp)
    turn_rows = []
    for tag in ["k", "k2", "k4"]:
        rows = read_csv("release_A_" + tag + ".csv")
        qs = [float(r["q"]) for r in rows]
        for i in range(1, len(rows) - 1):
            if qs[i] <= qs[i - 1] and qs[i] <= qs[i + 1] and qs[i] < 0.999:
                turn_rows.append(dict(kind="qmin", dt_tag=tag, t=float(rows[i]["t"]), q=qs[i],
                                      E_minus_E0=float(rows[i]["E_minus_E0"]), KE=float(rows[i]["KE"])))
            if qs[i] >= qs[i - 1] and qs[i] >= qs[i + 1] and qs[i] > 1.0:
                turn_rows.append(dict(kind="qmax", dt_tag=tag, t=float(rows[i]["t"]), q=qs[i],
                                      E_minus_E0=float(rows[i]["E_minus_E0"]), KE=float(rows[i]["KE"])))

    derived = dict(stage1=stage1_derived, stage2=dict(release=release, ratios=ratios,
                  analytic_qmin=q_turn_analytic, turning_points=turn_rows))
    with open(os.path.join(DATA, "derived_checks.json"), "w", encoding="utf-8") as fh:
        json.dump(derived, fh, indent=2, sort_keys=True)
        fh.write("\n")

    # ---- Markdown tables ----
    lines = []
    lines.append("### Stage 1 derived (from raw CSVs)")
    lines.append("")
    lines.append("Scalar comparisons: n=%d, all_pass=%s, max abs diff=%.17g (%s %s %s q=%s)" % (
        stage1_derived["scalar"]["n"], stage1_derived["scalar"]["all_pass"],
        stage1_derived["scalar"]["max_row"]["abs_diff"], stage1_derived["scalar"]["max_row"]["source"],
        stage1_derived["scalar"]["max_row"]["quantity"], stage1_derived["scalar"]["max_row"]["b_case"],
        stage1_derived["scalar"]["max_row"]["q_target"]))
    for src, v in scalar_by_source.items():
        lines.append("- source %s: n=%d pass=%s max=%.17g (%s %s q=%s)" % (
            src, v["n"], v["all_pass"], v["max_abs_diff"], v["quantity"], v["b_case"], v["q_target"]))
    lines.append("")
    lines.append("Norm checks: n=%d all_pass=%s" % (stage1_derived["norms"]["n"], stage1_derived["norms"]["all_pass"]))
    for k, v in norm_max.items():
        lines.append("- %s max=%.17g (%s q=%s)" % (k, v["value"], v["b_case"], v["q_target"]))
    lines.append("")
    lines.append("FD checks: n=%d all_pass=%s" % (stage1_derived["fd"]["n"], stage1_derived["fd"]["all_pass"]))
    lines.append("- worst abs: %.17g (%s q=%s %s particle %s comp %s)" % (
        stage1_derived["fd"]["max_abs"]["value"], stage1_derived["fd"]["max_abs"]["b_case"],
        stage1_derived["fd"]["max_abs"]["q_target"], stage1_derived["fd"]["max_abs"]["step_tag"],
        stage1_derived["fd"]["max_abs"]["particle"], stage1_derived["fd"]["max_abs"]["component"]))
    lines.append("- worst ratio diff/tol: %.17g (%s q=%s %s particle %s comp %s)" % (
        stage1_derived["fd"]["worst_ratio"]["value"], stage1_derived["fd"]["worst_ratio"]["b_case"],
        stage1_derived["fd"]["worst_ratio"]["q_target"], stage1_derived["fd"]["worst_ratio"]["step_tag"],
        stage1_derived["fd"]["worst_ratio"]["particle"], stage1_derived["fd"]["worst_ratio"]["component"]))
    lines.append("")
    lines.append("Boundary checks: n=%d" % stage1_derived["boundary"]["n"])
    lines.append("- max |U_author-U_B1| = %.17g (%s q0=%s %s off=%s)" % (
        stage1_derived["boundary"]["max_U_diff"]["value"], stage1_derived["boundary"]["max_U_diff"]["b_case"],
        stage1_derived["boundary"]["max_U_diff"]["q0"], stage1_derived["boundary"]["max_U_diff"]["side"],
        stage1_derived["boundary"]["max_U_diff"]["offset"]))
    lines.append("- max |F_author-F_B1| = %.17g (%s q0=%s %s off=%s)" % (
        stage1_derived["boundary"]["max_radial_diff"]["value"], stage1_derived["boundary"]["max_radial_diff"]["b_case"],
        stage1_derived["boundary"]["max_radial_diff"]["q0"], stage1_derived["boundary"]["max_radial_diff"]["side"],
        stage1_derived["boundary"]["max_radial_diff"]["offset"]))
    lines.append("- finest offset 1e-7 max |secant-slope_limit| = %.17g (signed %.17g, %s q0=%s %s)" % (
        stage1_derived["boundary"]["finest_max_abs"]["value"], stage1_derived["boundary"]["finest_max_abs"]["signed"],
        stage1_derived["boundary"]["finest_max_abs"]["b_case"], stage1_derived["boundary"]["finest_max_abs"]["q0"],
        stage1_derived["boundary"]["finest_max_abs"]["side"]))
    for k, v in finest_by_group.items():
        lines.append("- finest group %s: %.17g" % (k, v))
    lines.append("")
    lines.append("Internal rate at fixed z=0, u=0 (recorded, not advanced):")
    lines.append("")
    lines.append("| b_case | q | rate_x | grad_x | drive_x | loss | power | energy |")
    lines.append("|---|---|---|---|---|---|---|---|")
    for r in internal_rate_rows:
        lines.append("| %s | %s | %.17g | %.17g | %.17g | %.17g | %.17g | %.17g |" % (
            r["b_case"], r["q_target"], r["rate_x"], r["grad_x"], r["drive_x"], r["loss"], r["power"], r["energy"]))

    lines.append("")
    lines.append("### Stage 2 derived (from raw CSVs)")
    lines.append("")
    lines.append("| case | dt_tag | dt | rows | E0 | max_abs_E_drift | rel_drift_A | max_pos_E_dev | max_mom_drift | max_COM_drift | min_q | max_q | first_cross_bracket | anomalies |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for k in ["A_k", "A_k2", "A_k4", "B_k", "B_k2", "B_k4", "C_k", "C_k2", "C_k4"]:
        r = release[k]
        bracket = "none" if r["first_cross_step"] is None else "[%s, %s]" % (r["first_cross_t_before"], r["first_cross_t_after"])
        rel = "" if r["relative_energy_drift_A"] is None else "%.17g" % r["relative_energy_drift_A"]
        lines.append("| %s | %s | %s | %d | %.17g | %.17g | %s | %.17g | %.17g | %.17g | %.17g | %.17g | %s | %s |" % (
            r["case"], r["dt_tag"], repr(r["dt"]), r["rows"], r["E0"], r["max_abs_energy_drift"], rel,
            r["max_positive_energy_dev"], r["max_momentum_drift"], r["max_com_drift"], r["min_q"], r["max_q"],
            bracket, r["anomaly"]))
    lines.append("")
    lines.append("A drift ratios: k2/k=%.17g, k4/k2=%.17g, k4/k=%.17g" % (
        ratios["k2_over_k"], ratios["k4_over_k2"], ratios["k4_over_k"]))
    lines.append("Analytic q_min from E0(A): %.17g" % q_turn_analytic)
    for tag in ["k", "k2", "k4"]:
        r = A[tag]
        lines.append("- A %s: min_q=%.17g abs err=%.17g; max_q=%.17g; first bracket [%s, %s] steps q %s -> %s; crossings down=%d up=%d" % (
            tag, r["min_q"], abs(r["min_q"] - q_turn_analytic), r["max_q"],
            r["first_cross_t_before"], r["first_cross_t_after"], r["first_cross_q_before"], r["first_cross_q_after"],
            r["downward_cross_count"], r["upward_cross_count"]))
    lines.append("")
    lines.append("A turning points (q near 0.98 min, q near 1.1 max):")
    lines.append("")
    lines.append("| kind | dt_tag | t | q | E-E0 | KE |")
    lines.append("|---|---|---|---|---|---|")
    for r in turn_rows:
        lines.append("| %s | %s | %.17g | %.17g | %.17g | %.17g |" % (
            r["kind"], r["dt_tag"], r["t"], r["q"], r["E_minus_E0"], r["KE"]))

    md = "\n".join(lines) + "\n"
    with open(os.path.join(DATA, "derived_handoff_tables.md"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(md)
    print(md)


if __name__ == "__main__":
    main()
