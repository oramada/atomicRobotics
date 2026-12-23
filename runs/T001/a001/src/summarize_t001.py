"""Post-process T001 CSVs into compact derived tables; reads only existing raw files."""

import csv
import os
from collections import defaultdict


def read(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def main():
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    data = os.path.join(base, "data")
    rows = read(os.path.join(data, "fd_case_errors.csv"))
    groups = defaultdict(list)
    for r in rows:
        groups[(r["b_case"], r["q_target"], r["step_tag"])].append(r)
    out_rows = []
    for key in sorted(groups):
        rs = groups[key]
        errs = [float(r["abs_error"]) for r in rs]
        ratios = [float(r["abs_error"]) / float(r["tolerance"]) for r in rs]
        out_rows.append([
            key[0], key[1], rs[0]["q_actual"], key[2], rs[0]["eps_d"], len(rs),
            repr(max(errs)), repr(max(ratios)),
            repr(max(abs(float(r["analytic"])) for r in rs)),
            repr(min(float(r["tolerance"]) for r in rs)),
            all(r["passed"] == "True" for r in rs),
        ])
    with open(os.path.join(data, "derived_case_summary.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["b_case", "q_target", "q_actual", "step_tag", "eps_d", "n_components",
                    "max_abs_error", "max_error_over_tolerance", "max_abs_analytic",
                    "min_tolerance", "all_pass"])
        w.writerows(out_rows)

    lim = read(os.path.join(data, "boundary_limits.csv"))
    samp = read(os.path.join(data, "boundary_samples.csv"))
    bkeys = sorted({(r["b_case"], r["q0"]) for r in lim})
    brows = []
    for b, q0 in bkeys:
        lr = [r for r in lim if r["b_case"] == b and r["q0"] == q0]
        ss = [r for r in samp if r["b_case"] == b and r["q0"] == q0]
        left = [r for r in lr if r["side"] == "left"][0]
        right = [r for r in lr if r["side"] == "right"][0]
        max_u = max(abs(float(left["U_limit"]) - float(right["U_limit"])), 0.0)
        max_s = max(abs(float(left["slope_limit"]) - float(right["slope_limit"])), 0.0)
        finest = min(float(r["offset_q"]) for r in ss)
        fs = [r for r in ss if float(r["offset_q"]) == finest]
        max_sec = max(abs(float(r["secant_minus_slope_limit"])) for r in fs)
        brows.append([b, q0, left["U_at_q0"], left["U_limit"], right["U_limit"],
                      repr(max_u), left["slope_at_q0"], left["slope_limit"],
                      right["slope_limit"], repr(max_s), repr(finest), repr(max_sec),
                      all(r["passed"] == "True" for r in lr)])
    with open(os.path.join(data, "derived_boundary_summary.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["b_case", "q0", "U_at_q0", "U_limit_left", "U_limit_right",
                    "abs_diff_U_limits", "slope_at_q0", "slope_limit_left", "slope_limit_right",
                    "abs_diff_slope_limits", "finest_offset_q", "max_secant_minus_limit_at_finest",
                    "limit_rows_pass"])
        w.writerows(brows)
    print("wrote", len(out_rows), "case summary rows and", len(brows), "boundary rows")


if __name__ == "__main__":
    main()
