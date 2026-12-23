"""T002 step 1: verify T001 evidence chain and independently recompute disputed values.

Standard library only. Read-only on T001; writes only under runs/T002/a001.
"""
import csv
import hashlib
import json
import math
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", ".."))
T001 = os.path.join(ROOT, "runs", "T001")
A001 = os.path.join(T001, "a001")
A002 = os.path.join(T001, "a002")
OUT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data"))
LOGS = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "logs"))

EXPECTED_MANIFEST_SHA = "eaa4c6f6922f04eacc870006842a2a82e266823ab6ec3949ef603834620586ad"
DATA_FILES = [
    "analytic_cases.csv", "boundary_limits.csv", "boundary_samples.csv",
    "derived_boundary_summary.csv", "derived_case_summary.csv",
    "fd_case_errors.csv", "fd_raw_evaluations.csv", "summary.json",
    "third_law.csv",
]

H = 0.025
S = 2.0 * H
K = 20000.0
GAMMA = 0.25
DELTA = 0.2


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def b1(q, bi, bj):
    """Appendix B.1 pair energy and radial derivative dU/dd for dilation, z=0."""
    t = min(max((q - 1.0) / DELTA, 0.0), 1.0)
    B = (1.0 - t * t) ** 2
    Bp = -4.0 * t * (1.0 - t * t) / DELTA
    comp = max(1.0 / q - 1.0, 0.0)
    A = 0.5 * comp * comp
    Ap = -comp / (q * q)
    U = K * H ** 3 * A - GAMMA * H ** 2 * bi * bj * B
    dUdd = (K * H ** 3 * Ap - GAMMA * H ** 2 * bi * bj * Bp) / S
    return U, dUdd, B, Bp


def main():
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(LOGS, exist_ok=True)

    # 1. Verify a001 manifest against all listed files.
    manifest_path = os.path.join(A001, "SHA256SUMS.txt")
    manifest_sha = sha256_file(manifest_path)
    listed = []
    bad = []
    with open(manifest_path, "r", encoding="ascii") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            digest, rel = line.split("  ", 1)
            rel = rel.replace("\\", "/")
            full = os.path.join(A001, rel)
            actual = sha256_file(full) if os.path.isfile(full) else None
            ok = actual == digest
            listed.append((rel, digest, actual, ok))
            if not ok:
                bad.append(rel)

    # 2. Compare nine data files between a001 and a002.
    data_compare = []
    for name in DATA_FILES:
        p1 = os.path.join(A001, "data", name)
        p2 = os.path.join(A002, "data", name)
        h1 = sha256_file(p1)
        h2 = sha256_file(p2)
        data_compare.append((name, h1, h2, h1 == h2))

    # 3. Independently recompute all q0=1.2 left samples.
    rows = []
    with open(os.path.join(A001, "data", "boundary_samples.csv"), newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            rows.append(row)

    recomputed = []
    for row in rows:
        if row["q0"] != "1.2" or row["side"] != "left":
            continue
        q = float(row["q_sample"])
        d = float(row["d_sample"])
        bi = 1.0 if row["b_case"] == "b1_1" else 0.0
        bj = 1.0
        U, dUdd, B, Bp = b1(q, bi, bj)
        q_from_d = d / S
        csv_U = float(row["U_sample"])
        csv_F = float(row["radial_force_sample"])
        csv_sec = float(row["secant_slope"])
        # secant from q0=1.2: (U(q)-U(1.2))/(d-d0); U(1.2)=0
        d0 = 1.2 * S
        sec = (U - 0.0) / (d - d0) if d != d0 else float("nan")
        recomputed.append(dict(
            b_case=row["b_case"], offset_q=row["offset_q"], q_sample=row["q_sample"],
            d_sample=row["d_sample"], q_from_d=repr(q_from_d),
            U_b1=repr(U), U_csv=row["U_sample"], U_diff=repr(abs(U - csv_U)),
            F_b1=repr(dUdd), F_csv=row["radial_force_sample"], F_diff=repr(abs(dUdd - csv_F)),
            secant_b1=repr(sec), secant_csv=row["secant_slope"],
            secant_diff=repr(abs(sec - csv_sec)),
            U_rel_diff=repr(abs(U - csv_U) / abs(U)) if U != 0 else "0",
        ))

    # 4. Identify which b group holds the finest-offset secant error maximum.
    finest = {}
    for row in rows:
        if row["offset_q"] != "1e-07":
            continue
        key = (row["b_case"], row["q0"], row["side"])
        val = abs(float(row["secant_minus_slope_limit"]))
        finest[key] = val
    max_key = max(finest, key=finest.get)
    max_val = finest[max_key]

    # 5. Compare a001 and a002 summary attempt labels.
    with open(os.path.join(A001, "data", "summary.json"), encoding="utf-8") as fh:
        s1 = json.load(fh)
    with open(os.path.join(A002, "data", "summary.json"), encoding="utf-8") as fh:
        s2 = json.load(fh)

    result = dict(
        manifest_sha256=manifest_sha,
        manifest_sha256_matches_ledger=manifest_sha == EXPECTED_MANIFEST_SHA,
        manifest_files=len(listed),
        manifest_bad=bad,
        data_compare=[dict(file=n, a001=h1, a002=h2, identical=ok) for n, h1, h2, ok in data_compare],
        all_nine_data_identical=all(ok for _, _, _, ok in data_compare),
        a001_summary_attempt=s1.get("attempt"),
        a002_summary_attempt=s2.get("attempt"),
        finest_offset_max=dict(b_case=max_key[0], q0=max_key[1], side=max_key[2], value=max_val),
        finest_offset_by_group={"{}|{}|{}".format(*k): v for k, v in sorted(finest.items())},
        recomputed_q12_left=recomputed,
    )
    with open(os.path.join(OUT, "t001_evidence_check.json"), "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2, sort_keys=True)
        fh.write("\n")
    with open(os.path.join(OUT, "q12_left_recomputed.csv"), "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(recomputed[0].keys()))
        writer.writeheader()
        writer.writerows(recomputed)

    print("manifest_sha256", manifest_sha, "matches", manifest_sha == EXPECTED_MANIFEST_SHA)
    print("manifest files", len(listed), "bad", bad)
    print("nine data files identical a001/a002:", all(ok for _, _, _, ok in data_compare))
    print("summary attempt labels: a001=", s1.get("attempt"), "a002=", s2.get("attempt"))
    print("finest-offset max:", max_key, max_val)
    print("--- q=1.2 left recomputation ---")
    for r in recomputed:
        print(r["b_case"], r["offset_q"],
              "U csv", r["U_csv"], "b1", r["U_b1"], "diff", r["U_diff"],
              "| F csv", r["F_csv"], "b1", r["F_b1"], "diff", r["F_diff"])


if __name__ == "__main__":
    main()
