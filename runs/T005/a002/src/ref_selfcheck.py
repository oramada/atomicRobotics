"""Reference-only self-check and legality audit. Never imports atomlab or numpy."""
import json
import math
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "src"))

import ref_contact as ref  # noqa: E402


def main():
    params = json.loads((BASE / "params/t005_params.json").read_text(encoding="utf-8"))
    bundle = json.loads((BASE / "params/cases.json").read_text(encoding="utf-8"))
    p = params["physics"]
    cases = bundle["cases"]
    h = p["h"]

    legality_errors = []
    for c in cases:
        st = c["state"]
        for zi in st["z"]:
            if not (abs(zi) <= 1.0):
                legality_errors.append((c["id"], "z out of range"))
        if not (abs(st["u"]) <= 1.0):
            legality_errors.append((c["id"], "u out of range"))
        for row in st["c"]:
            b, chi, eta, kappa = row
            if not (0.0 <= b <= 1.0 and 0.0 <= chi <= 1.0):
                legality_errors.append((c["id"], "b/chi out of range"))
            if not (0.25 <= eta <= 4.0 and 0.5 <= kappa <= 2.0):
                legality_errors.append((c["id"], "eta/kappa out of range"))
        # Compute distance via reference helper.
        r = ref.evaluate_state(st, p)
        if not c["expect_core_fault"] and r["d"] < 1.4 * h:
            legality_errors.append((c["id"], f"core separation {r['d']} < {1.4*h}"))
        for arr_key in ("x", "v", "spin"):
            for vec in st[arr_key]:
                if not all(math.isfinite(x) for x in vec):
                    legality_errors.append((c["id"], f"nonfinite {arr_key}"))

    sc = ref.run_self_checks(p, cases)
    out = {
        "reference_only_no_author_call": True,
        "legality_errors": legality_errors,
        "selfcheck": sc,
        "pass": sc["pass"] and len(legality_errors) == 0,
        "min_nonfault_d_over_h": min(
            ref.evaluate_state(c["state"], p)["d"] / h for c in cases if not c["expect_core_fault"]
        ),
        "core_fault_d_over_h": [
            ref.evaluate_state(c["state"], p)["d"] / h for c in cases if c["expect_core_fault"]
        ],
    }
    (BASE / "data/ref_selfcheck.json").write_text(json.dumps(out, indent=2) + "\n", encoding="ascii")
    print(json.dumps(out, indent=2))
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
