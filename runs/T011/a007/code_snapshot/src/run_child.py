"""Generic single-run child entry point for T011 wall-capped harnesses.

Usage: python -B src/run_child.py <spec_json_path> <result_json_path>
The child runs one run_trajectory_c call in-process and writes its returned summary dict
to result_json_path. Environment (PYTHONDONTWRITEBYTECODE=1, T008_ATTEMPT_ROOT, thread
limits) is supplied by the parent wall_runner. Pure ASCII.
"""
import sys
sys.dont_write_bytecode = True

import json
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import engineN_ext as eN  # noqa: E402


def main():
    spec_path = Path(sys.argv[1])
    res_path = Path(sys.argv[2])
    spec = json.loads(spec_path.read_text(encoding="ascii"))
    try:
        s = eN.run_trajectory_c(
            spec["run_id"],
            int(spec["grid"]),
            float(spec["k_cell"]),
            spec["lims"],
            spec["case_j"],
            spec["pr"],
            label=spec.get("label", "T011_child"),
        )
    except Exception as exc:
        # Record harness-level exception explicitly; never fabricate a summary.
        out = {
            "child_exception": type(exc).__name__ + ": " + str(exc),
            "traceback_ascii": traceback.format_exc().encode("ascii", "replace").decode("ascii"),
        }
        res_path.parent.mkdir(parents=True, exist_ok=True)
        res_path.write_text(json.dumps(out, indent=2) + "\n", encoding="ascii", newline="\n")
        traceback.print_exc()
        return 3
    res_path.parent.mkdir(parents=True, exist_ok=True)
    res_path.write_text(json.dumps(s, indent=2) + "\n", encoding="ascii", newline="\n")
    print("CHILD_DONE %s status %s subs %s t_end_nom %s" % (
        spec["run_id"], s.get("status"), s.get("n_substeps"), s.get("t_end")))
    sys.stdout.flush()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
