"""T004 input and environment verification (read-only)."""
import hashlib
import json
import os
import platform
import sys

import numpy as np
import scipy

HERE = os.path.dirname(os.path.abspath(__file__))
ATTEMPT = os.path.abspath(os.path.join(HERE, ".."))
ROOT = os.path.abspath(os.path.join(ATTEMPT, "..", "..", ".."))

EXPECTED = {
    "Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/protocol/Atomic_Robot_Mechanism_Discovery.tex":
        "7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14",
    "Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/protocol.json":
        "8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf",
    "Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/atomlab/material.py":
        "7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c",
    "Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/atomlab/substrates.py":
        "ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b",
    "Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/atomlab/probes.py":
        "4d1fcb78eb5ae45c1163dae7c28c1790635bf87708dffd24a954f58138ea90bf",
    "atomicRobotics/tests/test_pair_physics.py":
        "0680b6193e68439e029feb8843818829dc9228a8629d1efc38fa7103ffc9fd91",
    "runs/T004/a001/pre_registration.md":
        "6e43876c82b5b9acd3a528e553007f64f2f49dfb8a988abd4b684d8a36c6eb2e",
    "runs/T004/a001/params/t004_params.json":
        "c8773d6388dd0d70d1f58d70f61d4f1f3a29b7e2334ce0f64d5eb7a7b549237c",
}


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    report = {
        "python": sys.version.replace("\n", " "),
        "python_version": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "executable": sys.executable,
        "cwd": os.getcwd(),
        "files": {},
        "environment_ok": bool(platform.python_version() == "3.13.14"
                               and np.__version__ == "2.3.5"
                               and scipy.__version__ == "1.17.0"),
    }
    ok = report["environment_ok"]
    for rel, expected in EXPECTED.items():
        path = os.path.join(ROOT, rel)
        actual = sha(path)
        good = actual == expected
        ok = ok and good
        report["files"][rel] = {"sha256": actual, "expected": expected, "ok": good}
    report["all_ok"] = bool(ok)
    out = os.path.join(ATTEMPT, "data", "input_verification.json")
    with open(out, "w", encoding="ascii") as fh:
        json.dump(report, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
