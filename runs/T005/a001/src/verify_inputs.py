"""Read-only input/version verification before any T005 contact test."""
import hashlib
import json
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
ROOT = BASE.parents[2]
KIT = ROOT / "Atomic_Robot_Execution_Kit" / "Atomic_Robot_Execution_Kit"

EXPECTED_HASHES = {
    ROOT / "Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/protocol/Atomic_Robot_Mechanism_Discovery.tex": "7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14",
    KIT / "protocol.json": "8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf",
    KIT / "atomlab/material.py": "7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c",
    KIT / "atomlab/substrates.py": "ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b",
    BASE / "pre_registration.md": "0e3b5fa81bc07d0f07b9f2f324fc9101237c92daae4dc8537df7fb5b54f7dd92",
    BASE / "source_correspondence.md": "70971d8a7585e01327fa12146e5ee50e7495043c8d269558c0e1804ee431948a",
    BASE / "params/t005_params.json": "161cc14050b4a40a5fb0ecc289ad4aab1e16262f5e37508d824d38115015bc76",
    BASE / "params/cases.json": "fbe421fbaaab1c977b9a673474e651e8cd698c5244b6d37f080a019ffa8eda61",
    BASE / "src/ref_contact.py": "1a353a2539d376d2d62c4a773cfcd1dd24bf1313b7a2128ca44be10aca36aba2",
    BASE / "src/build_cases.py": "5dd94fa65fda201585b2bfbde39998a19231fb2e601004a754b970218dbf874f",
    BASE / "src/ref_selfcheck.py": "4c56e35ab3b8acc1a532f2ef5529efe7b88dfa3d828c95fec69d638b88a94750",
    BASE / "data/ref_selfcheck.json": "0893bb8139be8033419b9bafe18e5f4d91e764f87317cc484a52c58f14a54c71",
}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    import numpy as np
    import scipy

    py_exe = Path(sys.executable).resolve()
    locked_exe = (ROOT / "runs/T002/a003/.venv/Scripts/python.exe").resolve()
    mismatches = []
    file_results = {}
    for path, exp in EXPECTED_HASHES.items():
        path = Path(path)
        got = sha256(path) if path.exists() else None
        ok = (got == exp)
        file_results[str(path)] = {"expected": exp, "got": got, "ok": ok}
        if not ok:
            mismatches.append(str(path))

    params = json.loads((BASE / "params/t005_params.json").read_text(encoding="utf-8"))
    proto = json.loads((KIT / "protocol.json").read_text(encoding="utf-8"))
    physics_match = (params["physics"] == proto["physics"])
    if not physics_match:
        mismatches.append("physics parameters differ from protocol.json")

    env = {
        "executable": str(py_exe),
        "locked_executable": str(locked_exe),
        "executable_matches_lock": py_exe == locked_exe,
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "scipy": scipy.__version__,
    }
    if py_exe != locked_exe:
        mismatches.append("executable not the locked venv python")
    if sys.version.split()[0] != "3.13.14":
        mismatches.append("python version mismatch")
    if np.__version__ != "2.3.5":
        mismatches.append("numpy version mismatch")
    if scipy.__version__ != "1.17.0":
        mismatches.append("scipy version mismatch")

    out = {"environment": env, "physics_match": physics_match, "files": file_results, "pass": len(mismatches) == 0, "mismatches": mismatches}
    with open(BASE / "data/input_verification.json", "x", encoding="ascii") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(json.dumps(out, indent=2))
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
