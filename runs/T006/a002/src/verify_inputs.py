"""Verify Python/NumPy/SciPy versions and frozen hashes of code, params, docs and snapshot."""
import sys
sys.dont_write_bytecode = True

import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import scipy

from common_paths import attempt_root, repo_root, kit_root, load_json, write_json_x


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    root = attempt_root()
    pr = load_json("params/t006_params.json")
    env_exp = pr["environment"]
    errors = []
    py_ver = platform.python_version()
    np_ver = np.__version__
    sp_ver = scipy.__version__
    if py_ver != env_exp["python"]:
        errors.append(f"python version {py_ver} != {env_exp['python']}")
    if np_ver != env_exp["numpy"]:
        errors.append(f"numpy version {np_ver} != {env_exp['numpy']}")
    if sp_ver != env_exp["scipy"]:
        errors.append(f"scipy version {sp_ver} != {env_exp['scipy']}")

    ch_path = root / "data" / "code_hashes.json"
    if not ch_path.is_file():
        errors.append("data/code_hashes.json missing")
        write_json_x("data/environment_record.json", dict(all_ok=False, errors=errors))
        print("verify_inputs FAILED: missing code_hashes.json")
        return 2

    with open(ch_path, "r", encoding="ascii") as fh:
        ch = json.load(fh)
    files_map = ch["files"]
    checked = 0
    for rel, exp_hash in sorted(files_map.items()):
        p = root / rel
        if not p.is_file():
            errors.append(f"missing frozen file {rel}")
            continue
        got = sha256_file(p)
        checked += 1
        if got != exp_hash:
            errors.append(f"hash mismatch {rel}: {got} != {exp_hash}")
        snap = root / "code_snapshot" / rel
        if rel.startswith("src/") and rel.endswith(".py"):
            if not snap.is_file():
                errors.append(f"missing code snapshot copy {rel}")
            elif sha256_file(snap) != exp_hash:
                errors.append(f"code snapshot hash mismatch {rel}")

    # read-only author / manuscript inputs must match source correspondence values
    kit = kit_root()
    author_expect = {
        "protocol/Atomic_Robot_Mechanism_Discovery.tex": "7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14",
        "protocol.json": "8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf",
        "atomlab/material.py": "7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c",
        "atomlab/substrates.py": "ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b",
        "atomlab/probes.py": "4d1fcb78eb5ae45c1163dae7c28c1790635bf87708dffd24a954f58138ea90bf",
    }
    for rel, exp in author_expect.items():
        got = sha256_file(kit / rel)
        checked += 1
        if got != exp:
            errors.append(f"author/manuscript hash changed {rel}: {got}")

    # ensure fresh run outputs absent (never overwrite or mix with a prior run)
    for rel in ("data/layer1_summary.json", "data/run_summaries.json", "data/summary.json"):
        if (root / rel).exists():
            errors.append(f"output already exists before run: {rel}")
    if (root / "data" / "trajectories").exists():
        errors.append("data/trajectories already exists before run")

    pycache_dirs = [str(p) for p in (root / "src").glob("__pycache__")]
    if pycache_dirs:
        errors.append(f"unexpected __pycache__ under src: {pycache_dirs}")

    record = dict(
        all_ok=(len(errors) == 0), python_version=py_ver, numpy_version=np_ver, scipy_version=sp_ver,
        platform_system=platform.system(), platform_machine=platform.machine(),
        frozen_files_checked=len(files_map), total_hashes_checked=checked,
        code_hashes_sha256=sha256_file(ch_path), errors=errors,
    )
    write_json_x("data/environment_record.json", record)
    print("verify_inputs all_ok:", record["all_ok"], "hashes checked:", checked)
    if errors:
        for e in errors:
            print("ERROR:", e)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
