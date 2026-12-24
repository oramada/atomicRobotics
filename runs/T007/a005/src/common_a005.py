"""Shared helpers for T007 a005 (analysis-only verification of sealed a004 trajectories). ASCII only, exclusive 'x' writes, read-only imports."""
import sys
sys.dont_write_bytecode = True

import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path


def _find_repo_root():
    here = Path(__file__).resolve()
    for p in [here.parent] + list(here.parents):
        if (p / "Atomic_Robot_Execution_Kit").is_dir() and (p / "runs" / "T006").is_dir():
            return p
    raise FileNotFoundError("repo root not found")


REPO_ROOT = _find_repo_root()
T006_ROOT = REPO_ROOT / "runs" / "T006" / "a005"
KIT_ROOT = REPO_ROOT / "Atomic_Robot_Execution_Kit" / "Atomic_Robot_Execution_Kit"
EXP_A004_ROOT = REPO_ROOT / "runs" / "T007" / "a004"


def attempt_root():
    env = os.environ.get("T007_A005_ROOT")
    if env:
        return Path(env).resolve()
    return Path(__file__).resolve().parent.parent


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_text_x(rel, text):
    assert isinstance(text, str) and text.isascii(), "text must be pure ASCII"
    p = attempt_root() / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "x", encoding="ascii", newline="\n") as fh:
        fh.write(text)


def write_json_x(rel, obj):
    text = json.dumps(obj, indent=2, ensure_ascii=True) + "\n"
    assert text.isascii()
    write_text_x(rel, text)


def write_csv_x(rel, fieldnames, rows):
    p = attempt_root() / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "x", encoding="ascii", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            clean = {}
            for k in fieldnames:
                v = r.get(k, "")
                if isinstance(v, float):
                    v = repr(v)
                elif isinstance(v, (list, dict, tuple)):
                    v = json.dumps(v, ensure_ascii=True)
                clean[k] = v
            w.writerow(clean)


def load_a005_params():
    with open(attempt_root() / "params" / "a005_params.json", "r", encoding="ascii") as fh:
        return json.load(fh)


def load_t006_dg(a003p=None):
    cfg = a003p or load_a005_params()
    dg_path = T006_ROOT / "src" / "dg_solver.py"
    got = sha256_file(dg_path)
    exp = cfg["frozen_inputs"]["t006_dg_solver_sha256"]
    if got != exp:
        raise RuntimeError(f"T006 dg_solver sha256 mismatch: {got} != {exp}")
    spec = importlib.util.spec_from_file_location("t006_dg_solver_a003", str(dg_path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_t006_cases_and_pr():
    with open(T006_ROOT / "params" / "cases.json", "r", encoding="ascii") as fh:
        doc = json.load(fh)
    with open(T006_ROOT / "params" / "t006_params.json", "r", encoding="ascii") as fh:
        pr = json.load(fh)
    return {c["id"]: c for c in doc["cases"]}, pr


def add_author_imports():
    sys.dont_write_bytecode = True
    k = str(KIT_ROOT)
    if k not in sys.path:
        sys.path.insert(0, k)

def verify_a004_seal(a005p):
    """Read-only in-memory verification of sealed a004 manifest and exact file set."""
    import hashlib
    mp = EXP_A004_ROOT / "SHA256SUMS.txt"
    if sha256_file(mp) != a005p["a004_manifest_sha256"]:
        raise RuntimeError("a004 SHA256SUMS.txt sha256 mismatch")
    listed = {}
    for line in mp.read_text(encoding="ascii").splitlines():
        if not line.strip():
            continue
        h, rel = line.split("  ", 1)
        listed[rel] = h
    actual = {p.relative_to(EXP_A004_ROOT).as_posix()
              for p in EXP_A004_ROOT.rglob("*") if p.is_file() and p.name != "SHA256SUMS.txt"}
    if set(listed.keys()) != actual or len(listed) != a005p["a004_manifest_file_count"]:
        raise RuntimeError(f"a004 file set mismatch: listed={len(listed)} actual={len(actual)}")
    for rel, exp_h in listed.items():
        hh = hashlib.sha256()
        with open(EXP_A004_ROOT / rel, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                hh.update(chunk)
        if hh.hexdigest() != exp_h:
            raise RuntimeError(f"a004 sealed file hash mismatch: {rel}")
    return len(listed)

