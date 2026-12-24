"""Shared path and ASCII IO helpers for T008 attempts. Pure stdlib."""
import sys
sys.dont_write_bytecode = True

import json
import os
from pathlib import Path


def attempt_root():
    return Path(os.environ.get("T008_ATTEMPT_ROOT", os.getcwd())).resolve()


def repo_root():
    env = os.environ.get("T008_REPO_ROOT")
    if env:
        return Path(env).resolve()
    here = Path(__file__).resolve()
    for p in [here.parent] + list(here.parents):
        if (p / "ledger.py").is_file() and (p / "runs").is_dir():
            return p
    raise FileNotFoundError("could not locate repo root containing ledger.py and runs/; set T008_REPO_ROOT")


def kit_root():
    return repo_root() / "Atomic_Robot_Execution_Kit" / "Atomic_Robot_Execution_Kit"


def add_author_imports():
    sys.dont_write_bytecode = True
    k = str(kit_root())
    if k not in sys.path:
        sys.path.insert(0, k)


def load_json(rel):
    with open(attempt_root() / rel, "r", encoding="ascii") as fh:
        return json.load(fh)


def to_native(obj):
    """Recursively convert numpy scalars/arrays and tuples to JSON-native Python types."""
    if isinstance(obj, dict):
        return {str(k): to_native(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_native(v) for v in obj]
    if obj is None:
        return None
    if isinstance(obj, bool):
        return bool(obj)
    if isinstance(obj, str):
        return str(obj)
    if isinstance(obj, int):
        return int(obj)
    if isinstance(obj, float):
        return float(obj)
    if hasattr(obj, "tolist"):
        return to_native(obj.tolist())
    if hasattr(obj, "item"):
        return to_native(obj.item())
    return obj


def write_json_x(rel, obj):
    path = attempt_root() / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(to_native(obj), indent=2, ensure_ascii=True, sort_keys=True) + "\n"
    assert text.isascii()
    with open(path, "x", encoding="ascii", newline="\n") as fh:
        fh.write(text)


def write_text_x(rel, text):
    assert text.isascii(), "text to write must be pure ASCII"
    path = attempt_root() / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "x", encoding="ascii", newline="\n") as fh:
        fh.write(text)


def write_csv_x(rel, fields, rows):
    import csv
    import io
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=fields, lineterminator="\n")
    w.writeheader()
    for r in rows:
        clean = {}
        for f in fields:
            v = to_native(r.get(f, ""))
            if isinstance(v, bool):
                clean[f] = "True" if v else "False"
            elif v is None:
                clean[f] = ""
            elif isinstance(v, float):
                clean[f] = repr(v)
            else:
                clean[f] = str(v)
        w.writerow(clean)
    write_text_x(rel, buf.getvalue())


def sha256_file(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()
