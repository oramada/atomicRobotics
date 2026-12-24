"""Shared helpers for T007 a002. Pure stdlib writers, ASCII only, exclusive create."""
import sys
sys.dont_write_bytecode = True

import csv
import hashlib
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
A001_ROOT = REPO_ROOT / "runs" / "T007" / "a001"


def attempt_root():
    env = os.environ.get("T007_A002_ROOT")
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
