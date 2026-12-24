"""Shared path helpers for T006 scripts. Pure stdlib, no writes outside attempt root."""
import sys
sys.dont_write_bytecode = True

import json
import os
from pathlib import Path


def attempt_root():
    return Path(os.environ.get("T006_ATTEMPT_ROOT", os.getcwd())).resolve()


def repo_root():
    env = os.environ.get("T006_REPO_ROOT")
    if env:
        return Path(env).resolve()
    here = Path(__file__).resolve()
    for p in [here.parent] + list(here.parents):
        cand = p / "Atomic_Robot_Execution_Kit" / "Atomic_Robot_Execution_Kit" / "atomlab" / "material.py"
        if cand.is_file():
            return p
    raise FileNotFoundError("could not locate repo root containing Atomic_Robot_Execution_Kit; set T006_REPO_ROOT")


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


def write_json_x(rel, obj):
    path = attempt_root() / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(obj, indent=2, ensure_ascii=True) + "\n"
    assert text.isascii()
    with open(path, "x", encoding="ascii", newline="\n") as fh:
        fh.write(text)


def write_text_x(rel, text):
    assert text.isascii(), "text to write must be pure ASCII"
    path = attempt_root() / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "x", encoding="ascii", newline="\n") as fh:
        fh.write(text)
