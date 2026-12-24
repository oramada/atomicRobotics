"""Generate SHA256SUMS.txt AFTER all results and handoff are finished and closed.

Excludes SHA256SUMS.txt itself, __pycache__, .pyc files and logs/build_manifest* runner
logs so no still-open manifest log is ever included in its own manifest.
"""
import sys
sys.dont_write_bytecode = True

import hashlib
from pathlib import Path

from common_paths import attempt_root


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    root = attempt_root()
    entries = []
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root).as_posix()
        if rel == "SHA256SUMS.txt":
            continue
        if "__pycache__" in p.parts or rel.endswith(".pyc"):
            continue
        if rel.startswith("logs/") and p.name.startswith("build_manifest"):
            continue
        entries.append((rel, sha256_file(p)))
    lines = [f"{h}  {rel}" for rel, h in entries]
    text = "\n".join(lines) + "\n"
    assert text.isascii()
    with open(root / "SHA256SUMS.txt", "x", encoding="ascii", newline="\n") as fh:
        fh.write(text)
    man_sha = sha256_file(root / "SHA256SUMS.txt")
    print(f"manifest entries: {len(entries)} sha256: {man_sha}")


if __name__ == "__main__":
    main()
