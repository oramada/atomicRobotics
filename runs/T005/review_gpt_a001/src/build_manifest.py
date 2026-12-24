"""Build SHA256SUMS.txt for final a003 deliverables (excludes manifest and its live runner logs)."""
import hashlib
import os
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]

EXCLUDE = {
    "SHA256SUMS.txt",
    "logs/build_manifest_stdout.txt",
    "logs/build_manifest_stderr.txt",
    "logs/build_manifest_exit.txt",
}


def main():
    entries = []
    for root, dirs, files in os.walk(BASE):
        dirs[:] = sorted(d for d in dirs if d not in (".venv", "__pycache__"))
        for name in sorted(files):
            p = Path(root) / name
            rel = p.relative_to(BASE).as_posix()
            if rel in EXCLUDE or rel.startswith("logs/build_manifest"):
                continue
            h = hashlib.sha256(p.read_bytes()).hexdigest()
            entries.append((rel, h))
    entries.sort()
    out = "".join(f"{h} *{rel}\n" for rel, h in entries)
    with open(BASE / "SHA256SUMS.txt", "w", encoding="ascii", newline="\n") as f:
        f.write(out)
    print(f"wrote SHA256SUMS.txt with {len(entries)} entries; manifest sha256={hashlib.sha256((BASE / 'SHA256SUMS.txt').read_bytes()).hexdigest()}")


if __name__ == "__main__":
    main()
