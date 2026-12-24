"""Build SHA256SUMS.txt for runs/T004/a001 excluding .venv, __pycache__ and itself."""
import hashlib
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ATTEMPT = os.path.abspath(os.path.join(HERE, ".."))
OUT = os.path.join(ATTEMPT, "SHA256SUMS.txt")


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    entries = []
    for base, dirs, files in os.walk(ATTEMPT):
        dirs[:] = sorted(d for d in dirs if d not in (".venv", "__pycache__"))
        for name in sorted(files):
            path = os.path.join(base, name)
            rel = os.path.relpath(path, ATTEMPT).replace("\\", "/")
            if name == "SHA256SUMS.txt":
                continue
            if rel in ("logs/build_manifest_stdout.txt", "logs/build_manifest_stderr.txt",
                       "logs/build_manifest_exit.txt",
                       "logs/manifest_check_stdout.txt", "logs/manifest_check_stderr.txt",
                       "logs/manifest_check_exit.txt"):
                continue
            entries.append((rel, sha(path)))
    entries.sort()
    with open(OUT, "w", encoding="ascii", newline="\n") as fh:
        for rel, digest in entries:
            fh.write(digest + "  " + rel + "\n")
    print("%d files in SHA256SUMS.txt" % len(entries))


if __name__ == "__main__":
    main()
