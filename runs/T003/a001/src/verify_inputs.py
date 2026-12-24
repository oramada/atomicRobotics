"""T003 read-only input verification. Writes only under runs/T003/a001."""
import hashlib
import os
import platform
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ATTEMPT = os.path.abspath(os.path.join(HERE, ".."))
ROOT = os.path.abspath(os.path.join(ATTEMPT, "..", "..", ".."))
T002 = os.path.join(ROOT, "runs", "T002", "a003")
DATA = os.path.join(ATTEMPT, "data")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    os.makedirs(DATA, exist_ok=True)
    import json
    out = {}
    manifest_path = os.path.join(T002, "SHA256SUMS.txt")
    manifest_sha = sha256_file(manifest_path)
    expected_manifest = "e68cfb1ef21a5754e7cc703de365d05de1bce2d5ca82575009be5edc61ebedad"
    m = {"path": "runs/T002/a003/SHA256SUMS.txt", "sha256": manifest_sha,
         "expected_E000048": expected_manifest, "match": manifest_sha == expected_manifest,
         "entries": 0, "mismatches": [], "missing": [], "bad_lines": []}
    with open(manifest_path, encoding="ascii") as fh:
        for lineno, line in enumerate(fh, 1):
            line = line.rstrip("\n")
            if not line:
                continue
            if len(line) < 67 or line[64:66] != "  ":
                m["bad_lines"].append([lineno, line[:100]])
                continue
            digest = line[:64]
            rel = line[66:]
            path = os.path.join(T002, rel.replace("/", os.sep))
            m["entries"] += 1
            if not os.path.isfile(path):
                m["missing"].append(rel)
            elif sha256_file(path) != digest:
                m["mismatches"].append(rel)
    out["manifest"] = m

    declared = {
        "protocol/Atomic_Robot_Mechanism_Discovery.tex": "7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14",
        "protocol.json": "8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf",
        "atomlab/substrates.py": "ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b",
        "atomlab/material.py": "7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c",
    }
    out["sources"] = {}
    for rel, exp in declared.items():
        got = sha256_file(os.path.join(T002, "..", "..", "..", "Atomic_Robot_Execution_Kit",
                                      "Atomic_Robot_Execution_Kit", rel))
        out["sources"][rel] = {"sha256": got, "expected_E000048": exp, "match": got == exp}
    t002_inputs = {
        "runs/T002/a003/pre_registration.md": "6b4c03cf580c03bb739d4ccdbabda3ff5fe92adfa26cbb046658ff3923e2fa56",
        "runs/T002/a003/params/t002_params.json": "69ac133d44df2e57f0c7e8f6f974e4e01afb6fe5630d281decb8808a11b9d9c7",
    }
    out["t002_inputs"] = {}
    for rel, exp in t002_inputs.items():
        got = sha256_file(os.path.join(ROOT, rel))
        out["t002_inputs"][rel] = {"sha256": got, "expected": exp, "match": got == exp}
    out["t003_md_sha256"] = sha256_file(os.path.join(ROOT, "T003.md"))
    out["python"] = {"version": sys.version, "executable": sys.executable,
                     "platform": platform.platform(), "machine": platform.machine()}
    import numpy
    import scipy
    out["numpy"] = {"version": numpy.__version__, "file": os.path.abspath(numpy.__file__)}
    out["scipy"] = {"version": scipy.__version__, "file": os.path.abspath(scipy.__file__)}
    sys.path.insert(0, os.path.join(ROOT, "Atomic_Robot_Execution_Kit", "Atomic_Robot_Execution_Kit"))
    import atomlab
    import atomlab.substrates as substrates
    out["atomlab"] = {"module": os.path.abspath(atomlab.__file__),
                      "substrates": os.path.abspath(substrates.__file__)}
    with open(os.path.join(DATA, "input_verification.json"), "w", encoding="ascii", newline="\n") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print("manifest_match", m["match"], "entries", m["entries"], "bad", len(m["mismatches"]), len(m["missing"]), len(m["bad_lines"]))
    print("sources_all_match", all(v["match"] for v in out["sources"].values()))
    print("t002_inputs_all_match", all(v["match"] for v in out["t002_inputs"].values()))
    print("t003_md", out["t003_md_sha256"])
    print("python", out["python"]["version"].split()[0], out["python"]["executable"])
    print("numpy", out["numpy"]["version"], out["numpy"]["file"])
    print("scipy", out["scipy"]["version"], out["scipy"]["file"])
    print("atomlab", out["atomlab"]["module"])
    print("substrates", out["atomlab"]["substrates"])
    ok = (m["match"] and not m["mismatches"] and not m["missing"] and not m["bad_lines"]
          and all(v["match"] for v in out["sources"].values())
          and all(v["match"] for v in out["t002_inputs"].values()))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
