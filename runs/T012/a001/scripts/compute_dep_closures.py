"""Compute official PyPI dependency closures on Python 3.12 / win_amd64 WITHOUT installing anything.

Metadata sources (public generic URLs only; zero private data sent):
- PEP 691 JSON simple index: https://pypi.org/simple/<name>/ (Accept: application/vnd.pypi.simple.v1+json)
  gives file list, size, requires-python, yanked flag without downloading multi-MB release-history JSON.
- Exact version JSON: https://pypi.org/pypi/<name>/<version>/json gives exact info.requires_dist for the chosen version.
Greedy first-come resolver: for each unvisited package pick the highest non-yanked version satisfying
all constraints collected so far that has a compatible Python 3.12 win_amd64 (or py3-none-any) wheel.
Uses pip._vendor.packaging already present with pip (no package installation).
"""
import hashlib
import json
import re
import urllib.request
from pathlib import Path

from pip._vendor.packaging.requirements import Requirement
from pip._vendor.packaging.specifiers import SpecifierSet
from pip._vendor.packaging.version import Version, InvalidVersion
from pip._vendor.packaging.utils import canonicalize_name, parse_wheel_filename

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "evidence" / "upstream" / "pypi_closure"
CACHE.mkdir(parents=True, exist_ok=True)

ENV = {
    "implementation_name": "cpython",
    "implementation_version": "3.12.10",
    "os_name": "nt",
    "platform_machine": "AMD64",
    "platform_python_implementation": "CPython",
    "platform_release": "",
    "platform_system": "Windows",
    "platform_version": "",
    "python_full_version": "3.12.10",
    "python_version": "3.12",
    "sys_platform": "win32",
}

SEEDS = {
    "quadrants": "quadrants==1.6.0",
    "taichi": "taichi==1.7.4",
    "jax-md": "jax-md==0.2.29",
    "mujoco-core": "mujoco-core==4.2.0",
    "lammps": "lammps==2025.7.22.4.0",
}


def get_bytes(url, accept=None, cache_name=None):
    p = CACHE / cache_name if cache_name else None
    if p is not None and p.is_file():
        raw = p.read_bytes()
        return raw, hashlib.sha256(raw).hexdigest(), "cache"
    headers = {"User-Agent": "T012-readonly-pypi-metadata/1.0"}
    if accept:
        headers["Accept"] = accept
    req = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(req, timeout=30) as r:
        raw = r.read()
    if p is not None:
        p.write_bytes(raw)
    return raw, hashlib.sha256(raw).hexdigest(), "fetched"


def is_compatible_wheel_tag(filename):
    if not filename.endswith(".whl"):
        return False
    try:
        _, _, _, tags = parse_wheel_filename(filename)
    except Exception:
        return False
    for t in tags:
        if t.platform == "any":
            if t.interpreter in ("py3", "py312", "py311", "py310", "py39", "py38") or (
                t.interpreter.startswith("cp3") and t.interpreter[3:].isdigit()
                and int(t.interpreter[3:]) <= 12 and t.abi in ("abi3", "none")
            ):
                return True
        elif t.platform == "win_amd64":
            if t.interpreter in ("py3", "py3.py2") or t.interpreter in ("cp312", "py312") or (
                t.interpreter.startswith("cp3") and t.interpreter[3:].isdigit()
                and int(t.interpreter[3:]) <= 12 and t.abi == "abi3"
            ):
                return True
    return False


def best_wheel_by_version(simple_doc):
    by_v = {}
    for f in simple_doc.get("files", []):
        fn = f.get("filename", "")
        if f.get("yanked", False):
            continue
        rp = f.get("requires-python")
        if rp:
            try:
                if Version("3.12.10") not in SpecifierSet(rp):
                    continue
            except Exception:
                pass
        # extract version token reliably
        ver_str = None
        if fn.endswith(".whl"):
            try:
                name, ver, _, _ = parse_wheel_filename(fn)
                ver_str = str(ver)
            except Exception:
                continue
        else:
            m = re.match(r"^.*?-(\d[^-]*)\.tar\.gz$", fn) or re.match(r"^.*?-(\d[^-]*)\.zip$", fn)
            if m:
                try:
                    ver_str = str(Version(m.group(1)))
                except Exception:
                    pass
        if ver_str is None:
            continue
        by_v.setdefault(ver_str, []).append((fn, f.get("size", 0), is_compatible_wheel_tag(fn)))
    best_per_v = {}
    for vs, lst in by_v.items():
        wheels = [x for x in lst if x[2]]
        if wheels:
            wheels.sort(key=lambda x: x[1])
            best_per_v[vs] = {"version": vs, "has_binary_wheel": True, "filename": wheels[0][0], "size_bytes": wheels[0][1]}
        else:
            best_per_v[vs] = {"version": vs, "has_binary_wheel": False, "filename": None, "size_bytes": 0}
    return best_per_v


def resolve_seed(seed_label, spec_str):
    specs_by_pkg = {str(canonicalize_name(Requirement(spec_str).name)): Requirement(spec_str).specifier}
    origins = {str(canonicalize_name(Requirement(spec_str).name)): [spec_str]}
    queue = [str(canonicalize_name(Requirement(spec_str).name))]
    in_queue = {queue[0]}
    resolved = {}
    dists = {}
    errors = []

    while queue:
        canon = queue.pop(0)
        in_queue.discard(canon)
        try:
            raw, h, _ = get_bytes(
                f"https://pypi.org/simple/{canon}/",
                accept="application/vnd.pypi.simple.v1+json",
                cache_name=f"simple_{canon}.json",
            )
            doc = json.loads(raw)
        except Exception as e:
            errors.append({"pkg": canon, "error": f"simple-index fetch failed: {e!r}"})
            continue
        by_v = best_wheel_by_version(doc)
        spec = specs_by_pkg[canon]
        candidates = []
        for vs, info in by_v.items():
            try:
                v = Version(vs)
            except InvalidVersion:
                continue
            if v not in spec:
                continue
            # do not pick prereleases unless no final matches
            candidates.append((v, info))
        finals = [c for c in candidates if not c[0].is_prerelease]
        pool = finals if finals else candidates
        if not pool:
            errors.append({"pkg": canon, "error": f"no version matching {spec} on Python 3.12"})
            continue
        pool.sort(key=lambda c: c[0], reverse=True)
        # prefer highest version that HAS a binary wheel (avoid source builds)
        wheel_pool = [c for c in pool if c[1]["has_binary_wheel"]]
        chosen_v, info = (wheel_pool[0] if wheel_pool else pool[0])
        resolved[canon] = str(chosen_v)
        dists[canon] = {
            "version": str(chosen_v), "has_binary_wheel": info["has_binary_wheel"],
            "download_mb": round(info["size_bytes"] / 1e6, 3), "filename": info["filename"],
        }
        if not info["has_binary_wheel"]:
            errors.append({"pkg": canon, "error": f"version {chosen_v} has NO compatible wheel (sdist only)"})
        # exact requires_dist from exact-version JSON
        try:
            raw, _, _ = get_bytes(
                f"https://pypi.org/pypi/{canon}/{chosen_v}/json",
                cache_name=f"ver_{canon}_{chosen_v}.json",
            )
            vj = json.loads(raw)
            reqs = vj.get("info", {}).get("requires_dist") or []
        except Exception as e:
            errors.append({"pkg": canon, "error": f"version-json failed: {e!r}"})
            reqs = []
        for rs in reqs:
            try:
                r = Requirement(rs)
            except Exception:
                continue
            if r.marker is not None and not r.marker.evaluate(ENV):
                continue
            c = str(canonicalize_name(r.name))
            specs_by_pkg.setdefault(c, SpecifierSet(""))
            specs_by_pkg[c] = specs_by_pkg[c] & r.specifier
            origins.setdefault(c, []).append(f"{canon}=={chosen_v} -> {rs}")
            if c not in resolved and c not in in_queue:
                queue.append(c)
                in_queue.add(c)
            elif c in resolved:
                # re-check intersection on next pass? If already resolved version violates new spec, flag conflict.
                try:
                    if Version(str(resolved[c])) not in specs_by_pkg[c]:
                        errors.append({"pkg": c, "error": f"already-resolved {resolved[c]} violates {specs_by_pkg[c]} from {origin}"})
                except Exception:
                    pass

    total_mb = round(sum(d["download_mb"] for d in dists.values()), 2)
    sdist_only = sorted(k for k, d in dists.items() if not d["has_binary_wheel"])
    return {
        "seed": seed_label, "spec": spec_str, "target_env": ENV,
        "resolver_note": "Greedy BFS over PEP 691 simple index + exact version requires_dist; standard pip install (no --no-deps); intersection of specifiers enforced on resolution order.",
        "n_distributions": len(dists), "total_download_mb": total_mb,
        "sdist_only_packages": sdist_only, "errors": errors, "origins": origins,
        "packages": dict(sorted(dists.items())),
    }


def main():
    out = {}
    for label, spec in SEEDS.items():
        res = resolve_seed(label, spec)
        res["resolved_versions"] = {k: str(v) for k, v in res.get("resolved_versions", {}).items()} if "resolved_versions" in res else {k: v["version"] for k, v in res["packages"].items()}
        out[label] = res
        print(f"{label}: n={res['n_distributions']} MB={res['total_download_mb']} sdist_only={len(res['sdist_only_packages'])} errors={len(res['errors'])}")
        if label in ("quadrants", "taichi"):
            print("  pkgs:", [(k, v["version"], v["download_mb"]) for k, v in res["packages"].items()])
    (ROOT / "evidence" / "official_dep_closures_py312.json").write_text(json.dumps(out, indent=2, sort_keys=True), encoding="utf-8")


if __name__ == "__main__":
    main()
