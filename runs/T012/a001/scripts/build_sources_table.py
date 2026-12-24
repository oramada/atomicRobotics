import json, hashlib, csv
from pathlib import Path

base = Path('runs/T012/a001')
up = base / 'evidence/upstream'
idx = json.loads((up / 'upstream_index.json').read_text(encoding='utf-8'))
vc = json.loads((base / 'evidence/verified_citations.json').read_text(encoding='utf-8'))

vc_by_url = {}
for r in vc:
    if r.get('url') and 'hits' in r:
        for h in r['hits']:
            vc_by_url.setdefault(r['url'], []).append(str(h['line']))

oa = json.loads((up / 'papers/openalex_papers.json').read_text(encoding='utf-8'))
tool_dois = {}
for k, rows in oa.items():
    tool_dois[k] = [(r['title'], r['year'], r['doi'], r['venue']) for r in rows if r.get('doi')][:3]

# helper for resolving stored local paths robustly
path_map = {}
for url, rec in idx.items():
    if rec.get('status') != 200:
        continue
    cand_str = rec.get('path', '')
    cands = [Path(cand_str), Path('.') / cand_str, base / cand_str]
    if 'a001/' in cand_str:
        cands.append(base / ('a001/' + cand_str.split('a001/')[-1]).split('a001/', 1)[-1])
        cands.append(base / cand_str.split('runs/T012/a001/')[-1] if 'runs/T012/a001/' in cand_str else Path(cand_str))
    found = next((c for c in cands if c.exists()), None)
    if found:
        path_map[url] = found

# Also direct local src directory scan matched by URL content path suffix for pin_ files
src_files = list((up / 'src').iterdir()) + list((up / 'pages').glob('*')) + list((up / 'trees').glob('*')) + list((up / 'txt').glob('*'))

def resolve_local(url, rec):
    if url in path_map:
        return path_map[url]
    # match by suffix transformation: URL stripped scheme and slashes underscores
    u_clean = url.split('://', 1)[-1]
    matches = []
    for p in src_files:
        n = p.name
        # pin_ or v_ or raw_ variants
        tail_check = u_clean.replace('/', '_').replace('?', '_')[:80]
        if u_clean.replace('raw.githubusercontent.com/', '')[-45:].replace('/', '_') in n or tail_check[-55:] in n:
            matches.append(p)
    if len(matches) == 1:
        return matches[0]
    return None

rows_out = []
missing = []
for url, rec in sorted(idx.items()):
    if rec.get('status') != 200:
        continue
    lp = resolve_local(url, rec)
    if not lp or not lp.exists():
        missing.append((url, 'not found locally', rec.get('path')))
        continue
    sha_actual = hashlib.sha256(lp.read_bytes()).hexdigest()
    if sha_actual != rec.get('sha256'):
        missing.append((url, 'sha mismatch', str(lp)))
        continue
    ul = url.lower()
    tool = 'general'
    for key, kws in [
        ('LAMMPS', ('lammps',)),
        ('Chrono', ('chrono', 'projectchrono')),
        ('MuJoCo', ('mujoco', 'deepmind')),
        ('IsaacSim', ('isaacsim', 'isaac')),
        ('PhysX', ('physx', 'nvidia-omniverse')),
        ('SOFA', ('sofa',)),
        ('Quadrants', ('quadrants',)),
        ('Taichi', ('taichi',)),
        ('Warp', ('warp',)),
        ('Newton', ('newton-physics', 'mujoco-warp', 'pypi.org/pypi/newton')),
        ('Genesis', ('genesis',)),
        ('YADE', ('yade',)),
        ('HOOMD/hoomd-rs', ('hoomd',)),
        ('JAX-MD', ('jax-md', 'jaxlib', 'jraph', 'pypi.org/pypi/jax')),
        ('SICONOS', ('siconos',)),
        ('LIGGGHTS', ('liggghts', 'cfdemproject')),
        ('MercuryDPM', ('mercurydpm',)),
    ]:
        if any(k in ul for k in kws):
            tool = key
            break
    if '/4.2.0/' in url:
        ver = 'tag 4.2.0'
    elif 'stable_22Jul2025_update4' in url:
        ver = 'tag stable_22Jul2025_update4 (PyPI 2025.7.22.4.0)'
    elif 'stable_30Sep2026_update2' in url:
        ver = 'tag stable_30Sep2026_update2'
    elif 'pypi.org/pypi/' in url:
        ver = 'PyPI JSON (latest at 2026-12-24 or version-pinned URL)'
    elif any(s in url for s in ('/main/', 'develop', '/trunk/', 'master')):
        ver = 'branch main/develop/trunk/master (query 2026-12-24)'
    else:
        ver = 'docs/release API (query 2026-12-24)'
    lines_ref = ', '.join('L' + x for x in sorted(set(vc_by_url.get(url, [])), key=int)[:5])
    try:
        rel = str(lp.relative_to(base)).replace('\\', '/')
    except ValueError:
        rel = str(lp).replace('\\', '/')
    rows_out.append({
        'tool': tool,
        'source_url': url,
        'version_or_branch': ver,
        'query_date': '2026-12-24',
        'local_file': rel,
        'bytes': rec.get('bytes', ''),
        'sha256': sha_actual,
        'verified_citation_lines': lines_ref,
    })

# Add non-index local evidence artifacts that were directly generated/verified
extra_local = [
    ('local', 'evidence/local_hardware.json', 'Local CPU/GPU/RAM/OS inventory'),
    ('local', 'evidence/local_python_envs.json', 'Local Python 3.14.3 / 3.12.10 envs; zero simulators installed'),
    ('local', 'evidence/local_toolchains.json', 'MSVC 2022 BuildTools 17.14 + CMake + Ninja + WinSDK verified; WSL blocked by sandbox'),
    ('local', 'evidence/phase4_download_candidates.json', 'PyPI wheel sizes/deps and SOFA v26.06.00 Win64 asset sizes'),
    ('local', 'evidence/wheel_central_directories.json', 'Remote wheel central directories via HTTP Range (LAMMPS .lib/headers/cmake; MuJoCo dlls)'),
]
for tool, rel, desc in extra_local:
    p = base / rel
    assert p.exists(), f'missing local artifact {rel}'
    b = p.read_bytes()
    rows_out.append({
        'tool': tool, 'source_url': f'local-artifact://runs/T012/a001/{rel}',
        'version_or_branch': desc, 'query_date': '2026-12-24',
        'local_file': rel, 'bytes': len(b), 'sha256': hashlib.sha256(b).hexdigest(),
        'verified_citation_lines': '',
    })

print(f'HTTP-200 index entries: {sum(1 for r in idx.values() if r.get("status")==200)}; verified on disk+sha256 rows (incl local artifacts): {len(rows_out)}; unresolved from 200-index: {len(missing)}')
for m in missing[:10]:
    print('  unresolved:', m[1], m[0])

csv_path = base / 'survey/sources_table.csv'
fields = list(rows_out[0].keys())
with csv_path.open('w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    w.writerows(rows_out)

md = [
    '# T012 Sources Table (Phase 2 Evidence Provenance)',
    '',
    '- Query date for all external sources: **2026-12-24**.',
    f'- Rows in verified table: **{len(rows_out)}** (each has a local file that exists and whose SHA256 matches). Unresolved 200-index paths (if any, listed in build log): {len(missing)}. Non-200 HTTP outcomes (404/403/429) are retained in `evidence/upstream/upstream_index.json`.',
    '- Machine-readable CSV: `survey/sources_table.csv` (full 64-character SHA256 per row; Markdown below truncates hash display for readability).',
    '- Reproduce this file: `python -B runs/T012/a001/scripts/build_sources_table.py`.',
    '',
    '## A. Verified canonical papers and DOIs (OpenAlex `openalex_papers.json`, query 2026-12-24)',
    '',
    '| Tool | Paper title | Year | Venue | DOI / stable URL | Notes |',
    '|---|---|---|---|---|---|',
]
notes_doi = {
    'lammps': ('LAMMPS', 'Canonical LAMMPS framework paper'),
    'chrono': ('Project Chrono', 'Canonical Chrono papers (verified)'),
    'mujoco': ('MuJoCo', 'Canonical MuJoCo IROS 2012 paper'),
    'sofa': ('SOFA', 'Canonical SOFA framework paper'),
    'taichi': ('Taichi', 'Canonical Taichi paper'),
    'yade': ('YADE', 'Canonical YADE paper'),
    'hoomd': ('HOOMD-blue', 'Canonical HOOMD-blue paper'),
    'jaxmd': ('JAX-MD', 'Canonical JAX-MD paper'),
    'mercurydpm': ('MercuryDPM', 'MercuryDPM papers verified via OpenAlex (source repo not archived; matrix uses U for unverified APIs)'),
}
for k, (tname, note) in notes_doi.items():
    for title, year, doi, venue in tool_dois.get(k, [])[:2]:
        md.append(f'| {tname} | {title} | {year} | {venue} | {doi} | {note} |')
md.append('| NVIDIA Warp | Warp: A High-performance Python Framework for GPU Simulation and Graphics (Macklin, GTC) | 2022 | NVIDIA GTC | https://github.com/NVIDIA/warp | Repo `CITATION.cff` preferred-citation URL (no DOI in CITATION.cff) |')
md.append('| Newton | Newton: GPU-accelerated physics simulation for robotics and simulation research | 2025 | Software | https://github.com/newton-physics/newton | Repo `CITATION.cff` (Apache-2.0) |')
md.append('| PhysX SDK | (No canonical paper DOI verified in OpenAlex batch) | - | Official docs 5.6.0 + headers | https://nvidia-omniverse.github.io/PhysX/physx/5.6.0/ | Source/header evidence used |')
md.append('| Isaac Sim | Related Isaac Lab preprint (not Isaac Sim core paper) | 2025 | arXiv | https://doi.org/10.48550/arxiv.2511.04831 | Preprint DOI, different software (Isaac Lab) |')
md.append('| SICONOS | Siconos: A Software Platform for Modeling, Simulation, Analysis and Control of Nonsmooth Dynamical Systems | 2007 | HAL | https://hal.inria.fr/inria-00522740/document | OpenAlex `doi` field is None; HAL link given |')

md += [
    '',
    '## B. Key primary-source line citations (all 1-based line numbers machine-verified on 2026-12-24 in `evidence/verified_citations.json`)',
    '',
    '| Claim ID | Source URL | Local file | Verified lines | Meaning verified |',
    '|---|---|---|---|---|',
]
for r in vc:
    if r.get('hits'):
        lns = ', '.join(f"L{h['line']}" for h in r['hits'])
        md.append(f"| {r['id']} | {r['url']} | `{r['local_file']}` | {lns} | {r['note']} |")

md += [
    '',
    '## C. Complete verified source file inventory (SHA256 verified, full hashes in CSV)',
    '',
    '| # | Tool | URL | Version/tag basis | Local file (relative to a001 unless absolute) | Verified lines | SHA256 (16-hex prefix) |',
    '|---|---|---|---|---|---|---|',
]
for i, r in enumerate(rows_out, 1):
    md.append(f"| {i} | {r['tool']} | {r['source_url']} | {r['version_or_branch']} | `{r['local_file']}` | {r['verified_citation_lines']} | `{r['sha256'][:16]}` |")

(base / 'survey/sources_table.md').write_text('\n'.join(md) + '\n', encoding='utf-8')
print('Wrote sources_table.csv and sources_table.md successfully.')
