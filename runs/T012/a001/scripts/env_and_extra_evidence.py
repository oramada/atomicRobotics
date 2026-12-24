import json, urllib.request, hashlib, datetime
from pathlib import Path

base = Path('runs/T012/a001')
bt = Path(r'C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools')
extra = {}
extra['cmake_bundled'] = [str(p) for p in bt.glob('Common7/IDE/CommonExtensions/Microsoft/CMake/CMake/bin/cmake.exe')]
extra['ninja_bundled'] = [str(p) for p in bt.glob('Common7/IDE/CommonExtensions/Microsoft/CMake/Ninja/ninja.exe')]
extra['vcvars64'] = [str(p) for p in bt.glob('VC/Auxiliary/Build/vcvars64.bat')]
extra['winsdk_lib_um'] = [str(p) for p in Path(r'C:\Program Files (x86)\Windows Kits\10\Lib').glob('*/um/x64')] if Path(r'C:\Program Files (x86)\Windows Kits\10\Lib').exists() else []
extra['winsdk_ucrt'] = [str(p) for p in Path(r'C:\Program Files (x86)\Windows Kits\10\Lib').glob('*/ucrt/x64')] if Path(r'C:\Program Files (x86)\Windows Kits\10\Lib').exists() else []
print(json.dumps(extra, indent=2))

lt = json.loads((base / 'evidence/local_toolchains.json').read_text(encoding='utf-8'))
lt.update(extra)
(base / 'evidence/local_toolchains.json').write_text(json.dumps(lt, indent=2), encoding='utf-8')

idxp = base / 'evidence/upstream/upstream_index.json'
idx = json.loads(idxp.read_text(encoding='utf-8'))

urls = [
    'https://raw.githubusercontent.com/lammps/lammps/develop/src/PLUGIN/README',
    'https://raw.githubusercontent.com/lammps/lammps/develop/src/PLUGIN/plugin.cpp',
    'https://raw.githubusercontent.com/lammps/lammps/develop/examples/plugins/nve2plugin.cpp',
    'https://raw.githubusercontent.com/lammps/lammps/develop/examples/plugins/morse2plugin.cpp',
    'https://api.github.com/repos/lammps/lammps/releases/latest',
    'https://api.github.com/repos/projectchrono/chrono/releases?per_page=3',
    'https://api.github.com/repos/google/jax-md/releases?per_page=2',
    'https://raw.githubusercontent.com/google/jax-md/main/jax_md/partition.py',
    'https://raw.githubusercontent.com/google/jax-md/main/jax_md/quantity.py',
]
for u in urls:
    name = u.split('://', 1)[1].replace('/', '_').replace('?', '_')[:180]
    fp = base / 'evidence/upstream/src' / name
    try:
        req = urllib.request.Request(u, headers={'User-Agent': 't012-public-doc-check'})
        with urllib.request.urlopen(req, timeout=30) as r:
            b = r.read()
        fp.write_bytes(b)
        rec = {'status': 200, 'bytes': len(b), 'sha256': hashlib.sha256(b).hexdigest(),
               'path': str(fp).replace('\\', '/'),
               'ts': datetime.datetime.now(datetime.timezone.utc).isoformat()}
        idx[u] = rec
        print('OK', len(b), u)
    except Exception as e:
        idx[u] = {'status': 'ERR', 'error': str(e), 'ts': datetime.datetime.now(datetime.timezone.utc).isoformat()}
        print('ERR', u, e)

idxp.write_text(json.dumps(idx, indent=2), encoding='utf-8')

for u in urls:
    if 'api.github.com/repos' in u and 'releases' in u and idx[u].get('status') == 200:
        d = json.loads(Path(idx[u]['path']).read_text(encoding='utf-8'))
        rels = d if isinstance(d, list) else [d]
        for rel in rels[:2]:
            print('REL', rel.get('tag_name'), 'assets:', [(a['name'], round(a['size'] / 1e6, 1)) for a in rel.get('assets', [])][:25])
