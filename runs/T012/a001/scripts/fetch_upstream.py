import json, hashlib, urllib.request, urllib.error, concurrent.futures, datetime, re
from pathlib import Path

BASE = Path('runs/T012/a001/evidence/upstream')
(BASE / 'pages').mkdir(parents=True, exist_ok=True)
(BASE / 'trees').mkdir(parents=True, exist_ok=True)
(BASE / 'src').mkdir(parents=True, exist_ok=True)

UA = {'User-Agent': 'Mozilla/5.0 (compatible; T012-scientific-audit/1.0)'}

def fetch(url, timeout=35):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        data = r.read()
        return r.status, r.geturl(), r.headers.get('Content-Type', ''), data

def safe_name(url):
    s = re.sub(r'^https?://', '', url)
    s = re.sub(r'[^A-Za-z0-9._-]+', '_', s)
    return s[:220]

index_path = BASE / 'upstream_index.json'
index = json.loads(index_path.read_text()) if index_path.exists() else {}

def job(url, subdir='pages'):
    try:
        st, final_url, ct, data = fetch(url)
        p = BASE / subdir / safe_name(url)
        p.write_bytes(data)
        sha = hashlib.sha256(data).hexdigest()
        return url, {'status': st, 'final_url': final_url, 'bytes': len(data), 'sha256': sha, 'path': str(p).replace('\\', '/'), 'ct': ct, 'ts': datetime.datetime.now(datetime.timezone.utc).isoformat()}
    except Exception as e:
        return url, {'status': 'ERR', 'error': repr(e), 'ts': datetime.datetime.now(datetime.timezone.utc).isoformat()}

pypi_pkgs = ['pychrono', 'hoomd-blue', 'jaxlib', 'isaacsim', 'mercury', 'siconos', 'pysim', 'taichi', 'genesis-world']
urls_pypi = [(f'https://pypi.org/pypi/{p}/json', '.') for p in pypi_pkgs]
# For slimming pypi after download handled separately

repos = [
    'lammps/lammps', 'projectchrono/chrono', 'google-deepmind/mujoco',
    'NVIDIA-Omniverse/PhysX', 'sofa-framework/sofa', 'taichi-dev/taichi',
    'NVIDIA/warp', 'Genesis-Embodied-AI/Genesis', 'glotzerlab/hoomd-blue',
    'jax-ml/jax-md', 'google-deepmind/mujoco_playground'
]

repo_info = {}
for r in repos:
    url = f'https://api.github.com/repos/{r}'
    try:
        st, furl, ct, data = fetch(url)
        d = json.loads(data)
        repo_info[r] = {'full_name': d['full_name'], 'default_branch': d['default_branch'], 'license': (d.get('license') or {}).get('spdx_id'), 'html_url': d['html_url'], 'stars': d.get('stargazers_count')}
        tp = BASE / 'trees' / (d['full_name'].replace('/', '__') + '__info.json')
        tp.write_bytes(json.dumps(d, indent=1).encode())
    except Exception as e:
        repo_info[r] = {'error': repr(e)}
print('REPO INFO:', json.dumps(repo_info, indent=1))
(BASE / 'trees' / 'repo_summary.json').write_text(json.dumps(repo_info, indent=1))

tree_urls = []
for r, info in repo_info.items():
    if 'full_name' in info:
        tree_urls.append((f"https://api.github.com/repos/{info['full_name']}/git/trees/{info['default_branch']}?recursive=1", 'trees'))

extra_urls = [
    'https://api.github.com/repos/sofa-framework/sofa/releases/latest',
    'https://api.github.com/repos/projectchrono/chrono/releases/latest',
    'https://gitlab.com/api/v4/projects/yade-dev%2Ftrunk',
    'https://docs.lammps.org/Modify_pair.html',
    'https://docs.lammps.org/fix_property_atom.html',
    'https://docs.lammps.org/fix_adapt.html',
    'https://docs.lammps.org/pair_granular.html',
    'https://docs.lammps.org/pair_python.html',
    'https://docs.lammps.org/atom_style.html',
    'https://docs.lammps.org/fix_dt_reset.html',
    'https://docs.lammps.org/Install_windows.html',
    'https://docs.lammps.org/Developer_write_fix.html',
    'https://mujoco.readthedocs.io/en/latest/modeling.html',
    'https://mujoco.readthedocs.io/en/latest/programming.html',
    'https://mujoco.readthedocs.io/en/latest/xmlreference.html',
    'https://mujoco.readthedocs.io/en/latest/computations.html',
    'https://mujoco.readthedocs.io/en/latest/APIreference/APIglobals.html',
    'https://yade-dem.org/doc/installation.html',
    'https://yade-dem.org/doc/formulation.html',
    'https://yade-dem.org/doc/user.html',
    'https://hoomd-blue.readthedocs.io/en/latest/installation.html',
    'https://hoomd-blue.readthedocs.io/en/latest/documentation.html',
    'https://docs.isaacsim.omniverse.nvidia.com/latest/installation/requirements.html',
    'https://nvidia-omniverse.github.io/PhysX/physx/5.6.0/docs/Particles.html',
    'https://nvidia-omniverse.github.io/PhysX/physx/5.6.0/docs/RigidBodyDynamics.html',
    'https://nvidia-omniverse.github.io/PhysX/physx/5.6.0/docs/SceneQueries.html',
    'https://nvidia-omniverse.github.io/PhysX/physx/5.6.0/docs/ForceFields.html',
    'https://nvidia-omniverse.github.io/PhysX/physx/5.6.0/docs/Geometry.html',
    'https://nvidia.github.io/warp/',
    'https://docs.genesis-world.dev/',
    'https://api.projectchrono.org/classchrono_1_1ChSystem.html',
    'https://api.projectchrono.org/group___chrono.html',
    'https://www.sofa-framework.org/community/doc/',
]

all_jobs = urls_pypi + tree_urls + [(u, 'pages') for u in extra_urls]
results = {}
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
    futs = [ex.submit(job, u, sub) for u, sub in all_jobs]
    for f in concurrent.futures.as_completed(futs):
        u, rec = f.result()
        results[u] = rec
        if rec['status'] == 'ERR':
            print('ERR', u, rec['error'][:120])

index.update(results)
index_path.write_text(json.dumps(index, indent=1))

# Slim PyPI jsons to save disk & print summary
for p in pypi_pkgs:
    fn = BASE / safe_name(f'https://pypi.org/pypi/{p}/json')
    if fn.exists():
        try:
            d = json.loads(fn.read_text())
            slim = {'info': {k: d['info'].get(k) for k in ['name', 'version', 'license_expression', 'license', 'requires_python', 'summary', 'project_urls', 'upload_time']}, 'latest_urls': [u['filename'] for u in d.get('urls', [])], 'upload_times': [u.get('upload_time') for u in d.get('urls', [])[:5]], 'requires_dist': d['info'].get('requires_dist')}
            out = BASE / f'pypi_{p.replace("-", "_")}_slim.json'
            out.write_text(json.dumps(slim, indent=1))
            fn.unlink()
            print(p, slim['info']['version'], slim['info']['requires_python'], slim['info']['license_expression'] or str(slim['info']['license'])[:30], 'n_urls=', len(slim['latest_urls']), slim['latest_urls'][:6])
        except Exception as e:
            print('slim err', p, e)
