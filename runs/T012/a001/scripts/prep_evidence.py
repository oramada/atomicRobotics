import json, re, html, urllib.request, urllib.parse, time
from pathlib import Path

BASE = Path('runs/T012/a001/evidence/upstream')
TXT = BASE / 'txt'
TXT.mkdir(exist_ok=True)
idx = json.loads((BASE/'upstream_index.json').read_text())

def html_to_text(s):
    s = re.sub(r'<script[\s\S]*?</script>', ' ', s, flags=re.I)
    s = re.sub(r'<style[\s\S]*?</style>', ' ', s, flags=re.I)
    s = re.sub(r'(?i)</?(p|div|tr|li|h[1-6]|br|pre|section|dt|dd|table|ul|ol)[^>]*>', '\n', s)
    s = re.sub(r'<[^>]+>', ' ', s)
    s = html.unescape(s)
    lines = [re.sub(r'[ \t]+', ' ', l).strip() for l in s.splitlines()]
    return '\n'.join(l for l in lines if l)

for u, r in idx.items():
    if r.get('status') == 200 and 'path' in r:
        p = Path(r['path'])
        if not p.exists(): continue
        if u.endswith('.html') or 'html' in r.get('ct', ''):
            try:
                t = html_to_text(p.read_text(encoding='utf-8', errors='ignore'))
                (TXT / (p.name + '.txt')).write_text(t, encoding='utf-8')
            except Exception as e:
                print('html err', p.name, e)

# Search trees for specific files
T = BASE / 'trees'
trees = {}
for f in T.iterdir():
    if f.name.startswith('api.github.com_repos_') and '_git_trees_' in f.name:
        trees[f.name] = [e['path'] for e in json.loads(f.read_text())['tree']]

for lbl, kw in [
    ('chrono', ['chtimestep', 'chintegrator', 'timestepper', 'implicit', 'chcontactforce', 'chmaterialcomposition', 'chcollisionshape', 'chsphere']),
    ('hoomd-blue', ['twostep', 'integrator', 'method', 'pairtable', 'tablepotential', 'pair_force', 'forcecustom', 'customforce', 'md/force']),
    ('warp', ['sim', 'solver', 'integrator', 'particle']),
    ('sofa', ['addforce', 'torque', 'dampingforcefield', 'springforcefield', 'constantforcefield', 'boxstl', 'transform', 'python']),
    ('physx', ['pbd', 'particle', 'forcefield', 'deformable', 'contactmodif']),
    ('genesis-world', ['custom', 'force', 'boundary', 'constraint']),
]:
    print('===', lbl)
    for fn, ps in trees.items():
        if lbl.replace('-','_') in fn.lower() or (lbl=='chrono' and 'projectchrono' in fn) or (lbl=='hoomd-blue' and 'hoomd-blue' in fn) or (lbl=='physx' and 'PhysX' in fn):
            for kw1 in kw:
                m = [p for p in ps if kw1 in p.lower() and not p.startswith(('test', 'tools/', 'skills/'))][:8]
                if m: print(' ', kw1, m[:6])

# OpenAlex canonical paper lookup (sequential)
UA = {'User-Agent': 'Mozilla/5.0 (compatible; T012-scientific-audit/1.0)'}
queries = {
    'lammps': 'LAMMPS a flexible simulation tool for particle-based materials modeling',
    'chrono': 'Chrono A Multi-Physics Dynamics Engine for Complex Systems',
    'mujoco': 'MuJoCo A physics engine for model-based control',
    'sofa': 'SOFA A Multi-Model Framework for Interactive Physical Simulation',
    'taichi': 'Taichi A Language for High-Performance Computation on Spatially Sparse Data Structures',
    'warp': 'Warp A High-Performance Python Framework for GPU Simulation and Graphics Macklin',
    'genesis': 'Genesis A Generative and Universal Physics Engine for Robotics and Beyond',
    'yade': 'A new open-source software developed for numerical simulations using discrete modeling methods',
    'hoomd': 'HOOMD-blue A general purpose particle simulation software package',
    'mercurydpm': 'MercuryDPM A versatile open-source discrete element code',
    'jaxmd': 'JAX M.D. A Framework for Differentiable Physics',
    'siconos': 'SICONOS modeling and simulation of nonsmooth dynamical systems',
}
out = {}
for k, q in queries.items():
    url = 'https://api.openalex.org/works?per-page=3&search=' + urllib.parse.quote(q)
    try:
        req = urllib.request.Request(url, headers=UA)
        with urllib.request.urlopen(req, timeout=30) as r:
            d = json.loads(r.read())
        res = [{'title': w.get('title'), 'year': w.get('publication_year'), 'doi': w.get('doi'), 'cited_by': w.get('cited_by_count'), 'venue': (w.get('primary_location') or {}).get('source', {}).get('display_name') if (w.get('primary_location') or {}).get('source') else None, 'open_access_url': ((w.get('open_access') or {}).get('oa_url'))} for w in d.get('results', [])]
        out[k] = res
        print(k, res[:2])
    except Exception as e:
        print('openalex err', k, repr(e))
    time.sleep(0.4)
(BASE / 'papers' / 'openalex_papers.json').write_text(json.dumps(out, indent=1))
