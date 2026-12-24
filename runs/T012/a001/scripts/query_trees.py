import json, sys
from pathlib import Path
T = Path('runs/T012/a001/evidence/upstream/trees')
summary = json.loads((T/'repo_summary.json').read_text())
mp = {}
for repo, info in summary.items():
    if 'full_name' not in info: continue
    for x in T.iterdir():
        if x.name.startswith('api.github.com_repos_') and x.name.endswith('_recursive_1'):
            if info['default_branch'] in x.name and info['full_name'].replace('/','_') in x.name:
                mp[info['full_name']] = x

def find(key, filt, limit=45):
    d = json.loads(mp[key].read_text())
    ps = [e['path'] for e in d.get('tree', []) if filt(e['path'].lower())]
    return ps[:limit], len(ps)

queries = [
 ('lammps/lammps', lambda p: ('pair_gran' in p or 'pair_python' in p or 'fix_adapt.cpp' in p or 'fix_dt_reset.cpp' in p) and p.endswith(('.cpp','.h'))),
 ('projectchrono/chrono', lambda p: any(k in p for k in ['chload.h', 'chforce.h', 'chsystem.h', 'chsystemsmc.h', 'chintegrator', 'chmaterialcompositioncallback', 'chcollisionmodel.h', 'chbody.h', 'chbody_particle.h', 'chbodyeasy.h']) and p.endswith('.h')),
 ('google-deepmind/mujoco', lambda p: ('engine_plugin' in p or 'engine_forward' in p or 'engine_core' in p or 'engine_user' in p or 'engine_io' in p or 'include/mujoco/plugin' in p or 'engine_collision' in p) and p.endswith(('.c','.h'))),
 ('NVIDIA-Omniverse/PhysX', lambda p: ('pxspheregeometry.h' in p or 'pxrigidbody.h' in p or 'pxscenedesc.h' in p or 'pxparticle' in p or 'pxforcefield' in p or 'pximmediatemode' in p or 'pxcontactmodification' in p or 'pxscene.h' in p) and p.endswith('.h')),
 ('sofa-framework/sofa', lambda p: ('pairinteractionforcefield.h' in p or 'integration_scheme.h' in p or 'integrationscheme.h' in p or 'eulerimplicit' in p or 'collisionmodel.h' in p or 'uniformmass.h' in p or 'spheremodel.h' in p or 'mechanicalobject.h' in p) and p.endswith(('.h','.hpp'))),
 ('taichi-dev/taichi', lambda p: p.endswith('.md') and any(k in p for k in ['readme', 'install', 'arch', 'vulkan', 'lang', 'kernel'])),
 ('NVIDIA/warp', lambda p: ('docs/' in p and p.endswith('.md')) and any(k in p for k in ['sim', 'kernel', 'runtime', 'device', 'overview', 'install', 'quickstart', 'index', 'interop'])),
 ('Genesis-Embodied-AI/genesis-world', lambda p: p.endswith('README.md') or ('genesis/engine/solvers/' in p and p.endswith('.py') and p.count('/')<=4) or ('genesis/engine/entities/' in p and 'particle' in p and p.endswith('.py'))),
 ('glotzerlab/hoomd-blue', lambda p: (p.endswith('.rst') or p.endswith('.md')) and any(k in p for k in ['install', 'custom', 'pair_potential', 'force', 'integration_method', 'updater']) or p.endswith('PairPotential.h') or p.endswith('ForceCompute.h') or p.endswith('Integrator.h') or p.endswith('custom.py')),
]
for repo, f in queries:
    res = find(repo, f)
    print(repo, res[1])
    for p in res[0]: print('  ', p)
