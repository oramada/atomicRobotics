import json, hashlib, urllib.request, concurrent.futures, datetime, re
from pathlib import Path

BASE = Path('runs/T012/a001/evidence/upstream')
UA = {'User-Agent': 'Mozilla/5.0 (compatible; T012-scientific-audit/1.0)'}
index_path = BASE / 'upstream_index.json'
index = json.loads(index_path.read_text())

# Find exact paths from trees
T = BASE / 'trees'
def treepaths(sub):
    f = next(x for x in T.iterdir() if sub in x.name)
    return [e['path'] for e in json.loads(f.read_text())['tree']]

hp = treepaths('hoomd-blue_git_trees')
print('hoomd force py:', [p for p in hp if p.startswith('hoomd/md/force') or p.endswith('md_methods.py') or ('methods/' in p and p.endswith('.py'))])
print('hoomd custom force:', [p for p in hp if 'CustomForce' in p or 'EvaluatorPairTable.h' in p])

sp = treepaths('sofa-framework_sofa_git_trees')
print('sofa pair inl:', [p for p in sp if 'PairInteractionForceField' in p or 'ForceField.h' in p and 'core/behavior' in p])

urls = []
def gh(repo, branch, paths):
    for p in paths:
        urls.append(f'https://raw.githubusercontent.com/{repo}/{branch}/{p}')

gh('NVIDIA/warp', 'main', ['PUBLICATIONS.md', 'CHANGELOG.md', 'warp/examples/optim/example_particle_repulsion.py'])
gh('projectchrono/chrono', 'main', [
    'src/chrono/timestepper/ChTimestepper.h', 'src/chrono/timestepper/ChTimestepperImplicit.h',
    'src/chrono/timestepper/ChTimestepperHHT.h', 'src/chrono/timestepper/ChTimestepperExplicit.h',
    'src/chrono/timestepper/ChTimestepperImplicit.cpp', 'src/chrono/timestepper/ChIntegrable.h',
    'src/chrono/physics/ChContactForcePhysicalSMC.h', 'src/chrono/collision/ChCollisionShape.h',
    'src/chrono/collision/ChCollisionShapeSphere.h', 'src/chrono/physics/ChSystemSMC.cpp'
])
gh('NVIDIA-Omniverse/PhysX', 'main', [
    'physx/include/PxPBDParticleSystem.h', 'physx/include/PxContactModifyCallback.h',
    'physx/snippets/snippetcontactmodification/SnippetContactModification.cpp',
    'physx/include/PxPBDMaterial.h', 'physx/include/PxFiltering.h'
])
gh('glotzerlab/hoomd-blue', 'trunk', [
    'hoomd/CustomForceCompute.h', 'hoomd/CustomForceCompute.cc',
    'hoomd/md/EvaluatorPairTable.h', 'hoomd/md/IntegrationMethodTwoStep.h',
    'hoomd/md/IntegratorTwoStep.h', 'hoomd/md/TwoStepNVE.h',
    'hoomd/md/pair/friction.py', 'sphinx-doc/hoomd/md/module-pair.rst'
])
gh('sofa-framework/sofa', 'master', [
    'Sofa/framework/Core/src/sofa/core/behavior/PairInteractionForceField.inl',
    'Sofa/framework/Core/src/sofa/core/behavior/ForceField.h',
    'Sofa/Component/MechanicalLoad/src/sofa/component/mechanicalload/ConstantForceField.h'
])

urls += [
    'https://api.github.com/repos/MercuryDPM/MercuryDPM',
    'https://raw.githubusercontent.com/newton-physics/newton/main/README.md',
]
# Genesis citation file
urls.append('https://raw.githubusercontent.com/Genesis-Embodied-AI/genesis-world/main/CITATION.cff')

# Filter out paths we know 404 for (hoomd CustomForceCompute at root is hoomd/CustomForceCompute.h per tree above)
urls = [u for u in urls if 'hoomd/CustomForce' not in u or True]

def job(url):
    try:
        req = urllib.request.Request(url, headers=UA)
        with urllib.request.urlopen(req, timeout=40) as r:
            data = r.read()
            furl = r.geturl()
            ct = r.headers.get('Content-Type', '')
        s = re.sub(r'^https?://', '', url)
        s = re.sub(r'[^A-Za-z0-9._-]+', '_', s)[:230]
        p = BASE / 'src' / s
        p.write_bytes(data)
        return url, {'status': 200, 'final_url': furl, 'bytes': len(data), 'sha256': hashlib.sha256(data).hexdigest(), 'path': str(p).replace('\\', '/'), 'ct': ct, 'ts': datetime.datetime.now(datetime.timezone.utc).isoformat()}
    except Exception as e:
        return url, {'status': 'ERR', 'error': repr(e), 'ts': datetime.datetime.now(datetime.timezone.utc).isoformat()}

with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
    for u, rec in ex.map(job, urls):
        index[u] = rec
        if rec['status'] != 200:
            print('ERR', u, rec['error'])
index_path.write_text(json.dumps(index, indent=1))
print('Batch 3 done:', len(urls), 'ok=', sum(1 for r in [index[u] for u in urls] if r['status']==200))

# Save MercuryDPM tree if repo info succeeded
murl = 'https://api.github.com/repos/MercuryDPM/MercuryDPM'
if index[murl]['status'] == 200:
    d = json.loads(Path(index[murl]['path']).read_text())
    turl = f"https://api.github.com/repos/MercuryDPM/MercuryDPM/git/trees/{d['default_branch']}?recursive=1"
    _, trec = job(turl)
    index[turl] = trec
    index_path.write_text(json.dumps(index, indent=1))
    if trec['status'] == 200:
        mp = [e['path'] for e in json.loads(Path(trec['path']).read_text())['tree']]
        print('mercurydpm key files:', [p for p in mp if p.endswith(('.h', '.cpp')) and any(k in p for k in ['BaseInteraction', 'BaseForceLaw', 'BaseParticle', 'BaseSpecies', 'ElasticForce', 'DampedSpring', 'FrictionForceLaw', 'ContactForceLaw', 'SpringForceLaw', 'SlidingFriction', 'SphericalParticle', 'Custom'])][:30])
