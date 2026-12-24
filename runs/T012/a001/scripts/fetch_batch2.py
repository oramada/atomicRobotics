import json, hashlib, urllib.request, urllib.parse, concurrent.futures, datetime, re
from pathlib import Path

BASE = Path('runs/T012/a001/evidence/upstream')
for s in ['src', 'pages', 'trees', 'papers', 'conda']:
    (BASE / s).mkdir(parents=True, exist_ok=True)

UA = {'User-Agent': 'Mozilla/5.0 (compatible; T012-scientific-audit/1.0)'}
index_path = BASE / 'upstream_index.json'
index = json.loads(index_path.read_text()) if index_path.exists() else {}

def safe_name(url):
    s = re.sub(r'^https?://', '', url)
    return re.sub(r'[^A-Za-z0-9._-]+', '_', s)[:230]

def job(url, subdir):
    try:
        req = urllib.request.Request(url, headers=UA)
        with urllib.request.urlopen(req, timeout=40) as r:
            data = r.read()
            furl = r.geturl()
            ct = r.headers.get('Content-Type', '')
        p = BASE / subdir / safe_name(url)
        p.write_bytes(data)
        return url, {'status': 200, 'final_url': furl, 'bytes': len(data), 'sha256': hashlib.sha256(data).hexdigest(), 'path': str(p).replace('\\', '/'), 'ct': ct, 'ts': datetime.datetime.now(datetime.timezone.utc).isoformat()}
    except Exception as e:
        return url, {'status': 'ERR', 'error': repr(e), 'ts': datetime.datetime.now(datetime.timezone.utc).isoformat()}

urls = []

def gh(repo, branch, paths):
    for p in paths:
        urls.append((f'https://raw.githubusercontent.com/{repo}/{branch}/{p}', 'src'))

gh('lammps/lammps', 'develop', [
    'src/GRANULAR/pair_gran_hooke_history.h', 'src/GRANULAR/pair_gran_hooke_history.cpp',
    'src/PYTHON/pair_python.h', 'src/PYTHON/pair_python.cpp',
    'src/fix_dt_reset.cpp', 'src/fix_dt_reset.h', 'src/fix_adapt.h', 'src/fix_adapt.cpp',
    'src/atom_vec_sphere.cpp', 'src/atom_vec.cpp', 'src/integrate.cpp', 'src/integrate.h',
    'src/angle.cpp', 'src/fix.h', 'src/pair.h', 'src/neighbor.h'
])

gh('projectchrono/chrono', 'main', [
    'src/chrono/utils/ChForceFunctors.h', 'src/chrono/physics/ChLoad.h', 'src/chrono/physics/ChForce.h',
    'src/chrono/physics/ChSystem.h', 'src/chrono/physics/ChSystemSMC.h',
    'src/chrono/physics/ChContactMaterialSMC.h', 'src/chrono/physics/ChBody.h',
    'src/chrono/physics/ChBodyEasy.h', 'src/chrono/physics/ChPhysicsItem.h',
    'src/chrono/collision/ChCollisionModel.h', 'src/chrono/physics/ChItem3D.h',
    'src/chrono/physics/ChBodyAuxRef.h', 'README.md', 'cmake/README.md'
])
# extra chrono time integrator header search via known paths
urls += [
    ('https://raw.githubusercontent.com/projectchrono/chrono/main/src/chrono/solver/ChSolver.h', 'src'),
    ('https://raw.githubusercontent.com/projectchrono/chrono/main/src/chrono/physics/ChSystemDescriptor.h', 'src'),
]

gh('google-deepmind/mujoco', 'main', [
    'include/mujoco/mujoco.h', 'include/mujoco/mjplugin.h', 'include/mujoco/mjbatch.h',
    'include/mujoco/mjmodel.h', 'include/mujoco/mjdata.h', 'include/mujoco/mjtype.h',
    'src/engine/engine_callback.c', 'src/engine/engine_plugin.cc', 'src/engine/engine_forward.c',
    'src/engine/engine_passive.c', 'src/engine/engine_core_constraint.c',
    'doc/APIreference/functions_override.rst', 'doc/APIreference/APIglobals.rst',
    'doc/computation/index.rst', 'doc/programming/extension.rst', 'doc/programming/simulation.rst',
    'doc/mjx.rst', 'doc/XMLreference.rst', 'plugin/actuator/pid.cc'
])

gh('NVIDIA-Omniverse/PhysX', 'main', [
    'physx/include/PxRigidBody.h', 'physx/include/geometry/PxSphereGeometry.h',
    'physx/include/PxParticleSystem.h', 'physx/include/PxParticleMaterial.h',
    'physx/include/PxImmediateMode.h', 'physx/include/PxScene.h', 'physx/include/PxSceneDesc.h',
    'physx/include/PxParticleNeighborhoodProvider.h', 'physx/include/extensions/PxParticleExt.h',
    'README.md', 'physx/README.md'
])

gh('sofa-framework/sofa', 'master', [
    'Sofa/framework/Core/src/sofa/core/behavior/PairInteractionForceField.h',
    'Sofa/framework/Core/src/sofa/core/behavior/BaseIntegrationScheme.h',
    'Sofa/Component/Collision/Geometry/src/sofa/component/collision/geometry/SphereCollisionModel.h',
    'Sofa/Component/Mass/src/sofa/component/mass/UniformMass.h',
    'Sofa/Component/StateContainer/src/sofa/component/statecontainer/MechanicalObject.h',
    'Sofa/Component/IntegrationScheme/Backward/src/sofa/component/integrationscheme/backward/EulerImplicitIntegrationScheme.h',
    'README.md'
])

gh('taichi-dev/taichi', 'master', [
    'docs/lang/articles/faqs/install.md', 'docs/lang/articles/about/overview.md',
    'docs/lang/articles/kernels/kernel_function.md', 'docs/lang/articles/math/linear_solver.md',
    'docs/lang/articles/advanced/odop.md', 'docs/lang/articles/get-started/accelerate_pytorch.md',
    'python/taichi/config.py', 'python/taichi/lang/impl.py'
])

gh('NVIDIA/warp', 'main', [
    'pyproject.toml', 'README.md', 'docs/index.rst', 'docs/user_guide/installation.rst',
    'docs/user_guide/runtime.rst', 'docs/user_guide/compatibility.rst', 'docs/user_guide/limitations.rst',
    'warp/native/hashgrid.h', 'warp/native/spatial.h', 'warp/context.py', 'warp/_src/context.py'
])

gh('Genesis-Embodied-AI/genesis-world', 'main', [
    'README.md', 'pyproject.toml', 'genesis/engine/solvers/particle_solver.py',
    'genesis/engine/solvers/pbd_solver.py', 'genesis/engine/solvers/rigid/rigid_solver.py',
    'genesis/engine/entities/particle_entity.py', 'genesis/engine/solvers/base_solver.py',
    'genesis/options/solvers.py', 'genesis/engine/solvers/mpm_solver.py'
])

gh('glotzerlab/hoomd-blue', 'trunk', [
    'INSTALLING.rst', 'sphinx-doc/installation.rst', 'sphinx-doc/hoomd/md/force/custom.rst',
    'sphinx-doc/howto/custom-md-potential.rst', 'sphinx-doc/hoomd/update/customupdater.rst',
    'sphinx-doc/hoomd/md/pair/forceshiftedlj.rst', 'hoomd/md/PotentialPair.h',
    'hoomd/md/pair/pair.py', 'hoomd/md/pair/friction.py', 'hoomd/md/AnisoPotentialPair.h',
    'hoomd/md/Integrator.h', 'hoomd/hpmc/PairPotential.h', 'hoomd/ParticleData.h'
])

gh('google/jax-md', 'main', [
    'README.md', 'jax_md/energy.py', 'jax_md/quantity.py', 'jax_md/simulate.py',
    'jax_md/partition.py', 'jax_md/space.py', 'jax_md/minimize.py', 'jax_md/neighbor_fn'
])

# Newton framework check + Chrono solver/integrator files
urls += [
    ('https://api.github.com/repos/newton-physics/newton', 'trees'),
    ('https://raw.githubusercontent.com/projectchrono/chrono/main/src/chrono/physics/ChTimestepper.h', 'src'),
    ('https://raw.githubusercontent.com/projectchrono/chrono/main/src/chrono/physics/ChTimestepperHHT.h', 'src'),
]

# HTML pages batch 2
pages = [
    'https://mujoco.readthedocs.io/en/latest/programming/index.html',
    'https://mujoco.readthedocs.io/en/latest/programming/extension.html',
    'https://mujoco.readthedocs.io/en/latest/programming/simulation.html',
    'https://mujoco.readthedocs.io/en/latest/computation/index.html',
    'https://mujoco.readthedocs.io/en/latest/XMLreference.html',
    'https://nvidia-omniverse.github.io/PhysX/physx/5.6.0/docs/Simulation.html',
    'https://nvidia-omniverse.github.io/PhysX/physx/5.6.0/docs/RigidBodyCollision.html',
    'https://nvidia-omniverse.github.io/PhysX/physx/5.6.0/docs/AdvancedCollisionDetection.html',
    'https://nvidia-omniverse.github.io/PhysX/physx/5.6.0/docs/index.html',
    'https://nvidia.github.io/warp/stable/',
    'https://yade-dem.org/doc/yade.wrapper.html',
    'https://yade-dem.org/doc/installation.html',
    'https://docs.projectchrono.org/',
    'https://projectchrono.org/pychrono/',
]
for p in pages:
    urls.append((p, 'pages'))

# Anaconda package info
urls += [
    ('https://api.anaconda.org/package/projectchrono/pychrono', 'conda'),
    ('https://api.anaconda.org/package/conda-forge/hoomd', 'conda'),
    ('https://api.anaconda.org/package/conda-forge/lammps', 'conda'),
    ('https://api.anaconda.org/package/conda-forge/mercurydpm', 'conda'),
]

# Crossref canonical papers
titles = {
    'lammps': 'LAMMPS - a flexible simulation tool for particle-based materials modeling at the atomic, meso, and continuum scales Thompson',
    'chrono': 'Chrono: A Multi-Physics Dynamics Engine for Complex Systems',
    'mujoco': 'MuJoCo: A physics engine for model-based control Todorov Erez Tassa',
    'sofa': 'SOFA: A Multi-Model Framework for Interactive Physical Simulation Faure',
    'taichi': 'Taichi: A Language for High-Performance Computation on Spatially Sparse Data Structures',
    'warp': 'Warp: A High-Performance Python Framework for GPU Simulation and Graphics Macklin',
    'genesis': 'Genesis: A Generative and Universal Physics Engine for Robotics and Beyond',
    'yade': 'A new open-source software developed for numerical simulations using discrete modeling methods Kozicki Donze',
    'hoomd': 'HOOMD-blue: A general purpose particle simulation software package',
    'mercurydpm': 'MercuryDPM: A versatile open-source discrete element code',
    'jaxmd': 'JAX, M.D.: A Framework for Differentiable Physics Schoenholz Cubuk',
    'siconos': 'SICONOS framework: a computational platform for modeling and simulating nonsmooth dynamical systems Acary',
}
for k, t in titles.items():
    urls.append(('https://api.crossref.org/works?rows=3&query.bibliographic=' + urllib.parse.quote(t), 'papers'))

# YADE raw files from GitLab
for yp in ['core/Body.hpp', 'core/State.hpp', 'core/ForceContainer.hpp', 'pkg/common/Sphere.hpp', 'pkg/dem/FrictPhys.hpp', 'pkg/dem/ElasticContactLaw.cpp', 'doc/installation.rst', 'core/Scene.hpp']:
    urls.append((f'https://gitlab.com/yade-dev/trunk/-/raw/master/{yp}', 'src'))

results = {}
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
    futs = [ex.submit(job, u, sub) for u, sub in urls]
    for f in concurrent.futures.as_completed(futs):
        u, rec = f.result()
        results[u] = rec
        if rec['status'] == 'ERR':
            print('ERR', u, rec['error'][:120])

index.update(results)
index_path.write_text(json.dumps(index, indent=1))
print('Batch 2 total urls:', len(urls), 'ok:', sum(1 for r in results.values() if r['status']==200))
