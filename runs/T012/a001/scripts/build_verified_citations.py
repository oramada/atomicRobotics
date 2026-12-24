import json, re, hashlib
from pathlib import Path

BASE = Path('runs/T012/a001')
UP = BASE / 'evidence/upstream'
SRC = UP / 'src'


def find_file(substr):
    return next((p for p in SRC.iterdir() if substr in p.name), None)


records = []


def grab(cid, path_sub, rx, url, note, max_hits=4):
    fp = find_file(path_sub) if isinstance(path_sub, str) else path_sub
    if not fp or not fp.exists():
        records.append({'id': cid, 'url': url, 'error': 'file not found for ' + str(path_sub), 'note': note})
        return
    lines = fp.read_text(encoding='utf-8', errors='replace').splitlines()
    hits = []
    for i, l in enumerate(lines, 1):
        if re.search(rx, l, re.I):
            hits.append({'line': i, 'text': l.strip()[:220]})
            if len(hits) >= max_hits:
                break
    b = fp.read_bytes()
    records.append({'id': cid, 'url': url, 'local_file': str(fp.relative_to(BASE)).replace('\\', '/'),
                    'sha256': hashlib.sha256(b).hexdigest(), 'hits': hits, 'note': note})


grab('LMP_VERSION', 'version.h', r'LAMMPS_VERSION', 'https://github.com/lammps/lammps/blob/stable_22Jul2025_update4/src/version.h', 'Matches PyPI lammps 2025.7.22.4.0')
grab('LMP_PLUGIN_DOC_VER', 'Developer_plugins.rst', r'LAMMPS Version string the plugin was compiled for', 'https://docs.lammps.org/Developer_plugins.html', 'version field of lammpsplugin_t')
grab('LMP_PLUGIN_DOC_SAME_COMPILER', 'Developer_plugins.rst', r'same compilers and libraries', 'https://docs.lammps.org/Developer_plugins.html', 'C++ ABI/compiler requirement')
grab('LMP_PLUGIN_CPP_VER_CHECK', 'pin2_lammps_lammps_stable_22Jul2025_update4_src_PLUGIN_plugin.cpp', r'LAMMPS_VERSION|version', 'https://github.com/lammps/lammps/blob/stable_22Jul2025_update4/src/PLUGIN/plugin.cpp', 'plugin loader', max_hits=5)
grab('LMP_FIX_NVE_SPHERE_R2', 'fix_nve_sphere.cpp', r'dtirotate\s*=.*radius\[i\]\*radius\[i\]', 'https://github.com/lammps/lammps/blob/stable_22Jul2025_update4/src/fix_nve_sphere.cpp', 'spin uses current radius^2', max_hits=2)
grab('LMP_FIX_NVE_SPHERE_INERTIA', 'fix_nve_sphere.cpp', r'0\.4|inertia', 'https://github.com/lammps/lammps/blob/stable_22Jul2025_update4/src/fix_nve_sphere.cpp', 'inertia context', max_hits=5)
grab('LMP_PAIR_PYTHON_CALL', 'pair_python.cpp', r'PyObject_CallObject|Py_BuildValue|PyFloat_FromDouble', 'https://github.com/lammps/lammps/blob/stable_22Jul2025_update4/src/PYTHON/pair_python.cpp', 'per-pair Python call', max_hits=5)
grab('LMP_FIX_ADAPT_MASSNO', 'pin2_lammps_lammps_stable_22Jul2025_update4_src_fix_adapt.cpp', r'mass no|massflag', 'https://github.com/lammps/lammps/blob/stable_22Jul2025_update4/src/fix_adapt.cpp', 'mass keyword option', max_hits=4)
grab('LMP_FIX_ADAPT_MASS_UPD', 'pin2_lammps_lammps_stable_22Jul2025_update4_src_fix_adapt.cpp', r'rmass\[i\]\s*=|set_mass', 'https://github.com/lammps/lammps/blob/stable_22Jul2025_update4/src/fix_adapt.cpp', 'where rmass updated', max_hits=4)
grab('LMP_PROP_ATOM_GHOST', SRC.parent / 'txt/docs.lammps.org_fix_property_atom.html.txt', r'not updated every', 'https://docs.lammps.org/fix_property_atom.html', 'ghost values not updated every step')
grab('LMP_NVE_PLUGIN_EXAMPLE', 'nve2plugin.cpp', r'style = "fix"|lammpsplugin_init', 'https://github.com/lammps/lammps/blob/stable_22Jul2025_update4/examples/plugins/nve2plugin.cpp', 'custom integrator fix plugin registration', max_hits=2)
grab('LMP_PLUGIN_README', 'src_PLUGIN_README', r'without having to recompile', 'https://github.com/lammps/lammps/blob/stable_22Jul2025_update4/src/PLUGIN/README', 'runtime plugin load without rebuilding LAMMPS')

grab('MJ_PLUGIN_PASSIVE_CALL', 'pin_google-deepmind_mujoco_4.2.0_src_engine_engine_passive.c', r'plugin_compute|mjp_computePlugin|->compute\(', 'https://github.com/google-deepmind/mujoco/blob/4.2.0/src/engine/engine_passive.c', 'passive plugin compute hook invoked in mj_passive', max_hits=4)
grab('MJ_ADVANCE', 'pin_google-deepmind_mujoco_4.2.0_doc_programming_extension.rst', r'mjpPlugin\.advance.*called after|overwrite.*act', 'https://mujoco.readthedocs.io/en/latest/programming/extension.html', 'advance hook can overwrite state if built-in integrator not appropriate', max_hits=3)
grab('MJ_INTEGRATORS', 'mjtype.h', r'mjINT_EULER|mjINT_RK4|mjINT_IMPLICIT\b|mjINT_IMPLICITFAST|mjINT_DISCRETE', 'https://github.com/google-deepmind/mujoco/blob/4.2.0/include/mujoco/mjtype.h', 'built-in integrator enum', max_hits=6)
grab('MJ_CB_PASSIVE_42', 'pin_google-deepmind_mujoco_4.2.0_include_mujoco_mujoco.h', r'mjcb_passive|mjcb_control|mj_forward\(|mj_step\(|mj_setState|mj_getState', 'https://github.com/google-deepmind/mujoco/blob/4.2.0/include/mujoco/mujoco.h', 'callbacks and external stepping APIs in 4.2.0', max_hits=8)
grab('MJ_BATCH', 'mjbatch.h', r'thread pool|nthread|mj_batch', 'https://github.com/google-deepmind/mujoco/blob/4.2.0/include/mujoco/mjbatch.h', 'native batch thread pool API', max_hits=4)

grab('CHRONO_SMC_CLASS', 'pin3_projectchrono_chrono_main_src_chrono_physics_ChSystemSMC.h', r'class ChApi ChContactForceTorqueSMC|virtual ChWrenchd CalculateForceTorque|delta > 0|SetContactForceTorqueAlgorithm', 'https://github.com/projectchrono/chrono/blob/main/src/chrono/physics/ChSystemSMC.h', 'custom SMC force+torque hook and overlap-only condition', max_hits=8)
grab('CHRONO_BODY_SETMASS', 'ChBody.h', r'void SetMass\(double|SetInertia\(const ChMatrix33', 'https://github.com/projectchrono/chrono/blob/main/src/chrono/physics/ChBody.h', 'explicit mass/inertia independent of collision sphere', max_hits=4)
grab('CHRONO_SET_TIMESTEPPER', 'ChSystem.h', r'SetTimestepper\(.*ChTimestepper', 'https://github.com/projectchrono/chrono/blob/main/src/chrono/physics/ChSystem.h', 'custom timestepper hook')
grab('CHRONO_TS_ADVANCE', 'ChTimestepper.h', r'Advance\(double', 'https://github.com/projectchrono/chrono/blob/main/src/chrono/timestepper/ChTimestepper.h', 'timestepper Advance virtual method')

grab('PHYSX_SETGEOM_WARN', 'PxShape.h', r'continuity|resting on top of old', 'https://nvidia-omniverse.github.io/PhysX/physx/5.6.0/docs/Geometry.html', 'setGeometry warning')
grab('PHYSX_SETMASS_INERTIA', 'PxRigidBody.h', r'setMass\(\) does not update|setMassSpaceInertiaTensor', 'https://nvidia-omniverse.github.io/PhysX/physx/5.6.0/docs/RigidBodyDynamics.html', 'mass vs inertia decoupled', max_hits=3)
grab('PHYSX_CONTACT_MOD', 'PxContactModifyCallback.h', r'class PxContactModifyCallback|onContactModify', 'https://nvidia-omniverse.github.io/PhysX/physx/5.6.0/docs/RigidBodyCollision.html', 'contact modification callback exists')

grab('WARP_CPU_SERIAL', 'docs_user_guide_runtime.rst', r'executed in serial', 'https://nvidia.github.io/warp/user_guide/runtime.html', 'CPU kernels serial')
grab('NEWTON_GPU_REQ', 'newton_main_README.md', r'Turing|sm_75|MuJoCo', 'https://github.com/newton-physics/newton', 'Newton hardware/solver requirements', max_hits=4)
grab('GENESIS_BACKEND_LIST', 'genesis___init__.py', r'amdgpu', 'https://github.com/Genesis-Embodied-AI/genesis-world/blob/main/genesis/__init__.py', 'backend candidate list', max_hits=5)

grab('JAXMD_OVERFLOW', 'partition.py', r'did_buffer_overflow', 'https://github.com/jax-md/jax-md/blob/main/jax_md/partition.py', 'neighbor list overflow flag', max_hits=3)
grab('JAXMD_FORCE_GRAD', 'quantity.py', r'def force\(energy_fn', 'https://github.com/jax-md/jax-md/blob/main/jax_md/quantity.py', 'force = -grad(energy)')
grab('HOOMD_CUSTOM_SETFORCES', 'hoomd_md_force.py', r'set_forces|aniso', 'https://hoomd-blue.readthedocs.io/en/latest/hoomd/md/force/custom.html', 'Custom force arrays & torques', max_hits=4)
grab('HOOMD_RS_HOWTO', 'howto_custom-md-potential.rst', r'hoomd-rs', 'https://hoomd-blue.readthedocs.io/en/latest/howto/custom-md-potential.html', 'official recommendation to use hoomd-rs for custom pair potentials')
grab('YADE_STATE', 'core_State.hpp', r'\(Real,mass|inertia,|angVel', 'https://gitlab.com/yade-dev/trunk/-/raw/master/core/State.hpp', 'State mass/inertia/angVel', max_hits=3)
grab('YADE_FORCE', 'core_ForceContainer.hpp', r'addForce\(|addTorque\(', 'https://gitlab.com/yade-dev/trunk/-/raw/master/core/ForceContainer.hpp', 'explicit force/torque containers', max_hits=2)
grab('SOFA_SPHERE_R', 'SphereCollisionModel.h', r'd_radius', 'https://github.com/sofa-framework/sofa/blob/master/Sofa/Component/Collision/Geometry/src/sofa/component/collision/geometry/SphereCollisionModel.h', 'per-sphere radius data vector independent of mass')
grab('SOFA_FF_ADDFORCE', 'sofa_core_behavior_ForceField.h', r'void addForce\s*\(', 'https://github.com/sofa-framework/sofa/blob/master/Sofa/framework/Core/src/sofa/core/behavior/ForceField.h', 'custom ForceField hook')
grab('SOFA_PAIR_FF', 'PairInteractionForceField.h', r'addForce|PairInteractionForceField', 'https://github.com/sofa-framework/sofa/blob/master/Sofa/framework/Core/src/sofa/core/behavior/PairInteractionForceField.h', 'pair forcefield base class', max_hits=3)
grab('SOFA_INTEG_SCHEME', 'sofa_core_behavior_BaseIntegrationScheme.h', r'virtual.*integrate', 'https://github.com/sofa-framework/sofa/blob/master/Sofa/framework/Core/src/sofa/core/behavior/BaseIntegrationScheme.h', 'custom integration scheme hook')

(BASE / 'evidence/verified_citations.json').write_text(json.dumps(records, indent=2, ensure_ascii=False), encoding='utf-8')
for r in records:
    print(r['id'], '->', [(h['line'], h['text'][:100]) for h in r.get('hits', [])][:2] or r.get('error'))
