import json, urllib.request, hashlib, datetime, re
from pathlib import Path

BASE = Path('runs/T012/a001')
UP = BASE / 'evidence/upstream'
SRC = UP / 'src'
idx_path = UP / 'upstream_index.json'
idx = json.loads(idx_path.read_text(encoding='utf-8'))


def fetch(url, tag_name=None):
    try:
        req = urllib.request.Request(url, headers={'User-Agent': 't012-public-doc-check'})
        with urllib.request.urlopen(req, timeout=30) as r:
            b = r.read()
        clean = url.split('://', 1)[1].replace('raw.githubusercontent.com/', '').replace('/(tree/)', '/').replace('/', '_')
        name = ('pin_' + tag_name + '_' + clean) if tag_name else ('v_' + clean)
        fp = SRC / name[:190]
        fp.write_bytes(b)
        idx[url] = {'status': 200, 'bytes': len(b), 'sha256': hashlib.sha256(b).hexdigest(),
                    'path': str(fp).replace('\\', '/'),
                    'ts': datetime.datetime.now(datetime.timezone.utc).isoformat()}
        return fp
    except Exception as e:
        idx[url] = {'status': 'ERR', 'error': str(e),
                    'ts': datetime.datetime.now(datetime.timezone.utc).isoformat()}
        print('FETCH ERR', url, e)
        return None


# 1. MercuryDPM search result
p_merc = SRC / 'api.github.com_search_repositories_q_MercuryDPM'
merc_repos = []
if p_merc.exists():
    d = json.loads(p_merc.read_text(encoding='utf-8'))
    for it in d.get('items', [])[:8]:
        merc_repos.append({'full_name': it['full_name'], 'stars': it['stargazers_count'], 'url': it['html_url'], 'desc': it.get('description'), 'license': (it.get('license') or {}).get('spdx_id')})
print('MercuryDPM search top:', json.dumps(merc_repos[:5], ensure_ascii=False))

# 2. Fetch missing tag-pinned files
fetch('https://raw.githubusercontent.com/lammps/lammps/stable_22Jul2025_update4/src/PLUGIN/plugin.cpp', 'LMP_22Jul2025_u4')
fetch('https://raw.githubusercontent.com/lammps/lammps/stable_22Jul2025_update4/src/PYTHON/pair_python.cpp', 'LMP_22Jul2025_u4')
fetch('https://raw.githubusercontent.com/lammps/lammps/stable_22Jul2025_update4/src/fix_adapt.cpp', 'LMP_22Jul2025_u4')
fetch('https://raw.githubusercontent.com/lammps/lammps/stable_22Jul2025_update4/src/GRANULAR/pair_granular.cpp', 'LMP_22Jul2025_u4')
fetch('https://raw.githubusercontent.com/lammps/lammps/stable_22Jul2025_update4/doc/src/Build_plugin.rst', 'LMP_22Jul2025_u4')
fetch('https://raw.githubusercontent.com/google-deepmind/mujoco/4.2.0/include/mujoco/mjtype.h', 'MJ_4.2.0')

# Chrono tree to find exact paths
try:
    req = urllib.request.Request('https://api.github.com/repos/projectchrono/chrono/git/trees/main?recursive=1', headers={'User-Agent': 't012-doc'})
    with urllib.request.urlopen(req, timeout=30) as r:
        chtr = json.loads(r.read())
    ch_paths = [e['path'] for e in chtr.get('tree', [])]
    for pat in ['ChContactForceTorqueSMC', 'ChLoader']:
        matches = [p for p in ch_paths if pat in p and p.endswith(('.h', '.cpp'))]
        print('chrono matches', pat, matches[:5])
    for rel in [p for p in ch_paths if 'ChContactForceTorqueSMC' in p and p.endswith(('.h', '.cpp'))][:2]:
        fetch('https://raw.githubusercontent.com/projectchrono/chrono/main/' + rel, 'CHRONO_main')
    # also find LAMMPS tag version of Build_plugin or Plugin doc if 404
except Exception as e:
    print('chrono tree err', e)

idx_path.write_text(json.dumps(idx, indent=2), encoding='utf-8')

# 3. Verify regex claims against local files
# Map claim_id -> (glob substring or exact local filename, regex, expected note)
checks = [
    ('LMP_VER', 'pin_LMP_22Jul2025_u4_raw.githubusercontent.com_lammps_lammps_stable_22Jul2025_update4_src_version.h', r'LAMMPS_VERSION'),
    ('LMP_PLUGIN_VERSION_CHECK', 'pin_LMP_22Jul2025_u4_raw.githubusercontent.com_lammps_lammps_stable_22Jul2025_update4_src_PLUGIN_plugin.cpp', r'version|PLUGIN|open'),
    ('LMP_NVE_SPHERE_SPIN_R2', 'raw.githubusercontent.com_lammps_lammps_stable_22Jul2025_update4_src_fix_nve_sphere.cpp', r'dtirotate\s*=.*radius\[i\]\*radius\[i\]'),
    ('LMP_PAIR_PYTHON_CALL', 'pin_LMP_22Jul2025_u4_raw.githubusercontent.com_lammps_lammps_stable_22Jul2025_update4_src_PYTHON_pair_python.cpp', r'PyObject_CallObject|PyTuple_Pack'),
    ('LMP_FIX_ADAPT_MASS_NO', 'pin_LMP_22Jul2025_u4_raw.githubusercontent.com_lammps_lammps_stable_22Jul2025_update4_src_fix_adapt.cpp', r'massflag|rmass\[i\]\s*=|diameter'),
    ('LMP_PROPERTY_ATOM_GHOST_DOC', 'mujoco_never_match', r'xxx'),
    ('MJ_PASSIVE_PLUGIN_COMPUTE', 'pin_google-deepmind_mujoco_4.2.0_src_engine_engine_passive.c', r'plugin_compute|mjPLUGIN_PASSIVE|mjp_computePlugin'),
    ('MJ_ADVANCE_DOC', 'pin_google-deepmind_mujoco_4.2.0_doc_programming_extension.rst', r'advance.*called after|overwrite.*act'),
    ('MJ_INTEGRATOR_ENUM', 'pin_MJ_4.2.0_google-deepmind_mujoco_4.2.0_include_mujoco_mjtype.h', r'mjINT_EULER|mjINT_RK4|mjINT_IMPLICITFAST|mjINT_DISCRETE'),
    ('MJ_CB_PASSIVE', 'raw.githubusercontent.com_google-deepmind_mujoco_main_include_mujoco_mujoco.h', r'mjcb_passive|mjcb_control|mj_forward\('),
    ('MJ_BATCH_H', 'raw.githubusercontent.com_google-deepmind_mujoco_main_include_mujoco_mjbatch.h', r'mj_batch|thread|nthread'),
    ('CHRONO_SMC_CALC', 'ChContactForceTorqueSMC', r'CalculateForceTorque|delta|ChWrenchd'),
    ('CHRONO_SYSTEM_SMC_SET', 'ChSystemSMC.h', r'SetContactForceTorqueAlgorithm'),
    ('CHRONO_BODY_MASS_INERTIA', 'ChBody.h', r'SetMass\(|SetInertia\('),
    ('CHRONO_SYSTEM_TIMESTEPPER', 'ChSystem.h', r'SetTimestepper'),
    ('CHRONO_TIMESTEPPER_ADVANCE', 'ChTimestepper.h', r'Advance'),
    ('PHYSX_SETGEOM_CONTINUITY', 'PxShape.h', r'resting|continuity|setGeometry'),
    ('PHYSX_INERTIA_TENSOR', 'PxRigidBody.h', r'setMassSpaceInertiaTensor|setMass\('),
    ('WARP_CPU_SERIAL', 'docs_user_guide_runtime.rst', r'CPU.*serial|serial.*CPU|single.thread'),
    ('GENESIS_GPU_BACKENDS', 'genesis____init__.py', r'cuda.*amdgpu.*metal.*cpu|amdgpu'),
    ('GENESIS_FORCEFIELD_PBD', 'genesis_engine_force_fields.py', r'class ForceField|def'),
    ('JAXMD_NEIGHBOR_OVERFLOW', 'raw.githubusercontent.com_jax-md_jax-md_main_jax_md_partition.py', r'did_buffer_overflow|cell_capacity'),
    ('JAXMD_FORCE_GRAD', 'jax-md_main_jax_md_quantity.py', r'def force\('),
    ('HOOMD_CUSTOM_ANISO', 'hoomd_md_force.py', r'aniso|set_forces|torque'),
    ('HOOMD_HOOMDRS_RECOMMEND', 'howto_custom-md-potential.rst', r'hoomd-rs'),
    ('YADE_STATE_INERTIA', 'core_State.hpp', r'mass|inertia|angVel'),
    ('YADE_FORCE_CONTAINER', 'core_ForceContainer.hpp', r'addForce|addTorque'),
    ('SOFA_SPHERE_RADIUS', 'SphereCollisionModel.h', r'radius'),
    ('SOFA_UNIFORM_MASS', 'UniformMass.h', r'massDensity|mass'),
    ('SOFA_FORCEFIELD_ADDFORCE', 'ForceField.h', r'addForce'),
    ('SOFA_INTEGRATION_SCHEME', 'BaseIntegrationScheme.h', r'integrate'),
    ('NEWTON_README_GPU', 'newton_main_README.md', r'Turing|CUDA|MuJoCo'),
]

# fix LMP property atom doc path
results = {}
for cid, name_pat, rx in checks:
    matches = []
    if name_pat == 'mujoco_never_match':
        files = list((UP / 'txt').glob('docs.lammps.org_fix_property_atom.html.txt'))
        rx2 = r'NOT updated every timestep|ghost.*not updated|not.*updated.*every'
    else:
        files = [p for p in SRC.iterdir() if name_pat.lower() in p.name.lower() and p.stat().st_size > 0]
        # prefer pin_ or pinned exact name for non-Chrono
        if not name_pat.startswith('pin_') and cid not in ('CHRONO_SMC_CALC',):
            pref = [p for p in files if not p.name.startswith('https_')]
            if pref: files = pref
        rx2 = rx
    hits = []
    for fp in files[:4]:
        try:
            lines = fp.read_text(encoding='utf-8', errors='replace').splitlines()
        except Exception:
            continue
        for i, l in enumerate(lines, 1):
            if re.search(rx2, l, re.I):
                hits.append({'line': i, 'text': l.strip()[:240]})
                break
    results[cid] = {'matched_files': [str(f.name) for f in files[:4]], 'first_hits': hits}

(BASE / 'evidence/verified_citations.json').write_text(json.dumps({'mercury_repos': merc_repos, 'checks': results}, indent=2, ensure_ascii=False), encoding='utf-8')
for k, v in results.items():
    print(k, '->', v['matched_files'][:1], v['first_hits'][:2])
