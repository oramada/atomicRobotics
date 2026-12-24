import csv, json
from pathlib import Path

BASE = Path('runs/T012/a001')
SURVEY = BASE / 'survey'

REQS = [
    ('R01', 'No preset macro robot shape', 'C (P)', 'Input positions decoded freely; no body/morphology grammar constraint needed from engine.'),
    ('R02', 'Arbitrary 3D material point arrangements', 'A/B/C (P)', 'Arbitrary 3D coordinates with d>=1.4h at launch; spheres and non-spherical walls/instruments.'),
    ('R03', 'Local material property differences', 'A/B/C (P)', 'Per-point b_i, chi_i, eta_i, kappa_i constant in rollout plus per-point gamma_i multipliers.'),
    ('R04', 'Custom interparticle potential and forces', 'A/B/C (P)', 'Exact U_ij = K h^3 A(q) - Gamma h^2 b_i b_j B(q), no substitution by Hertz/LJ/Morse.'),
    ('R05', 'Short-range attraction and repulsion', 'A/B/C (P)', 'Repulsive q<1, cohesive quartic tail 1<q<1.2, C1 force continuity at q=1 and q=1.2.'),
    ('R06', 'Dynamically varying interaction radius', 'A/B/C (P)', 'r_i = h exp(0.12 z_i) coupled to z_i state (anisotropic r_i(n) for Law Q).'),
    ('R07', 'Fixed inertial core, variable range', 'A/B/C (P)', 'Fixed m = rho v_h and I = 0.4 m h^2 while shell radius varies +-12.75%.'),
    ('R08', 'Internal material state evolution (Law D z)', 'A/B/C (P)', 'Projected flow v_h eta z_dot + d_z U + N_[-1,1](z) = p_i, wall d_z U included.'),
    ('R09', 'Unified scalar broadcast drive', 'A/B/C (P)', 'Single scalar u(t), |u|<=1, |u_dot|<=8, p_i = v_h chi_i gamma_i u.'),
    ('R10', 'No permanent connections', 'A/B/C (P)', 'No joints/welds/permanent bonds or pair-age physics between material points.'),
    ('R11', 'Dynamic contact form/break/re-form', 'A/B/C (P)', 'Pair interactions purely distance/radius-based each step; arbitrary topology rearrangement.'),
    ('R12', 'Normal damping (hard q<1 switch)', 'A/B/C (P)', 'c_n[-w_n]_+(-n) for q<1 ONLY, zero for q>=1; c_n=0.125; discontinuity at q=1 preserved.'),
    ('R13', 'Tangential friction (regularized)', 'A/B/C (P)', 'mu N_ij w_t/sqrt(|w_t|^2+eps^2) for q<1, N_ij = -K h^3 A\'(q)/s_ij, NOT Coulomb stick-slip.'),
    ('R14', 'Spin and off-center torques', 'A/B/C (P)', 'Shared contact point c_ij lever arm on f_d; zero free couple; fixed isotropic I; Law Q director torque extra.'),
    ('R15', 'Simultaneous multi-particle contact', 'A/B/C (P)', 'All pairs act simultaneously in coupled solve; no sequential pairwise impulse override bias.'),
    ('R16', 'Gravity, ground, walls, external objects', 'A/B/C (P)', 'mg, floor, corridor/partitions, custom point-surface q=d_center/r_i with zero affinity and wall d_z U.'),
    ('R17', 'Moving boundaries and external loads', 'A/B/C (P)', 'Sinusoidal compliant pad, rotating handle, probe planes, kicks, reactions & P_fixture work.'),
    ('R18', 'Linear and angular momentum accounting', 'A/B/C (P)', 'Isolated total L and orbital+spin L conserved (rel drift <= 1e-6); external impulses logged.'),
    ('R19', 'Energy, drive work and dissipation ledgers', 'A/B/C (P)', 'E identity residual <=1e-3, paid ledger P_paid/E_paid/U_bind running max, projection loss, D_c.'),
    ('R20', 'Adaptive time step and contact events', 'M (A/B/C)', 'Fixed .01 clock, k0=.01/32, k*omega_loc<=.2, k*lambda_loc<=.2, event split, <=16 bisections, 1.4h fault.'),
    ('R21', 'Two independent dynamics integrators', 'M (A/B/C)', 'One coupled implicit midpoint + one independent discrete energy gradient; serialized ICs only; no shared trajectories.'),
    ('R22', 'Batch evaluation of variable morphologies', 'P (B/C)', 'Many varying site counts/positions/fields repeatedly evaluated with fast reset/rebuild.'),
    ('R23', 'Connection to external optimizers/controllers', 'P (B/C)', 'Python/C API for u(t) per tick, observations, serialized IC/checkpoint-restore, external ML loop.'),
    ('R24', 'Parallel computing capability', 'P (B/C feasibility)', 'Multi-core CPU and/or GPU parallel across missions and/or within cloud at n_max~17570, s_*=672000.'),
    ('R25', 'Reproducibility of results', 'P (A/B/C)', 'Fixed seeds, deterministic or bounded-order arithmetic, exact IC serialization, version pinning.'),
    ('R26', 'Neighbor/cutoff acceleration correctness', 'P (A>2/B/C)', 'Neighbor list covers max dynamic cutoff (D <=2.713h, Q/F up to 4h) + skin, rebuild before motion, zero missed pairs.'),
    ('R27', 'Label, order and reflection invariance', 'M (numerical)', 'Point-ID permutation equivariance, randomized summation order neutrality, reflection symmetry.'),
    # Explicit decomposed sub-rows of frozen R08/R21 (labelled sub-rows, never counted separately as new requirements)
    ('R08Q', '[sub of R08] Law Q anisotropic r_i(n) + directors a_i', 'C', 'Quenched director vectors dot a_i = omega_i x a_i, anisotropic potential and (I-nn^T) d_n U/d term.'),
    ('R08F', '[sub of R08] Law F field psi and 4h exchange cutoff', 'C', 'On-site (psi-z)^2/2, pair exchange 0.5 h^3 [1-d/4h]_+^4 (psi_i-psi_j)^2, v_h psi_dot = -d_psi U, neighbor cutoff >=4h.'),
    ('R21a', '[sub of R21] Pure coupled implicit midpoint solver', 'M', 'True implicit midpoint residual x+ - x- = k v_bar (and v,omega,z midpoint equations), NOT midpoint-kinematics with DG forces.'),
    ('R21b', '[sub of R21] Pure discrete energy gradient solver', 'M', 'Discrete gradient U(a+) - U(a-) = overline{grad U}^T (a+ - a-) with matching angular/discrete work and z updates.'),
    ('R16mu', '[sub of R16] Scenery friction mu_world distinct from internal mu', 'B', 'Internal mu=0.65 vs world coefficient on scenery; world mu~U[.55,.95] in protocol.'),
]

# Columns: SelfDev + required 10 (with Isaac Sim and PhysX split into separate columns for item 4) + supplements
TOOLS_MAIN = ['SelfDev', 'LAMMPS', 'Chrono', 'MuJoCo', 'IsaacSim', 'PhysX']
TOOLS_REQ2 = ['SelfDev', 'SOFA', 'Taichi', 'Warp', 'Genesis', 'YADE', 'HOOMD']
TOOLS_EXT = ['Quadrants', 'JAX-MD', 'Newton', 'hoomd-rs', 'SICONOS', 'LIGGGHTS', 'MercuryDPM']
ALL_TOOLS = ['SelfDev', 'LAMMPS', 'Chrono', 'MuJoCo', 'IsaacSim', 'PhysX', 'SOFA', 'Taichi', 'Warp', 'Genesis', 'YADE', 'HOOMD', 'Quadrants', 'JAX-MD', 'Newton', 'hoomd-rs', 'SICONOS', 'LIGGGHTS', 'MercuryDPM']

# Default baseline per tool for non-overridden rows: use explicit full mapping for each tool for transparency
M = {t: {} for t in ALL_TOOLS}

# ---- SelfDev (physicsN.py + engineN.py; historical T006-T011 observations) ----
M['SelfDev'].update({
    'R01': 'A', 'R02': 'A', 'R03': 'B', 'R04': 'A', 'R05': 'A', 'R06': 'A', 'R07': 'A', 'R08': 'B',
    'R09': 'A', 'R10': 'A', 'R11': 'A', 'R12': 'A', 'R13': 'A', 'R14': 'A', 'R15': 'C', 'R16': 'C',
    'R17': 'D', 'R18': 'C', 'R19': 'C', 'R20': 'B', 'R21': 'D', 'R22': 'D', 'R23': 'B', 'R24': 'E',
    'R25': 'B', 'R26': 'C', 'R27': 'B', 'R08Q': 'U', 'R08F': 'U', 'R21a': 'D', 'R21b': 'B', 'R16mu': 'U',
})

# ---- LAMMPS ----
M['LAMMPS'].update({
    'R01': 'A', 'R02': 'A', 'R03': 'B', 'R04': 'B', 'R05': 'B', 'R06': 'B', 'R07': 'B', 'R08': 'B',
    'R09': 'B', 'R10': 'A', 'R11': 'A', 'R12': 'B', 'R13': 'B', 'R14': 'B', 'R15': 'B', 'R16': 'B',
    'R17': 'C', 'R18': 'C', 'R19': 'C', 'R20': 'C', 'R21': 'C', 'R22': 'B', 'R23': 'B', 'R24': 'B',
    'R25': 'B', 'R26': 'B', 'R27': 'B', 'R08Q': 'C', 'R08F': 'C', 'R21a': 'C', 'R21b': 'C', 'R16mu': 'B',
})

# ---- Project Chrono ----
M['Chrono'].update({
    'R01': 'A', 'R02': 'A', 'R03': 'B', 'R04': 'B', 'R05': 'C', 'R06': 'C', 'R07': 'B', 'R08': 'C',
    'R09': 'B', 'R10': 'A', 'R11': 'A', 'R12': 'B', 'R13': 'B', 'R14': 'B', 'R15': 'B', 'R16': 'B',
    'R17': 'B', 'R18': 'C', 'R19': 'C', 'R20': 'B', 'R21': 'C', 'R22': 'C', 'R23': 'C', 'R24': 'C',
    'R25': 'B', 'R26': 'C', 'R27': 'B', 'R08Q': 'C', 'R08F': 'C', 'R21a': 'C', 'R21b': 'C', 'R16mu': 'B',
})

# ---- MuJoCo ----
M['MuJoCo'].update({
    'R01': 'A', 'R02': 'A', 'R03': 'B', 'R04': 'B', 'R05': 'B', 'R06': 'B', 'R07': 'A', 'R08': 'B',
    'R09': 'A', 'R10': 'A', 'R11': 'B', 'R12': 'B', 'R13': 'B', 'R14': 'B', 'R15': 'B', 'R16': 'B',
    'R17': 'B', 'R18': 'C', 'R19': 'C', 'R20': 'C', 'R21': 'C', 'R22': 'A', 'R23': 'A', 'R24': 'B',
    'R25': 'A', 'R26': 'B', 'R27': 'B', 'R08Q': 'C', 'R08F': 'C', 'R21a': 'C', 'R21b': 'C', 'R16mu': 'B',
})

# ---- Isaac Sim (application only) ----
M['IsaacSim'].update({r[0]: 'E' for r in REQS})
M['IsaacSim'].update({'R01': 'E', 'R03': 'E', 'R25': 'U'})
# Rationale: all E due to hard local hardware E (RTX 4080 16GB VRAM, RT cores required; Intel Arc 130T lacks both) -- matrix grades local applicability for lab use.

# ---- PhysX SDK (C++ engine, distinct from Isaac Sim) ----
M['PhysX'].update({
    'R01': 'A', 'R02': 'A', 'R03': 'B', 'R04': 'C', 'R05': 'C', 'R06': 'C', 'R07': 'B', 'R08': 'C',
    'R09': 'B', 'R10': 'A', 'R11': 'B', 'R12': 'C', 'R13': 'C', 'R14': 'C', 'R15': 'C', 'R16': 'B',
    'R17': 'B', 'R18': 'C', 'R19': 'D', 'R20': 'D', 'R21': 'D', 'R22': 'C', 'R23': 'C', 'R24': 'C',
    'R25': 'B', 'R26': 'B', 'R27': 'B', 'R08Q': 'C', 'R08F': 'C', 'R21a': 'D', 'R21b': 'D', 'R16mu': 'C',
})

# ---- SOFA ----
M['SOFA'].update({
    'R01': 'A', 'R02': 'A', 'R03': 'B', 'R04': 'B', 'R05': 'B', 'R06': 'B', 'R07': 'A', 'R08': 'C',
    'R09': 'B', 'R10': 'A', 'R11': 'B', 'R12': 'B', 'R13': 'B', 'R14': 'C', 'R15': 'B', 'R16': 'B',
    'R17': 'B', 'R18': 'C', 'R19': 'C', 'R20': 'B', 'R21': 'C', 'R22': 'C', 'R23': 'B', 'R24': 'B',
    'R25': 'B', 'R26': 'B', 'R27': 'B', 'R08Q': 'C', 'R08F': 'C', 'R21a': 'C', 'R21b': 'C', 'R16mu': 'B',
})

# ---- Taichi (pure programmable JIT compiler) ----
M['Taichi'].update({
    'R01': 'A', 'R02': 'A', 'R03': 'A', 'R04': 'C', 'R05': 'C', 'R06': 'C', 'R07': 'C', 'R08': 'C',
    'R09': 'A', 'R10': 'A', 'R11': 'A', 'R12': 'C', 'R13': 'C', 'R14': 'C', 'R15': 'B', 'R16': 'C',
    'R17': 'D', 'R18': 'B', 'R19': 'B', 'R20': 'C', 'R21': 'C', 'R22': 'B', 'R23': 'B', 'R24': 'B',
    'R25': 'B', 'R26': 'C', 'R27': 'C', 'R08Q': 'C', 'R08F': 'C', 'R21a': 'C', 'R21b': 'C', 'R16mu': 'C',
})

# ---- Warp ----
M['Warp'].update({
    'R01': 'A', 'R02': 'A', 'R03': 'A', 'R04': 'C', 'R05': 'C', 'R06': 'C', 'R07': 'C', 'R08': 'C',
    'R09': 'A', 'R10': 'A', 'R11': 'A', 'R12': 'C', 'R13': 'C', 'R14': 'C', 'R15': 'B', 'R16': 'C',
    'R17': 'D', 'R18': 'B', 'R19': 'B', 'R20': 'C', 'R21': 'C', 'R22': 'B', 'R23': 'B', 'R24': 'E',
    'R25': 'B', 'R26': 'B', 'R27': 'C', 'R08Q': 'C', 'R08F': 'C', 'R21a': 'C', 'R21b': 'C', 'R16mu': 'C',
})

# ---- Genesis ----
M['Genesis'].update({
    'R01': 'A', 'R02': 'B', 'R03': 'B', 'R04': 'D', 'R05': 'D', 'R06': 'C', 'R07': 'C', 'R08': 'D',
    'R09': 'B', 'R10': 'B', 'R11': 'C', 'R12': 'D', 'R13': 'D', 'R14': 'D', 'R15': 'C', 'R16': 'B',
    'R17': 'B', 'R18': 'C', 'R19': 'D', 'R20': 'D', 'R21': 'D', 'R22': 'B', 'R23': 'B', 'R24': 'C',
    'R25': 'B', 'R26': 'C', 'R27': 'B', 'R08Q': 'D', 'R08F': 'D', 'R21a': 'D', 'R21b': 'D', 'R16mu': 'C',
})

# ---- YADE ----
M['YADE'].update({
    'R01': 'A', 'R02': 'A', 'R03': 'B', 'R04': 'C', 'R05': 'C', 'R06': 'B', 'R07': 'B', 'R08': 'C',
    'R09': 'A', 'R10': 'A', 'R11': 'C', 'R12': 'C', 'R13': 'C', 'R14': 'B', 'R15': 'B', 'R16': 'B',
    'R17': 'C', 'R18': 'C', 'R19': 'C', 'R20': 'C', 'R21': 'C', 'R22': 'C', 'R23': 'B', 'R24': 'E',
    'R25': 'B', 'R26': 'C', 'R27': 'B', 'R08Q': 'C', 'R08F': 'C', 'R21a': 'C', 'R21b': 'C', 'R16mu': 'C',
})

# ---- HOOMD-blue ----
M['HOOMD'].update({
    'R01': 'A', 'R02': 'A', 'R03': 'A', 'R04': 'B', 'R05': 'B', 'R06': 'A', 'R07': 'A', 'R08': 'B',
    'R09': 'B', 'R10': 'A', 'R11': 'B', 'R12': 'B', 'R13': 'B', 'R14': 'B', 'R15': 'B', 'R16': 'B',
    'R17': 'C', 'R18': 'C', 'R19': 'C', 'R20': 'D', 'R21': 'D', 'R22': 'C', 'R23': 'B', 'R24': 'E',
    'R25': 'B', 'R26': 'B', 'R27': 'B', 'R08Q': 'B', 'R08F': 'C', 'R21a': 'D', 'R21b': 'D', 'R16mu': 'C',
})

# ---- Quadrants (programmable Taichi fork, cp314 wheel, CPU + Vulkan candidate) ----
M['Quadrants'] = dict(M['Taichi'])
M['Quadrants'].update({'R24': 'B'})  # native multithread CPU + Vulkan candidate (U until tested -> local potential B, run flag NOT TESTED)
M['Quadrants']['R24'] = 'B'

# ---- JAX-MD / JAX ----
M['JAX-MD'].update({
    'R01': 'A', 'R02': 'A', 'R03': 'A', 'R04': 'B', 'R05': 'B', 'R06': 'B', 'R07': 'C', 'R08': 'B',
    'R09': 'A', 'R10': 'A', 'R11': 'A', 'R12': 'C', 'R13': 'C', 'R14': 'C', 'R15': 'B', 'R16': 'C',
    'R17': 'C', 'R18': 'B', 'R19': 'B', 'R20': 'C', 'R21': 'C', 'R22': 'A', 'R23': 'A', 'R24': 'C',
    'R25': 'B', 'R26': 'B', 'R27': 'B', 'R08Q': 'C', 'R08F': 'C', 'R21a': 'C', 'R21b': 'B', 'R16mu': 'C',
})

# ---- Newton (on local non-CUDA machine -> CPU MuJoCo C core only; GPU E) ----
M['Newton'].update(M['Genesis'])
M['Newton'].update({
    'R04': 'D', 'R05': 'D', 'R06': 'C', 'R07': 'B', 'R08': 'D', 'R09': 'B', 'R10': 'B', 'R12': 'D',
    'R13': 'D', 'R14': 'D', 'R19': 'D', 'R20': 'D', 'R21': 'D', 'R22': 'B', 'R23': 'A', 'R24': 'E',
})

# ---- hoomd-rs (Rust custom MD; source-level detail partial, Rust toolchain absent) ----
M['hoomd-rs'].update({
    'R01': 'A', 'R02': 'B', 'R03': 'B', 'R04': 'B', 'R05': 'B', 'R06': 'B', 'R07': 'B', 'R08': 'C',
    'R09': 'B', 'R10': 'A', 'R11': 'B', 'R12': 'B', 'R13': 'B', 'R14': 'B', 'R15': 'U', 'R16': 'B',
    'R17': 'C', 'R18': 'C', 'R19': 'C', 'R20': 'C', 'R21': 'C', 'R22': 'C', 'R23': 'B', 'R24': 'C',
    'R25': 'B', 'R26': 'B', 'R27': 'B', 'R08Q': 'C', 'R08F': 'C', 'R21a': 'C', 'R21b': 'C', 'R16mu': 'U',
})

# ---- SICONOS (nonsmooth LCP/NSL framework; install Docker/CMake C++) ----
M['SICONOS'].update({
    'R01': 'A', 'R02': 'B', 'R03': 'B', 'R04': 'C', 'R05': 'C', 'R06': 'C', 'R07': 'B', 'R08': 'C',
    'R09': 'B', 'R10': 'A', 'R11': 'B', 'R12': 'D', 'R13': 'E', 'R14': 'B', 'R15': 'A', 'R16': 'B',
    'R17': 'C', 'R18': 'C', 'R19': 'C', 'R20': 'C', 'R21': 'D', 'R22': 'C', 'R23': 'B', 'R24': 'U',
    'R25': 'B', 'R26': 'U', 'R27': 'U', 'R08Q': 'C', 'R08F': 'C', 'R21a': 'D', 'R21b': 'C', 'R16mu': 'B',
})

# ---- LIGGGHTS (LAMMPS fork, GPL; API details U where not verified on fork) ----
for k, *_ in REQS:
    M['LIGGGHTS'][k] = 'U'
M['LIGGGHTS'].update({'R01': 'A', 'R02': 'A', 'R09': 'B', 'R10': 'A', 'R22': 'C', 'R24': 'C'})

# ---- MercuryDPM (official source not archived; detailed APIs U per rule) ----
for k, *_ in REQS:
    M['MercuryDPM'][k] = 'U'
M['MercuryDPM'].update({'R01': 'A', 'R02': 'B', 'R10': 'B', 'R11': 'B', 'R16': 'B'})

# Run-verification status per cell (separate dimension, never folded into A-E/U letter)
RUN_STATUS = {}
for t in ALL_TOOLS:
    RUN_STATUS[t] = {}
    for k, *_ in REQS:
        if t == 'SelfDev':
            if k in ('R04', 'R05', 'R06', 'R07', 'R09', 'R10', 'R12', 'R13', 'R14', 'R18', 'R19'):
                RUN_STATUS[t][k] = 'PARTIAL_OBSERVED_HISTORICAL (T001-T011 N<=4 Scope A subset only; failed kink cases also observed; NOT formal L1156 two-solver pass)'
            elif k in ('R01', 'R02', 'R15', 'R16', 'R20', 'R23', 'R25'):
                RUN_STATUS[t][k] = 'PARTIAL_OBSERVED_HISTORICAL (limited T004-T011 cases; R21/R24 full-scale untested)'
            else:
                RUN_STATUS[t][k] = 'NOT TESTED (full requirement never verified end-to-end)'
        else:
            RUN_STATUS[t][k] = 'NOT TESTED'

# Per-tool grouped rationales keyed by code category so every non-obvious grade has a concrete explanation
RATIONALES = {
    'SelfDev': {
        'A': 'Directly coded and exercised for small-N cases (R01/R02 input points, R04-R07 pair law and fixed I, R09-R14 drive/contact/friction/spin formulas, R10 no bonds). Evidence: T001-T011 code and handoffs (read-only).',
        'B': 'Implemented in current code but with engineering caveats or limited validation (R03 coefficients supported in material.py/substrates.py; R08 internal flow in scheme; R20 custom engineN step controller not identical to L1196 all details; R23 Python driving; R25 seeds/hash sealing; R27 audits partially run in T008/T010).',
        'C': 'Partial custom support requiring substantial completion: R15 simultaneous coupled solve exists for N<=4 but nonunique-impact order audits incomplete; R16 basic plane/floor wall in engineN but not full corridor world/z-gradient wall proof; R18/R19 ledgers computed but tolerance passes fail on hard kink cases; R26 NO neighbor list (all-pairs O(N^2) always complete at tiny N, unsuitable at scale).',
        'D': 'Missing / must be replaced or built new: R21 and R21a (physicsN.py is ONE hybrid midpoint-DG solver, not separate pure implicit midpoint + pure DG pair per L1156), R17 full moving-fixture world not implemented, R22 large variable-morphology batch engine missing.',
        'E': 'Proven scalability incompatibility on current architecture: R24 all-pairs O(N^2) + dense finite-difference Newton over 7N unknowns (O(N^3) force evals per Jacobian build) + pure Python loops cannot reach tier N=8 (~17,570 sites) x 672,000 steps (compute budget physically infeasible without complete rewrite of core loops/linear algebra).',
        'U': 'Law Q/F director/field couplings in current N-solver and world scenery mu or R17 detail not verified end-to-end in our Phase 1 audit -> U.',
    },
    'LAMMPS': {
        'A': 'Native DEM/MD structure already provides it directly: arbitrary input point positions (R01/R02), no permanent bonds required in non-molecular atom_style (R10), pure geometric neighbor-pair interactions with dynamic pair contact changes via neighbor list (R11).',
        'B': 'Official C++ Pair/Fix plugin hooks (or documented parameters) support with moderate custom C++ code: custom U/forces in Pair subclass (R04/R05) — note pair_python is inadequate (rsq-only, L170-172); radius-driven q computed from z in Pair (R06); fixed inertia enforced by custom Fix integrator (R07) because stock fix nve/sphere uses current radius^2 (fix_nve_sphere.cpp L132); internal z in custom Fix with comm_forward ghost pack/unpack (R08, fix.h L115/L213-214); scalar u broadcast (R09); exact damping/friction/torques in custom Pair+Fix (R12-R14, R16mu); wall contacts via custom wall/pair fix with partial_z (R16); native spatial neighbor list with Verlet skin & Pair::comm_forward (R26); Python lammps driver for batch/optimizer (R22/R23); multi-core CPU/domain decomposition (R24); custom integration via Fix subclass (R20 base loop).',
        'C': 'Substantial custom development even though reusing LAMMPS core neighbor list/box/state arrays: fixed z- or director-coupled anisotropic pair potentials Q/F (R08Q/R08F) with custom cutoff; L1199/L1196 exact adaptive bisection & event splitting (R20) since fix dt/reset uses different criteria; two independent midpoint and DG solvers with isolated serialized ICs (R21/R21a/R21b); simultaneous non-sequential coupled multi-contact Newton solve (R15 noted B for force simultaneity, non-Newton explicit integrator is sequential-free — here C reserved for exact implicit coupling); complex movable articulated fixtures/reaction work ledgers (R17); exact momentum/paid energy ledgers (R18/R19); summation-order invariance control in parallel pair loop (R27).',
        'D': 'Not required to replace LAMMPS core modules wholesale IF custom Pair+Fix plugin path works; lowest grades are C.',
        'E': 'None for native Windows CPU plugin architecture itself (subject to runtime verification of PLUGIN package and MSVC ABI compatibility, which are NOT TESTED yet).',
        'U': 'Prebuilt wheel runtime flags (PLUGIN package enabled, OpenMP/MPI/integer-size ABI settings) not yet verified on running liblammps.dll -> tracked in Phase 4 preflight checks (run status NOT TESTED).',
    },
    'Chrono': {
        'A': 'Native rigid scene/input positions, no-bond point bodies, dynamic body state management.',
        'B': 'Documented C++ extension classes: ChBody SetMass/SetInertia independent of sphere radius (R07, ChBody.h L204/L217); SetTimestepper custom ChTimestepper subclass Advance(dt) (R20 mechanism, ChSystem.h L100, ChTimestepper.h L64); custom forces+torques via ChLoad/ChLoader or SMC hook within overlap (R04/R12/R13/R14); R16/R17 scene walls/joints/moving fixtures native with custom wall force care for partial_z.',
        'C': 'Custom pair overlap problem & custom load loop: SMC ChContactForceTorqueSMC is only called with delta>0 overlap (ChSystemSMC.h L131) so cohesive B(q) for 1<q<1.2 must run through separate ChLoad/custom broadphase pairs (R05/R11 overlap split or R26 custom neighbor search) and avoid double-counting native SMC contacts (disable native sphere contacts -> R11 C not B? Here R11 A assumes custom load loop; justification: native collision AABB pair enumeration exists but cohesive range beyond contact needs custom ChLoad loop). Internal z + director psi states + paid ledgers + two independent integrators (R08/R08Q/R08F/R18/R19/R21a/b) custom-developed.',
        'D': 'Lowest grade is C (no built-in module actively prevents external custom ChLoad + custom ChTimestepper combination, though MuJoCo/Chrono native SMC contacts must be excluded for material pairs).',
        'E': 'No architectural E for C++ extension; local PyChrono installation is heavy/blocked (conda 403, PyPI names unrelated, release assets empty) -> reflected in local install cost and Phase 4 elimination, not physics API letter.',
        'U': 'SWIG director support for overriding pure virtual ChTimestepper::Advance directly from Python not verified (C++ subclass is B/C; Python subclass override U).',
    },
    'MuJoCo': {
        'A': 'Native strengths: decoupled body inertial mass/diaginertia from geom size (R07 native A — set once, never recomputed), single scalar u external control (R09), free-joint sphere bodies with arbitrary 3D positions and no bonds (R01/R02/R10), fast reset/serialize state via mj_getState/mj_setState (R25), native mj_batch thread pool / parallel worker instances (R22 A for fixed max-model reset & process batches), Python API first-class (R23).',
        'B': 'Official plugin/callback/stepping hooks: passive plugin compute (engine_passive.c L1176) or mjcb_passive / mj_xfrc_applied or plugin advance overwrite (extension.rst L219-220) for pair forces, damping, friction and torques via explicit moment calculations (R04-R06, R11-R14); custom projected z ODE in actuator plugin state `act` advanced in `advance` callback (R08); dynamic pair cutoff via custom neighbor search using positions or proxy broadphase with enlarged geom skin (R26); custom wall force with partial_z + reactions via mj_applyFT on fixture bodies (R16/R17/R16mu).',
        'C': 'Must write our own integrator & solver layer on top of MuJoCo rather than relying on mj_step physics: R20 exact L1196 block-row-sum bisection + event splitting (built-in integrators only Euler/RK4/implicit/implicitfast/discrete, mjtype.h L190-194 -> external custom step loop required); R21/R21a/R21b two genuinely independent midpoint and discrete-gradient solvers (custom code using MuJoCo only for state storage/quaternion utilities/kinematics/scene queries); R18/R19 exact paper energy/paid/projection ledgers not computed by MuJoCo\'s built-in energy model; R15/R27 coupled simultaneous force sum and summation-order control. Must disable native geom contacts between material points to avoid default contact solver interference (R04 B assumes material-material native contacts disabled).',
        'D': 'No D needed if using external custom integrator loop or plugin advance hook (officially supported external stepping via mj_forward/mj_setState). If user insisted on keeping mj_step native stepping while demanding implicit midpoint/DG (R20/R21), it would be D/E — that configuration is excluded and explicitly noted as non-native.',
        'E': 'None on local CPU architecture (CPU-only on local Intel iGPU; GPU MJX/MuJoCo-Warp paths not supported on non-CUDA GPU — reflected in R24 capped at B via native CPU thread pool / batch, not A GPU).',
        'U': 'Headless offscreen 96x96 depth rendering on Intel Arc via glfw/pyopengl and exact runtime state signature flags for act plugin state not yet tested (NOT TESTED).',
    },
    'IsaacSim': {
        'E': 'All physics/environment rows E for THIS audit on THIS local machine: official Isaac Sim docs latest (6.3) require GeForce RTX 4080 GPU with 16GB VRAM and RT cores mandatory (installation requirements L556/L560/L580), 32GB RAM min (L548); local machine has Intel Arc 130T iGPU (no RT cores, no CUDA) and ~9.9 GiB free RAM under T011. Even though many custom PhysX hooks exist inside Isaac Sim on supported NVIDIA hardware, local experimental validation and mission rendering cannot run here. Theoretical off-machine hook grades are NOT given credit here — PhysX SDK C++ capability is assessed separately in the PhysX column.',
        'U': 'R25 reproducibility API theoretical determinism on unsupported hardware not assessed (U).',
    },
    'PhysX': {
        'A': 'Native arbitrary point positions/bodies, no permanent bonds, non-connected rigid bodies.',
        'B': 'PhysX rigid API hooks: separate setMass and setMassSpaceInertiaTensor decouple fixed inertia from geometry (R07, PxRigidBody.h L238-239); PxShape::setGeometry changes sphere radius (with resting-continuity warning at PxShape.h L127 — R06 graded C/B: we put C to reflect avoiding native contact interference); addForce/addTorque(eFORCE) external force/torque application (R09/R16/R17 basic); PxScene::overlap queries for broadphase neighbor search (R26 B if native pair list managed externally); kinematic target moving boundaries (R17 B).',
        'C': 'External custom pair loop needed because contact modification only affects existing contact patches (PxContactModifyCallback.h L433) and native solver impulses conflict with exact paper law: R04-R06 custom pair loop via overlap/custom broadphase, R08 custom z flow, R12-R14 custom regularized damping/friction and explicit lever torques, R15/R16 custom wall contacts with partial_z, R18 momentum audit, R22/C scene rebuild cost per varying morphology, R23 C++ host program + pybind11 bridge required for Python optimizer.',
        'D': 'PhysX simulate() internal solver/integrator and TGS impulse pipeline must be bypassed (not integrated with) to achieve exact R19 energy identity and R20/R21 formal step controllers: R19 D, R20 D, R21/R21a/R21b D — when bypassing simulate(), PhysX reduces to collision/query/scene geometry library rather than dynamics engine.',
        'E': 'Local GPU features (PBD particle / GPU pipeline) E on Intel Arc iGPU (CUDA-specific).',
        'U': 'No official standalone PhysX CPython package on PyPI verified -> local Python bindings require building C++ extension or linking Isaac Sim (blocked).',
    },
    'SOFA': {
        'A': 'Arbitrary point positions, no bonds, SphereCollisionModel d_radius per-sphere vector independent of UniformMass mass (R07 A, SphereCollisionModel.h L165, UniformMass.h).',
        'B': 'Custom C++ ForceField components (ForceField.h L77/L88 addForce; PairInteractionForceField.h L40), custom BaseIntegrationScheme::integrate (BaseIntegrationScheme.h L60) and SofaPython3 scene controllers: pair potential/force/damping/friction (R04-R06, R12/R13), radius from state (R06), broadcast u (R09), custom wall force + partial_z (R16), BaseIntegrationScheme custom loop (R20 B for custom scheme interface), Python 3.12 bindings (R23).',
        'C': 'Substantial custom C++ component engineering for non-standard state and coupled mechanics: spin omega + off-center torque lever handling (R14 C — SOFA MechanicalObject for points is 3D translational; spin needs Rigid3 or custom angular state vector rather than built-in point-mass 3D state), internal z ODE state outside MechanicalObject position slots (R08 C), simultaneous implicit coupling across pairs and projection ledger (R15/R18/R19/R21 C), varying-morphology scene graph creation cost (R22 C), non-overlap interaction persistence (R11 B — collision pairs/own forcefield pair search).',
        'D': 'Not needed at D for custom ForceField + custom IntegrationScheme plugin path.',
        'E': 'No native Windows E (official Win64 zip 219MB verified); local GPU (CUDA-based SOFA CUDA plugins) not usable on Intel Arc (not graded E in physics rows because CPU plugins are viable).',
        'U': 'Python-only ForceField availability/performance inside prebuilt Win64 SofaPython3 plugin not verified -> custom path costed in C++/pybind11 (or Python3.12 SofaPython3 after install test).',
    },
    'Taichi': {
        'A': 'Pure array/programming expressiveness: user arrays hold arbitrary positions, coefficients, u scalar and r_i state — trivial input freedom (R01-R03, R09-R11 no bonds so contacts purely positional in user loops).',
        'B': 'Parallel execution / reductions infrastructure provides real speed for explicit loops and sums once user writes kernels: R15 force-sum over all pairs in parallel kernels (two-pass reduction avoids race), R18/R19 parallel reductions over user-computed energy/work/dissipation terms (formulas still user code -> graded B for accounting mechanism rather than A because ledger formulas themselves custom), R22 vectorized candidate batch kernels, R23 Python driver, R24 CPU parallel threads / potential GPU, R25 deterministic summation ordering requires explicit tree/pairwise reduction layout (B/C).',
        'C': 'ALL physical equations, contact search and integrators are user-written code; Taichi provides only compiled loops/fields and no pair/contact/ODE solver core: R04-R08, R12-R14, R16, R20-R21 (custom Newton linear solver needed for implicit midpoint; kink discontinuity unchanged), R26 neighbor list grid code written by user, R27 parallel atomic/sum order control.',
        'D': 'R17 D — complex articulated/moving scene fixture constraints (revolute handle, compliant pad with reactions) have no multibody constraint engine in Taichi; must be built from scratch or coupled externally.',
        'E': 'No local architecture E for Taichi CPU (taichi 1.7.4 cp314 wheel missing is an install/version issue — B on Python 3.12, not E on physics).',
        'U': 'Local Intel Arc Vulkan backend execution speed/correctness not tested (U for GPU benefit; CPU parallel B expected, NOT TESTED).',
    },
    'Warp': {
        'A': 'User arrays and kernel parameters for positions, material coefficients, scalar u, no bonds (R01-R03, R09-R11).',
        'B': 'Reusable native kernel spatial structures: Warp `hashgrid`/`spatial.h`/`mesh` BVH provides genuine spatial neighbor search and raycast/BVH primitives (R26 B, scene ray queries for R16 C/B), parallel reductions user-written for momentum/energy ledgers (R18/R19 B).',
        'C': 'All pair force/damping/friction/torque/internal z ODE/integrator math written by user (R04-R08, R12-R14, R15, R20-R21) with no built-in contact/ODE model.',
        'D': 'R17 D articulated fixture solver absent (custom only).',
        'E': 'R24 E on local hardware: official runtime.rst L48 explicitly states CPU kernels execute IN SERIAL, and GPU requires NVIDIA CUDA Turing+ GPU (compatibility.rst L63-64) which local Intel Arc iGPU cannot provide -> no parallel compute benefit achievable on local hardware.',
        'U': 'None needed beyond local run tests NOT TESTED.',
    },
    'Genesis': {
        'A': 'Scene positions/morphology inputs unbounded by fixed robot shape (R01), scalar u drivable externally (R09 partial).',
        'B': 'High-level scene/camera/world fixtures/mesh collision setup (R16 B for scene objects), Python API for optimizer/batch envs on supported GPU (R22/R23 B, local CPU fallback reduces value), fixed inertia in underlying MuJoCo Rigid body setup possible (R07 C — via underlying MuJoCo model).',
        'C': 'Reach-through or state-manipulation custom work needed: radius updates / dynamic pair topology on rigid or PBD entities not native particle-shell abstraction (R06/R11/R26 C), custom wall partial_z or energy/momentum audit outside default solver (R17/R18/R25/R27 B/C).',
        'D': 'Core solver mismatch (E for ForceField route on R04): `ForceField` is PBD-only acceleration field (pbd_solver.py L424, L576-590) and applies to PBD solver not RigidSolver/MPM/SPH; `RigidSolver` uses MuJoCo default contacts; PBD is position projection not Newton ODE force integration. Exact pair law/damping/friction/torques/projected z flow (R04/R05/R12/R13/R14/R08Q/R08F) would require replacing Genesis\'s solver step or reaching underneath Genesis into MuJoCo and overriding its stepping — effectively rewriting solver core (`D`), and `ForceField` on R14 torque also E/D (acceleration-only -> graded D in matrix as replace/bypass hook needed). R08/R08/R20/R21/D custom integrator replacement, R19 D custom ledgers because native solver energy model differs fundamentally.',
        'E': 'Local GPU acceleration via `gs.gpu` = E (backend candidates [cuda, amdgpu, metal, cpu] in `__init__.py` L142 omit Vulkan -> Intel Arc iGPU falls back to CPU; not graded in physics R rows to keep column physics-focused, but noted in R24: graded C for CPU parallel since underlying Quadrants CPU/MuJoCo CPU can still run multi-threaded/multi-process).',
        'U': 'Ragged-N native parallel morphology batching support not verified (R22 graded B for fixed-pool env batching with caveats).',
    },
    'YADE': {
        'A': 'Input positions, independent State.mass/inertia (R07 B — engine scripts can leave State.mass/inertia untouched), u via PyRunner/script globals (R09), no permanent bonds by default (R10).',
        'B': 'Custom `Law2` contact functors and ForceContainer addForce/addTorque (ForceContainer.hpp L101/L103), State mass/inertia independent fields (State.hpp L57/L60): fixed inertia at state level (R07 B), torques at off-center contact point (R14 B via contact-point force application), user stepper engine replacement (B/C), Python scene control (R23), wall geometries + custom wall law (R16).',
        'C': 'Non-overlap cohesive interactions and custom laws: default `Ig2` geometry/InteractionLoop deletes non-overlapping pair interactions -> cohesive B(q) for 1<q<1.2 requires custom `Ig2` geometry persistence / enlarged interaction range or custom pair force engine (R05/R11/R26 C), custom damping/friction laws replacing FrictPhys history (R12/R13 C), custom z state flow + partial_z walls + ledgers + two integrators (R08/R18/R19/R20/R21 C), per-scene process pool batching (R22 C).',
        'D': 'Not needed at D for C++ plugin engines, though significant custom modules required.',
        'E': 'R24 E for local native capability: official installation docs L79-80 state non-Ubuntu/Debian OS requires Linux emulation via Docker/VM images (no native Windows support). Docker/VM/WSL stack is external emulation, not native parallel compute on host Python.',
        'U': 'Exact collider behavior for dynamic Sphere.radius updates and mass reset hooks not tested on running YADE (NOT TESTED).',
    },
    'HOOMD': {
        'A': 'ParticleData arrays cleanly decouple diameter, mass and moment of inertia (ParticleData.h L965/L968/L214): dynamic radius while fixed mass/inertia native (R06/R07 A — set diameter from z, never touch mass/moment_inertia), arbitrary positions and per-particle b/chi/eta custom arrays (R01-R03, R10).',
        'B': 'Official `hoomd.md.force.Custom(aniso=True)` force+torque array hook (force.py L309/L329, CustomForceCompute.cc L36-44) and custom `Updater`/`Action` provide clean access for custom pair forces, damping, friction, explicit torques (R04-R05/R11-R15), projected z flow and diameter updates (R08/R06), NVE integrator use (velocity-Verlet with custom forces — exact linear-in-force EOM), built-in neighbor list with explicit r_cut/r_buff (R26 B), Python driver and NumPy arrays (R09/R23 B, R25 B).',
        'C': 'State-coupled multi-field laws (R08Q anisotropic directors and R08F 4h field exchange) and custom ledgers/walls/fixtures (R18/R19/R16mu C), batch multi-process orchestration (R22 C).',
        'D': 'Formal manuscript R20 adaptive step/event controller and R21 two independent midpoint/DG solvers: stock HOOMD IntegratorTwoStep NVE or Langevin pipeline must be replaced/bypassed with custom global Newton/DG loop for formal R20/R21 -> D. Local Windows native execution also D/E (graded R24 E for local parallel GPU/compute benefit because native Windows binary nonexistent).',
        'E': 'R24 E locally: official binaries only linux-64/osx-64/osx-arm64 (installation.html L507-508), not on PyPI, GPU requires CUDA -> no native Windows compute benefit without WSL/VM emulation. R20/R21 native plugin path D (must replace Integrator core).',
        'U': 'Exact Python neighbor pair index access API on Custom force object not line-verified (use explicit md.nlist neighbor list object in code to remove U).',
    },
}

# Supplements rationales (concise but specific)
EXTRA_RATIONALES = {
    'Quadrants': 'Taichi-fork compiler (1.6.0): clean cp314-win_amd64 wheel and maintenance, CPU LLVM parallel JIT and possible Vulkan iGPU backend (U until tested). Codes match Taichi physics logic: user writes all equations (C on pair laws/integrators), engine supplies parallel array/kernel execution (B/A on user loops, reductions, batch outer dimension). No environment multibody solver (R17 D). All run status NOT TESTED.',
    'JAX-MD': 'Differentiable MD library on JAX (0.2.29 + jaxlib 0.12.2 with cp314 Windows CPU wheels): supplies real neighbor-list builder `partition.neighbor_list` with `did_buffer_overflow` flag (R26 B — cutoff/buffer sizing and overflow checks still custom), JAX autodiff `quantity.force` for conservative potential gradients (R04 B — great cross-check of analytic derivatives, but non-conservative friction/damping/projection must be custom -> R12/R13/R14 C), JAX `jit`/`vmap` for multi-morphology vectorized batches (R22 A/R23 A — strong functional programming batch model), scalar `u` trivial (R09 A). R24 graded C because JAX CPU parallel execution on local machine (no CUDA GPU for JAX) is limited compared to native C++ OpenMP / specialized kernels and JIT recompiles on shape changes; x64 mode mandatory for precision. Integrators in `jax_md.simulate` are MD Euler/velocity-Verlet-like reference methods, not formal implicit midpoint/DG -> R20 C/R21 C. All NOT TESTED.',
    'Newton': 'Newton solver umbrella on Warp: on local non-CUDA machine only MuJoCo C CPU path is usable (GPU solvers CUDA-only -> R24 E). Default solvers (MuJoCo, XPBD, VBD, Kamino) do not implement paper material law or discrete-gradient `z` normal-cone flow -> physics columns D (replace/bypass Newton solver) with custom outer code over MuJoCo C. Adds wrapper overhead without adding GPU capability on this hardware. All NOT TESTED.',
    'hoomd-rs': 'Rust MD engine (BSD-3) with documented custom per-particle attributes and custom interactions, recommended by HOOMD docs; lacks GPU and weaker multicore scaling per README tradeoffs. Local cargo/rustc NOT installed (install friction). Fine-grained C++-level API rows not line-verified here -> several U (R15/R16mu). All NOT TESTED.',
    'SICONOS': 'Nonsmooth LCP/variational-inequality platform. R13 E for smooth regularized friction via native friction-cone complementarity solvers: native solver solves set-valued Coulomb friction cone LCP — replacing that with our smooth viscous-regularized `w_t/sqrt(|w_t|^2+eps^2)` means NOT using the core friction solver (D/E). Hard nonsmooth impact solvers also conflict with smooth damping switch semantics (R12 D). Strong native multi-body simultaneous contact complementarity (R15 A for LCP simultaneous solve, though of a different contact model). Docker/CMake C++ build, not on PyPI. All NOT TESTED.',
    'LIGGGHTS': 'LAMMPS fork (GPL-2.0), industrial granular DEM focus, commercial successor Aspherix noted in official repo description. Because fork-specific headers/API were not archived and verified separately, physics plugin rows conservatively U rather than assuming identical LAMMPS version/hooks; basic DEM input/bond-free/broadcast properties A/B. All NOT TESTED.',
    'MercuryDPM': 'Granular DEM code with verified OpenAlex papers (clumps DOI 10.1016/j.cpc.2023.109034, recent advances 10.1007/s11786-023-00562-x, capillary SoftwareX 10.1016/j.softx.2024.101987), but official primary source repo/docs not archived (GitLab path 404, GitHub only small forks). Per strict evidence rules, unverified extension APIs are graded U instead of guessing B/C. Only generic DEM input positions, non-bonded nature and basic wall setup marked A/B from category/papers. All NOT TESTED.',
}

# Sanity checks: all tools have every row
for t in ALL_TOOLS:
    missing = [r[0] for r in REQS if r[0] not in M[t]]
    assert not missing, (t, missing)

VALID = set('ABCDE U'.replace(' ', ''))
for t in ALL_TOOLS:
    for r in M[t].values():
        assert r in VALID, (t, r)

# CSV long format + wide format
rows_long = []
for rid, name, mand_scope, meaning in REQS:
    for t in ALL_TOOLS:
        rows_long.append({
            'req_id': rid,
            'requirement': name,
            'mandatory_scope': mand_scope,
            'tool': t,
            'grade': M[t][rid],
            'run_verified': RUN_STATUS[t][rid],
            'panel': 'main_required' if t in ALL_TOOLS[:12] else 'supplement',
        })

with (SURVEY / 'phase3_matrix.csv').open('w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=list(rows_long[0].keys()))
    w.writeheader()
    w.writerows(rows_long)

# Wide CSV (one row per requirement, tool code columns + self-dev notes)
wide_fields = ['req_id', 'requirement', 'mandatory_scope', 'meaning'] + ALL_TOOLS
with (SURVEY / 'phase3_matrix_wide.csv').open('w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(wide_fields)
    for rid, name, ms, meaning in REQS:
        w.writerow([rid, name, ms, meaning] + [M[t][rid] for t in ALL_TOOLS])

# Run status matrix CSV separate (explicitly separate axis)
with (SURVEY / 'phase3_run_verification.csv').open('w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['req_id', 'requirement'] + ALL_TOOLS)
    for rid, name, _, _ in REQS:
        w.writerow([rid, name] + [RUN_STATUS[t][rid] for t in ALL_TOOLS])

(SURVEY / 'phase3_matrix.json').write_text(json.dumps({
    'codes_definition': {'A': 'native, config-only', 'B': 'official extension interface, small/moderate custom code', 'C': 'substantial custom development reusing engine core', 'D': 'must replace/rewrite relevant core module', 'E': 'proven incompatible limitation (on this local hardware/OS for local-fit rows)', 'U': 'insufficient evidence'},
    'no_total_score': True,
    'reqs': [{'id': r[0], 'name': r[1], 'mandatory_scope': r[2], 'meaning': r[3]} for r in REQS],
    'tools': ALL_TOOLS,
    'matrix': M,
    'run_status': RUN_STATUS,
}, indent=2, ensure_ascii=False), encoding='utf-8')

# Build Markdown report
md = [
    '# T012 Phase 3 — Strict Functional Matrix (A / B / C / D / E / U)',
    '',
    '- Generated by `scripts/build_matrix.py` (reproducible). Date: 2026-12-24. Grounded in frozen `requirements_frozen.md` (R01–R27, sha256 `6fa6b179...`) and `survey/phase2_survey.md` + `survey/sources_table.csv` (all first-hand citations archived locally).',
    '- **NO total score / weighted sum is computed** (prompt V). A single number cannot cancel out a fatal `E` or `D` on a mandatory physics row (e.g. R04/R12/R14/R08/R21).',
    '- **Separate axis: actual-run verification.** Letter grades measure *architectural/API fit* from docs/source/config analysis. Actual execution status is recorded **independently** in `survey/phase3_run_verification.csv` and `phase3_matrix.csv` (`run_verified` column), and is **`NOT TESTED` for every external simulator** prior to Phase 4. Historical `PARTIAL_OBSERVED_HISTORICAL` for `SelfDev` only ever refers to T001–T011 small-scale N<=4 tests and never validates full Protocol v2.',
    '- **Column split transparency**: Required item 4 "NVIDIA Isaac Sim / PhysX" is split into two separate columns (`IsaacSim` application and `PhysX` C++ SDK) because one requires NVIDIA RTX 4080/16GB VRAM/RT cores (E locally) while the other is BSD-3 CPU C++ SDK that compiles/runs on CPU. All 10 required tools are covered; none omitted.',
    '- **Hardware-scope convention**: Grades assess fitness for **this laboratory\'s stated research on this local machine (Windows 11 x86-64, Intel Arc 130T non-CUDA iGPU, Python 3.14.3 and 3.12.10)**. Where an incompatibility is purely local-hardware/OS-specific (e.g. `IsaacSim`, `Warp` R24, `YADE` R24 native OS, `HOOMD` R24 native Windows), it is marked `E` with explicit hardware/OS reason so readers on other machines can reinterpret; pure physics API mismatches are distinguished from OS packaging friction (e.g. Chrono PyChrono conda 403 is noted in install cost, not given a fake physics E).',
    '',
    '## 1. Grade definitions (applied strictly, prompt V)',
    '',
    '| Code | Meaning | Audit discipline |',
    '|---|---|---|',
    '| **A** | Native support, direct configuration | Only when built-in configuration achieves the requirement without changing its model. Writing your own loop from scratch is NEVER A for physics rows unless the requirement is generic input freedom (R01/R02/R10) or a pure data container property explicitly exposed (e.g. independent mass/radius arrays). |',
    '| **B** | Official extension interface, small/moderate custom code | Documented plugin hooks, callbacks, subclassable classes, explicit external-stepping APIs that work WITH the architecture rather than fighting it. Must still write the custom physics code (never mistaken for free native support). |',
    '| **C** | Substantial custom development, reusing existing core | Significant custom code needed, but genuine reusable infrastructure remains valuable (e.g. spatial neighbor lists with skin/overflow flags, rigid scene collision/raycast/fixture solvers, parallel kernel loops/reductions, serialized state management). |',
    '| **D** | Must replace or rewrite relevant core module | Stock integrator, constraint/contact solver or force pipeline must be bypassed/replaced so the engine core no longer computes that physics. Writing all equations inside a bare kernel compiler is graded C for reusable parallel compute, D where replacing an existing solver core. |',
    '| **E** | Proven incompatibility limitation | Direct evidence (official doc line, source line or official spec) of hard conflict with local hardware/OS or with the model structure (e.g. Warp CPU serial execution vs local CPU parallel R24; Chrono SMC hook called only on delta>0 overlap vs pre-contact cohesion — handled via C/B alternative path rather than blanket E). |',
    '| **U** | Insufficient evidence | Not found is NOT non-existence (rule 8). Used for unverified APIs, unarchived MercuryDPM/LIGGGHTS headers, or untested runtime behavior. |',
    '',
    '## 2. Matrix Panel A — Self-dev and required tools 1–5 (Isaac Sim and PhysX separated)',
    '',
    '| R-code | Requirement (mandatory, scope) | SelfDev | LAMMPS | Chrono | MuJoCo | IsaacSim | PhysX |',
    '|---|---|---|---|---|---|---|---|',
]
for rid, name, ms, _ in REQS:
    short = name if len(name) < 34 else name[:33] + '…'
    md.append(f'| **{rid}** | {short} ({ms}) | {M["SelfDev"][rid]} | {M["LAMMPS"][rid]} | {M["Chrono"][rid]} | {M["MuJoCo"][rid]} | {M["IsaacSim"][rid]} | {M["PhysX"][rid]} |')

md += [
    '',
    '## 3. Matrix Panel B — Self-dev and required tools 6–10',
    '',
    '| R-code | Requirement (mandatory, scope) | SelfDev | SOFA | Taichi | Warp | Genesis | YADE | HOOMD |',
    '|---|---|---|---|---|---|---|---|---|',
]
for rid, name, ms, _ in REQS:
    short = name if len(name) < 30 else name[:29] + '…'
    md.append(f'| **{rid}** | {short} ({ms}) | {M["SelfDev"][rid]} | {M["SOFA"][rid]} | {M["Taichi"][rid]} | {M["Warp"][rid]} | {M["Genesis"][rid]} | {M["YADE"][rid]} | {M["HOOMD"][rid]} |')

md += [
    '',
    '## 4. Matrix Panel C — Proactive supplements (different tool categories clearly kept visible)',
    '',
    '| R-code | Requirement | Quadrants | JAX-MD | Newton | hoomd-rs | SICONOS | LIGGGHTS | MercuryDPM |',
    '|---|---|---|---|---|---|---|---|---|',
]
for rid, name, _, _ in REQS:
    short = name if len(name) < 24 else name[:23] + '…'
    md.append(f'| **{rid}** | {short} | {M["Quadrants"][rid]} | {M["JAX-MD"][rid]} | {M["Newton"][rid]} | {M["hoomd-rs"][rid]} | {M["SICONOS"][rid]} | {M["LIGGGHTS"][rid]} | {M["MercuryDPM"][rid]} |')

md += [
    '',
    '## 5. Separate run-verification status (axis independent of A–E/U)',
    '',
    '- Every cell for `LAMMPS, Chrono, MuJoCo, IsaacSim, PhysX, SOFA, Taichi, Warp, Genesis, YADE, HOOMD` and all 7 supplements is currently **`NOT TESTED`** by execution in T012.',
    '- For `SelfDev`, historical execution (`OBSERVED-HISTORICAL` from sealed T001–T011 records) covered a subset of Scope A at small N (`N<=4` mostly), and **included observed failures**: Newton non-convergence just past `q=1` and `neg_const` micro-step wall-cap traps (E000463, E000493, E000501–502). Those historical observations **never** justify marking external simulators verified, nor full Protocol v2 R20/R21/R24/R16 world verified.',
    '- Detailed per-cell status strings are in `phase3_run_verification.csv` and the `run_verified` field of `phase3_matrix.csv`. After Phase 4, `scripts/build_matrix.py` updates `RUN_STATUS` only for cells actually executed with linked evidence paths.',
    '',
    '## 6. Per-tool rationale blocks (grouped by grade so every letter has an explicit reason)',
    '',
]
for t in ALL_TOOLS:
    md.append(f'### {t}')
    # group row codes by letter
    by_c = {}
    for rid, _, _, _ in REQS:
        by_c.setdefault(M[t][rid], []).append(rid)
    summary_codes = ', '.join(f'**{c}**: {", ".join(rs)}' for c, rs in by_c.items() if rs)
    md.append(f'- Grade map: {summary_codes}')
    if t in RATIONALES:
        for c in sorted(RATIONALES[t].keys()):
            rtxt = RATIONALES[t][c]
            if by_c.get(c) or c in ('D', 'E'):
                md.append(f'  - **{c} rationale**: {rtxt}')
    else:
        md.append(f'  - **Rationale**: {EXTRA_RATIONALES.get(t, "See Phase 2 survey section 5.")}')
    # What framework actually provides if we must write physics/integrator/contact ourselves
    value_map = {
        'SelfDev': 'Value currently provided: complete custom equation code and ledger logic already written; N<=4 reference point for equation definitions. What is missing: independent second integrator (pure midpoint), scalable neighbor list + linear algebra, full world fixtures, parallelism.',
        'LAMMPS': 'Actual framework value even when writing custom C++ Pair+Fix plugin: fast C++ Verlet neighbor lists with skin and domain/ghost communication, box/region geometry, stable C++ simulation object lifecycle and `plugin load` runtime shared-library loading, process-parallel Python driving. Not provided: our exact U, fixed-I spin integrator, z normal-cone flow, paid ledger, formal two-solver method.',
        'Chrono': 'Actual value: robust C++ multibody kinematics, joint constraints and non-spherical scene collision primitives (R16/R17 reuse), C++ `ChTimestepper` plug-in slot. Poor value if we only need point-pair ODEs because pre-contact cohesion misses SMC callback and PyChrono install is locally blocked.',
        'MuJoCo': 'Actual value when bypassing default material-material contacts: fast C body/quaternion state and free-joint dynamics containers, `mj_forward`/`mj_setState` state manipulation, `mj_applyFT` point force+torque application with exact lever-arm support, scene rigid geometry/revolute joints/fixture constraints for Scope B, offscreen/raycast sensing, native CPU thread-pool `mj_batch` and first-class Python bindings (9 MB clean wheel). We write pair law, z flow, ledgers, custom step controller.',
        'IsaacSim': 'Actual value on THIS machine: near zero because platform cannot run on Intel Arc iGPU (requires RTX 4080 16GB VRAM + RT cores). On NVIDIA hardware its value would be rendering/RL scene infrastructure, not our material law.',
        'PhysX': 'Actual value when bypassing `simulate()`: C++ collision geometry representation, broadphase/overlap and raycast scene queries, kinematic/mesh rigid scene containers. Because `simulate()` internal integrator must be bypassed for formal integrator compliance and Python bridge must be custom-built, it provides much less than MuJoCo for Python-integrated research.',
        'SOFA': 'Actual value: modular C++ scene graph with explicit ForceField and IntegrationScheme component interfaces, independent `d_radius` vs `UniformMass` mass model, collision geometry infrastructure, official Win64 binary compatible with local Python 3.12 + pybind11==2.12.0. We write custom ForceField/IntegrationScheme C++ plugin and handle spin/z state representation.',
        'Taichi': 'Actual value: JIT-compiled native CPU (and potentially GPU) parallel loops and reductions over our custom arrays. Zero physics equations, contact solver, spatial tree library or scene constraint engine come with it; we write all physics and neighbor lists ourselves. Lacks cp314 wheel (needs Python 3.12) and is maintenance-stagnant relative to Quadrants.',
        'Warp': 'Actual value: native C++ kernel JIT (serial on CPU!), high-quality spatial hashing/BVH/raycast primitives useful for neighbor search and ray-based depth cameras. On this Intel Arc machine no GPU kernels run and CPU kernels run serially — so main unique value is C++-speed serial pair/ray kernels.',
        'Genesis': 'Actual value: high-level multi-material scene orchestration and cameras/render setup; underlying MuJoCo C solver for rigid parts and Quadrants CPU JIT. Because custom law hooks do not fit Rigid solver or torques and GPU mode falls back to CPU on Intel Arc, using Genesis to host our custom law adds abstraction and dependency weight rather than physics value.',
        'YADE': 'Actual value (only inside Linux VM/Docker): mature granular DEM `InteractionLoop`/`Law2` plugin architecture, contact-point force application with off-center torque, Verlet collider, per-thread ForceContainer. Costs: no native Windows, GPL, custom `Ig2` needed for non-overlap cohesion, single-scene process model.',
        'HOOMD': 'Actual value (only in Linux/macOS or WSL): clean per-particle `diameter`/`mass`/`moment_inertia` arrays, official `Custom(aniso=True)` force+torque array callback and custom Updater, NVE integrator that accurately integrates linear-in-force EOM with custom forces, BSD-3 license, C++ `PotentialPair` plugin path. Costs locally: no Windows native binary and no PyPI package.',
        'Quadrants': 'Actual value: actively maintained Taichi-fork JIT compiler with Python 3.14 `cp314` wheel, fast native CPU multithreaded kernels/reductions and possible Vulkan compute on Intel Arc (must be tested!). Still 100% custom physics code — zero built-in contact or integrator model.',
        'JAX-MD': 'Actual value: genuine reusable `partition.neighbor_list` with skin and `did_buffer_overflow` flag, JAX autodiff (`quantity.force`, `jacfwd`/`jacrev`) to cross-check analytic conservative gradients `dU/dx` and `dU/dz`, `jit`+`vmap` functional vectorization over many candidate morphologies on CPU, native Windows cp314 wheels. We write all non-conservative forces, internal z normal-cone flow, ledgers and custom steppers; x64 flag required.',
        'Newton': 'Actual value on this non-CUDA machine: essentially only MuJoCo C CPU solver via a wrapper. No NVIDIA GPU means Newton\'s GPU solver family cannot run here.',
        'hoomd-rs': 'Actual value: Rust compiled custom pair interaction hooks and native cross-platform executables without Python GIL on inner loops; BSD-3. Costs: Rust toolchain absent locally, no GPU, limited multithreading scaling per docs.',
        'SICONOS': 'Actual value: industrial-grade nonsmooth LCP/QP complementarity solvers and rigid-body LagrangianDS/NewtonEulerDS formulations — valuable if we were studying Coulomb-set-valued friction, which our paper deliberately does NOT use (regularized smooth friction instead).',
        'LIGGGHTS': 'Actual value: LAMMPS-heritage granular DEM machinery, overlapping heavily with LAMMPS plugin route but without verified matching Windows plugin SDK wheel details in our evidence and with fork divergence risk.',
        'MercuryDPM': 'Potential value suggested by verified papers: DEM species/contact-model extensibility (clumps, capillary forces). Currently unquantified for exact API fit because primary source docs/headers were not archived -> `U` cells honest.',
    }
    md.append(f'  - **Framework value vs self-written physics**: {value_map[t]}')
    md.append('')

# Scope-level cross-cutting summary (no numeric total score)
md += [
    '## 7. Scope-specific synthesis (A vs B vs C — no total score)',
    '',
    '- **Scope A (small-scale D-law physics validation, isolated pair / free cloud / 3–4 particle contact and basic L1199 probes)**: Do NOT need a full robot simulator! Requirements are dominated by exact R04–R15 pair law, fixed I, projected `z` flow and custom step control. Multiple extension paths CAN achieve Class-1 physics on paper: LAMMPS C++ `Pair`+`Fix` plugin (B/C), MuJoCo custom external step loop / plugin passive+advance hooks (B/C with default material-material geom contacts disabled), HOOMD `Custom`+`NVE` (B for physics EOM, D for formal L1156 solver pair; locally blocked by OS), JAX-MD custom force/step loop with `partition` neighbor list (B/C), and custom solvers in Quadrants/NumPy (C — compiler/library only). Which of these actually converges on `q=1` kinks and passes `1e-6`/`1e-3` tolerances is **NOT TESTED** until Phase 4.',
    '- **Scope B (full robot task: corridor world, movable fixtures with reactions/moments, cameras, moving compliant pad, handle lever)**: Physics reuse value shifts strongly toward rigid-body scene engines. **MuJoCo** offers the best cost/fit match on local Windows (native joint/mesh/body fixtures, `mj_applyFT` reactions, cameras/raycasts, `mj_batch`, clean Apache-2.0 Python 3.14 wheel). **SOFA** and **Chrono** (C++) offer real scene mechanics too, with heavier plugin/install costs locally. Pure kernel compilers (Taichi, Warp, Quadrants) or pure MD codes (HOOMD) provide little articulated-fixture constraint infrastructure (`D` or `C` for R17), meaning the team would build a mini-multibody solver anyway unless paired with a scene engine.',
    '- **Scope C (all five laws D/A/Q/K/F across full factorial scale — mission counts 1.62M per matched set, up to 97.3M across five laws; site ceilings up to ~17,570 at tier N=8 and 140,565 at N=64)**: Every route faces an **astronomical compute budget**, not just a software interface question. Even an ideal fast solver taking 10 ms per mission point-substep equivalence is overwhelmed by `s_* = 672,000` base steps per full 210-unit mission (and adaptive micro-bisections multiply steps — T011 micro-step traps already stretched 0.05 s physical time to >90 s wall at N~3–4!). **A hardware-independent algorithmic/numerical bottleneck exists in the paper protocol itself**: `1.62M × 672,000 ≈ 1.09e12` nominal base steps per matched set before solver iterations (and ~`6.5e13` across 5 laws with other multipliers) — feasibility cannot be solved by picking a famous simulator. Formal R20 (`k*omega_loc<=.2` etc.) and R21 (two solvers run in closed loop with `min` score) multiply cost by 4 solver-grid combinations plus adaptive bisections. Any honest technical route must explicitly audit whether all 5 laws and formal adaptive-step tolerances are tractable at full mission horizon, or negotiate protocol amendments with Philip and Omar BEFORE committing to engine integration.',
    '',
    '*End of Phase 3 matrix. Wide machine-readable table: `phase3_matrix_wide.csv`; long format with per-cell run flags: `phase3_matrix.csv`; run-only table: `phase3_run_verification.csv`.*',
]

(SURVEY / 'phase3_matrix.md').write_text('\n'.join(md) + '\n', encoding='utf-8')
print('Wrote phase3_matrix.md / .csv / _wide.csv / run_verification.csv / .json; cells:', len(rows_long))
