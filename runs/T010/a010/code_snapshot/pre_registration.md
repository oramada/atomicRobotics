# T010 a010 pre-registration: Stage 2 (N<=4) method, initial conditions, acceptance, budget

Revision note (a010, before any a010 execution): identical to the frozen a009
pre-registration (sha256 578037047960261cfceccea7ded9211ec55683269ce3d318bc4702bf470da6bc)
except for three harness-only corrections after a009 FAILED (E000403):
(i) static loss compared as dc_n + dc_t (author loss is the sum of the two
non-negative dissipated powers; a009 compared dc_t - dc_n by mistake, E000403);
(ii) the fourth particle's internal state in L1d is no longer expected to be 0:
the uniform broadcast u=0.15 acts on every particle's z through
dz/dt = (chi*gamma*u - kappa*z)/eta, so the check is against the exact isolated
response z_iso(t) = (chi*gamma*u/kappa)*(1 - exp(-kappa*t/eta)) with relative
tolerance 1e-8 (a009 observed 3.5e-10 after one step and 2.3e-10 at 5 ms);
(iii) the harness exits 1 when any check fails (a009 returned 0 by defect).
Solver, physics, parameters, grids, cases, limits and acceptance gates are
unchanged. Supersedes a009.

Frozen before any Stage-2 simulation or Layer-1 test is executed. Satisfies
Stage-2 precondition 6. Read-only inputs: T009 a010 physics3.py (sha 3565b92a),
engine3_c.py (sha 50196235), common_t008.py (f03314de); T010 a003 tw_rms.py
(dfd4af8d); author atomlab/material.py. All Stage-1 attempts are sealed.

## 1. Scope and method (no new algorithm)

Baseline is ORIGINAL scheme C (fixed common clock, initial max step 0.01/32 s,
geometric halving, Newton scaled residual <= 1e-12, up to 16 extra Newton-failure
bisections, event switch splits to depth 10, per-pair event records, rejected
candidates never committed). The T009-C friction-rate-limited candidate is NOT
used anywhere in Stage 2 (it is not a verified reference; a006).
Generic N-particle solver (N in 2..4) generalizes the validated three-particle
logic exactly: all unordered pairs (i<j) enumerated once; each particle receives
the sum of conservative forces, normal/tangential damping, contact moments and
internal-state gradients from ALL incident pairs; no sequential particle updates;
one joint implicit-midpoint solve per accepted substep with 7N unknowns
(x-update via stage velocities, see physicsN.residual_rawN; N=4 -> 28 unknowns:
12 stage velocities, 12 stage spins, 4 internal states). Pairwise discrete
gradient, contact law, material parameters h=0.025, lambda=0.12, rho=8.0,
K=20000.0, Gamma=0.25, delta=0.2, mu=0.65, epsilon=0.005 unchanged. m, I, vol
unchanged. T009-C friction limiter absent. Analytic local bounds: mechanical
omega_loc = sqrt(2*max_i(sum_{j!=i} max(|U_dd_ij|,|U_d_ij|/d_ij))/m) with the sum
for particle i over ALL N-1 neighbors; response lambda_loc = max_i (|Hzz_ii| +
sum_{j!=i}|Hzz_ij|)/(vol*eta_i); both cross-validated against the full assembled
(3N)x(3N) mechanical Hessian and the full NxN D^{-1} Hzz matrix eigenvalues.
Grid family (geometric halving; limits scale with k_max):
G1 k_max=0.01/32=3.125e-4, G2=0.01/64=1.5625e-4, G3=0.01/128=7.8125e-5;
lim_omega=lim_lambda=640*k_max (0.2/0.1/0.05), lim_rel_motion=8*k_max
(2.5e-3/1.25e-3/6.25e-4). G3 reproduces the T009 g3 limits. T=0.005 s, t0=0,
dissipation_enabled=true, pair_order fwd, u_kinks=[], unless stated.

## 2. Layer 1 (must pass before any Layer-2 motion)

L1a Static physics (states SQ and SQ2 below, generic non-symmetric): compare
against author material.internal() for total potential, force, moment, grad,
drive, rate, total dissipated power loss = dc_n + dc_t (rel diff <= 1e-12); self potential + six pair potentials sum to
total; each pair normal/tangential dissipation >= 0; finite-difference check of
-dU/dx vs force and dU/dz vs grad (rel <= 1e-6, central difference h_fd=1e-7,
states strictly inside a smooth branch q<1 or 1<q<1.2 away from q=1 and q=1.2
by 0.015). SQ has pairs 01,02,03 in contact and 12,13,23 beyond cutoff; SQ2
has 01,02,03 in contact, 12 in the cohesion branch q=1.184 and 13,23 beyond
cutoff, so both contact, cohesion and inactive pair branches are exercised.
L1b Bound cross-validation on 50 deterministic random 4-particle states (seeded
numpy default_rng(20261224), positions in a shell of radius 0.03-0.08, z in
[-0.2,0.2]): full mechanical spectral radius omega_full <= omega_loc*(1+1e-10)
and ratio omega_loc/omega_full recorded; full internal spectral radius
rho(D^{-1}Hzz) <= lambda_loc*(1+1e-10). Formula vs direct assembly of Hessian
checked for all pairs and all neighbors.
L1c Single-step conservation on SQ, SQ2 and on Q5 initial state at G2 (one step
of k=k_max and of k=k_max/8): |sum F| <= 1e-12*F_scale; |sum (xb x F + tau)| <=
1e-12*T_scale; pair/global dg residual and damp power residual <= 1e-12*work
scale (work scale = |Delta E|+|W_drive|+D_resp+D_cn+D_ct, and also compared to
|u_pair|+|Delta u_pair| for the dg residual); |Delta E - (W_drive - D_resp -
D_cn - D_ct)| <= 1e-12*work scale; D_resp, D_cn, D_ct >= 0; sum over pairs
equals D_contact_n/t; forward vs reversed pair_order gives identical row values
(rel <= 1e-12).
L1d Three-particle degeneracy: embed exp5_friction_spin first three particles
(sealed T009 a002/T010 params) plus a fourth particle at (0,0,0.5), z=0, v=w=0,
material MAT_EXTRA=[0.5,0.8,1.2,1.0]. (i) single step N4 vs physics3 single step
on the 3-particle projection: max abs component diffs <= 1e-10 (x,v,w,z);
(ii) 5 ms G3 run of the N4 engine on this 4-particle case vs sealed T009 a002
p1_exp5_g3: common nominal times (65), plain RMS <= legacy tolerances
(x 1e-5, v 1e-3, w 1e-2, z 1e-5), TW RMS reported; fourth particle displacement
and |v|, |w| exactly 0 (<= 1e-15) and its z equals the exact isolated response
z_iso(t) = chi*gamma*u/kappa*(1-exp(-kappa*t/eta)) with relative error <= 1e-8
(the uniform broadcast drives z of every particle, including an isolated one);
(iii) fresh engine3_c 3-particle run of
the same projection at G3 vs its own N4 run: same tolerance, fourth x/v/w inert.
Any Layer-1 gate failure stops Stage 2 (recorded as FAIL, new attempt required).

## 3. Layer 2 experiments (all at G1, G2, G3 unless noted)

Materials: MAT_S=[0.5,0.8,1.2,1.0], MAT_D=[0.5,0.5,0.6,2.0] (b,chi,eta,kappa).
Regular tetrahedron TET(edge): vertices s*(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1),
s=edge/(2*sqrt(2)). gamma=[1,1,1,1].
Q1 symmetric contraction: TET(0.048), v_i=-0.12*x_i/|x_i|, w=0, z=0, MAT_S,
u=0. All six pairs contact at t=0 (q=0.96), exit together (~1.5-2 ms).
Q2 single-vertex asymmetric compression: base B,C,D in z=0 equilateral,
circumradius rb=0.048/sqrt(3); apex A=(0,0,H), H=sqrt(0.047^2-rb^2) (lateral
edges 0.047, base edges 0.048); v_A=(0,0,-0.18); each base particle inward
in-plane radial 0.06 toward the axis plus (0,0,+0.06); w=0, z=0, MAT_S, u=0.
Q3 same-material uniform broadcast: TET(0.048), v=w=z=0, MAT_S, u=+0.15 const.
Q4 material-broadcast 2x2 design: TET(0.048), v=w=z=0, gamma ones; subcases:
 S0 all MAT_S u=0; S1 all MAT_S u=0.15; D0 p0,p1 MAT_S and p2,p3 MAT_D u=0;
 D1 same assignment u=0.15. No drive subcases must stay exactly static.
Q5 friction and spin pressure: TET(0.048); v0=(0.12,0,0.04),
v1=(-0.04,0.06,-0.02), v2=(-0.04,-0.06,-0.01), v3=(-0.04,0,-0.01);
w0=(0,0,8.0), w1=w2=w3=(0,0,-2.0); z=0, MAT_S, u=0. Pre-run check computed
from the initial state: initial tangential slip |wt| of particle 0 against
partners 1,2,3 all > 1e-3 m/s (else design invalid, no silent adjustment).
SQ generic static state: positions (0.010,0.021,-0.012), (0.040,-0.004,0.014),
(-0.001,0.043,0.017), (0.012,-0.012,-0.039); v as Q5; w=(1.1,-0.7,0.4),
(-0.8,1.3,0.6), (0.3,-0.4,1.2), (-0.2,0.5,-0.9); z=(0.12,-0.08,0.05,0.01);
c = MAT_S for p0,p1,p2 and MAT_D for p3; gamma ones; u=0.15 const.
SQ2 generic static state: positions (0.012,0.018,-0.010), (0.036,-0.006,0.012),
(0.002,0.042,0.014), (0.000,-0.008,-0.043); v=(0.10,-0.04,0.02),
(-0.03,0.07,-0.05), (-0.04,-0.03,0.06), (-0.03,0.00,-0.03); w=(0.8,-0.5,0.3),
(-0.4,0.9,0.2), (0.2,-0.3,1.0), (-0.5,0.2,-0.7); z=(0.10,-0.15,0.05,0.20);
c = MAT_S for p0,p2 and MAT_D for p1,p3; gamma ones; u=0.12 const.
Additional invariance runs at G2 on Q1: translation x+(1.3,-2.1,0.7); rotation
R=[[0,0,-1],[0,1,0],[1,0,0]]; mirror diag(-1,1,1) with axial vectors mapped by
det(R)*R; permutation (0 3)(1 2) with pair_order fwd; same permutation with
pair_order rev. Static and single-step invariants tested on SQ for all 24
permutations, translation, rotation, mirror.
Cost baseline at G2: N=2 (particles 0,1 of Q1), N=3 (0,1,2 of Q1), N=4 (Q1).

## 4. Metrics

Series from accepted-substep trajectory nodes with t=0 prepended; comparisons at
common nominal grid times (exact nodes of the coarser grid; no interpolation).
Plain RMS, corrected TW RMS (tw_rms.tw_rms_trap), early window [0,3.125e-4],
full [0,0.005], max abs and time. Legacy tolerances x 1e-5, v 1e-3, w 1e-2,
z 1e-5. Geometry metrics per experiment: six edge lengths and rates, mass and
geometric centre, signed volume V_s=(1/6)(x_B-x_A).[(x_C-x_A)x(x_D-x_A)] (even
permutation of labels fixed as (B,C,D)=(1,2,3); odd permutations flip sign, to be
noted), base area, height, effective radii h*exp(lambda*z), pair q, contact and
cohesion network, per-particle v,w,z, deformation after removing rigid motion
(edge lengths are already rigid invariant), drive work, potential, dissipation.
Non-zero reference scales: P_scale=sum m|v_i0|+|P0|, L_scale=sum(|x_i0 x m v_i0|
+I|w_i0|)+|L0|; if a scale is 0 the absolute value is compared instead.

## 5. Acceptance gates (official; no post-hoc relaxation)

A1 solver state: every run COMPLETED; max Newton scaled residual <= 1e-12; no
terminal fault; state legality min pair d > 1.4h; |z| < 1; all finite.
A2 conservation: normalized ledger gap |Delta E - (W_drive-D_resp-D_cn-D_ct)| /
(max(|Delta E|, |W|+D, 1e-30)) <= 1e-10; momentum and angular momentum drift
<= 1e-6 of their non-zero scales; all dissipation >= 0.
A3 symmetry residuals: Q1 edges spread/mean <= 1e-10, COM <= 1e-12 m, |P| <=
1e-10*P_scale, |L| <= 1e-10*L_scale, |w_i| <= 1e-10 rad/s, |z_i| <= 1e-12,
six contact exits within 1.5*max bracket width of their mean; Q2 base-edge and
lateral-edge spreads <= 1e-10 relative, |COM_x|,|COM_y| <= 1e-12 m, apex x=y=0
<= 1e-12 m; Q3 z spread <= 1e-12, edge spread <= 1e-10 relative, P/L <= 1e-10
scaled, per-particle drive work equal <= 1e-10 relative, W_drive > 0; Q4 S0/D0
max displacement and |w| <= 1e-12 and |z| <= 1e-12; Q5 initial slip check > 1e-3
and >= 3 pairs with D_ct > 0.
A4 invariance: static transforms match within 1e-10 relative to their own
max scales; single-step transforms match within 1e-10 normalized; continuous
invariance runs (permutation fwd/rev, translation, rotation, mirror) vs base Q1
at common nominal times: plain RMS and TW RMS <= legacy tolerances each field.
A5 grid convergence: for every experiment/subcase, G1-G2 and G2-G3 common
nominal full and early window plain RMS <= legacy tolerances each field;
otherwise report coverage insufficient (no relaxation).
A6 Q4 qualitative: hetero drive D1 shows z_MATS > z_MATD at final time and
|z_MATS-z_MATD| > 1e-6, six edges no longer equal (spread > 1e-6 relative),
P-P edge and Q-Q edge differ from P-Q edges; same-material drive S1 keeps edge
spread <= 1e-10 relative. Magnitudes reported, no other threshold.

## 6. Budget and outputs

Stage-2 simulation attempts: max 3600 s wall each; total Stage-2 target <= 5400 s.
If a run exceeds its own cap it is stopped and recorded as incomplete (no
deletion). Deterministic, fixed seeds for random states (20261224).
Outputs per attempt: params/params4p.json (case definitions), data/runs/<id>_*
engine outputs, analysis tables, figures, summary.md, SHA256SUMS.txt.
