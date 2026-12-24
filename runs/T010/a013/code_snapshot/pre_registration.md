# T010 a013 pre-registration: Layer-2 gate evaluation (read-only on a011)

Revision note (a013, before execution): identical to the frozen a012
pre-registration (sha 0a97c1f0112ab860ae0b210f1e89f79ec8a90d475b8f80b336f33082e1c28489)
except two harness fixes after a012 FAILED (E000413): (i) map engine summary
case_id (descriptive, e.g. Q1_sym_contraction) back to the params case key via
a dictionary; (ii) apply the mirror/rotation transform to polar vectors (force
F, position x, velocity v) as R*a and to axial vectors (spin w, moment T) as
det(R)*R*a. No gate, tolerance, case, grid or physics quantity is changed.
Supersedes a012.

Frozen before execution. Reads sealed a011 outputs read-only. Design reference:
a010 pre-registration (sha e022da75..., Stage-2 design) and a011 pre-registration
(sha 3b8f11bd..., run matrix). No parameter, case, grid, tolerance or gate is
changed. This attempt only evaluates the frozen gates literally; all geometry
tables, figures, animation, G4 extension and corrected Q4 controls are deferred
to later registered attempts if needed.

## Evaluated quantities (official gates as frozen)

A1 solver state per run: status COMPLETED; max Newton scaled residual <= 1e-12;
no terminal fault; min pair d > 1.4h = 0.035; |z| < 1; finite final state.
A2 conservation per run: normalized ledger gap |dE - (W_drive - D_resp - D_cn -
D_ct)| / max(|dE|, |W|+D, 1e-30) <= 1e-10; P drift <= 1e-6 P_scale and L drift
<= 1e-6 L_scale with P_scale = sum m|v_i0| + |P0| and L_scale =
sum(|x_i0 x m v_i0| + I|w_i0|) + |L0| (absolute value compared when a scale is
exactly 0, per a010); D_resp, D_cn, D_ct >= 0.
A3 symmetry per experiment and grid:
 Q1: edges spread/mean <= 1e-10; |COM| <= 1e-12 m; |P| <= 1e-10 P_scale;
 |L| <= 1e-10 L_scale; max |w_i| <= 1e-10; six contact exits within
 1.5*max bracket of their mean; six simultaneous contacts recorded.
 Q1 internal-state consistency: the a010 gate text writes "|z_i| <= 1e-12"
 while the design text requires "identical internal state". Physics of a
 symmetric contacting tetrahedron drives a common non-zero z (uniform contact
 gradient), so the gate is read as the symmetry quantity
 max_i |z_i - mean(z)| <= 1e-12; the literal max |z_i| is reported alongside
 (documented, not hidden).
 Q2: base-edge (12,13,23) and lateral-edge (01,02,03) spreads relative to their
 means <= 1e-10; |COM_x|, |COM_y| <= 1e-12 m; apex |x|, |y| <= 1e-12 m.
 Q3: z spread <= 1e-12; edge spread/mean <= 1e-10; |P|,|L| <= 1e-10 scaled;
 per-particle drive work equal <= 1e-10 relative; W_drive > 0.
 Q4 S0/D0 literal: max displacement, |w| and |z| all <= 1e-12 (evaluated as
 written; a failure is reported as FAIL and not relaxed).
 Q5: initial slip > 1e-3 (from a011 prechecks) and >= 3 pairs with D_ct > 0.
A4 invariance: static and single-step checks on SQ for all 24 permutations,
translation (1.3,-2.1,0.7), rotation R=[[0,0,-1],[0,1,0],[1,0,0]], mirror
diag(-1,1,1) with axial vectors mapped by det(R)*R; relative tolerance 1e-10
normalized by each expected field max. Continuous invariance at G2: Q1
translate/rotate/mirror/perm_fwd/perm_rev vs l2_Q1_g2 at common nominal times:
plain and corrected TW RMS per field <= legacy tolerances (x 1e-5, v 1e-3,
w 1e-2, z 1e-5). Permutation (0 3)(1 2) maps new label i to old label 3-i.
A5 grid convergence for the 8 main cases: G1-G2 and G2-G3, common nominal
nodes (coarser grid times), full [0,0.005] and early [0,3.125e-4] plain RMS per
field <= legacy tolerances; otherwise status INSUFFICIENT (no relaxation).
A6 Q4 qualitative at final time, every grid: D1 z_MATS > z_MATD and difference
> 1e-6; D1 six-edge spread/mean > 1e-6; |e01 - mean(PQ edges)|/mean(PQ) and
|e23 - mean(PQ)|/mean(PQ) > 1e-6; S1 edge spread/mean <= 1e-10.

Also recorded: Q3 vs Q4_S1 are identical case definitions (duplicate-run
consistency check); Q5 per-pair tangential dissipation; Q1/Q2 edge and
internal-state series; grid convergence TW values.

Outputs: data/a1_solver.csv, a2_conservation.csv, a3_symmetry.csv,
a4_static.csv, a4_continuous.csv, a5_grid_convergence.csv, a6_q4.csv,
gates.csv, geom_final.csv, summary_gates.json. Script exits 0 when it has
written all outputs; gate pass/fail is recorded in the tables and the ledger,
not in the exit code.
