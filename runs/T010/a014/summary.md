# T010 a014 summary: corrective Q4F controls, G4 extension, analysis and figures

Pre-registration sha256 fdf1b0e69c4a3f7a6ed00933b6a03667297486516019dbcab77e11b5976f780a.
Simulation inputs frozen in data/code_hashes.json (sha b2a7d322...) before any run:
solver unchanged (physicsN f25932a6..., engineN 51a020ec...), params4p 01e57338...,
params_ext 934cd66f.... Analysis and figure scripts were written after the
simulation freeze and before their execution; their hashes are recorded in
data/code_hashes_analysis.json: analyze_ext.py bfdacb19..., scene_svg.py
c9a4bb59..., make_figures.py d5d4b888.... No simulation input changed.

## Runs (20/20 COMPLETED, harness wall 94.5 s)

G4 (k = 3.90625e-5 s, limits 0.025/0.025/3.125e-4 = T009 g4 family), 8 main cases:
Q1 230 substeps 9.25 s; Q2 256 / 14.95 s; Q3 224 / 9.46 s; Q4_S0 224 / 8.98 s;
Q4_S1 224 / 9.71 s; Q4_D0 243 / 11.01 s; Q4_D1 243 / 11.69 s; Q5 272 / 12.95 s.
Q4F controls on TET(0.062) (q=1.24; non-contacting), 4 cases x G1/G2/G3:
each 16 / 32 / 64 substeps, 0 splits, wall 0.05-1.54 s. q_min over all nominal
nodes 1.239908-1.240000 > 1.2 in every run: no pair enters the interaction
range; pair potential, force, friction and z-gradient are identically zero.

## A7 Q4F gates (81 rows: 75 PASS, 6 FAIL)

S0F and D0F (u=0): displacement 0.0, |w| 0.0, |z| 0.0, W_drive 0.0 at G1-G3:
exactly static (gate PASS).
S1F (same material, u=0.15): displacement 0.0, |w| 0.0, z spread 0.0,
z_final +4.989597788e-4 all four, r - h +1.4969 um, W_drive 1.567528e-8 J,
per-particle W_drive 3.918821e-9 J equal (spread 0.0), final z vs exact
isolated ODE relative error 5.7e-9 / 1.5e-9 / 4.4e-10 at G1/G2/G3: PASS.
D1F (two materials, u=0.15): displacement 0.0, |w| 0.0, within-group z spread
0.0, z_S +4.989598e-4, z_D +6.198205e-4, r_S - h +1.4969 um, r_D - h +1.8595 um,
W_drive 1.392272e-8 J, z vs isolated ODE relative 5.7e-9 (S) / 9.0e-8 (D) G1:
PASS except the two signed gates below.
FAIL (6 rows, 3 grids x 2): zS_minus_zD = -1.2086e-4 (limit > 1e-6) and
rS_minus_rD = -3.6261e-7 m. The a014 pre-registration predicted z_S > z_D by
analogy with the contacting D1, but for the isolated short-time response
dz/dt(0) = chi*u/eta is 0.100 /s for MAT_S and 0.125 /s for MAT_D, so over
5 ms the MAT_D particles rise slightly more (z values above match the exact
ODE). The sign expectation was wrong; the magnitudes (|difference| 1.21e-4 in z,
0.363 um in radius) confirm a real material-dependent radius response. Both
signed rows are kept as FAIL; the corrected two-sided reading is evaluated in
the final reporting attempt.

## A5' supplementary G3-G4 convergence (32 rows: 30 SUFFICIENT, 2 INSUFFICIENT)

All full-window plain RMS now pass legacy tolerances at G3-G4, including
Q2 w 6.370e-3, Q5 w 6.904e-3, Q4_D0 z 7.106e-7, Q4_D1 z 7.082e-7, Q2 v 9.775e-5,
Q5 v 7.081e-5, all x 3.7e-8-6.7e-8. Still INSUFFICIENT only in the early window
[0, 3.125e-4] for w: Q2 early w 2.293e-2 and Q5 early w 2.487e-2 vs 1e-2.
Trend of the maximum(full, early)/tolerance for Q2 w: 12.14 (G1-G2), 6.10
(G2-G3), 2.29 (G3-G4); Q5 w: 20.1, 9.09, 2.49. Coverage is still insufficient
for the early spin transient at the legacy tolerance; no relaxation.

## Tables and figures

data/a5_g3g4.csv, data/a7_q4f.csv, data/q4f_final.csv, data/q5_pairs.csv
(690 rows), data/q5_pair_totals.csv (18 rows), data/geom_<case>_g<1..4>.csv
(32 files: t, six edges, V, A_base, H, COM, radii, z, U, K, E_tot),
data/cost.csv, data/merged_status.json.
Cost baseline at G2 (N=2/3/4): unknowns 14/21/28, active pairs 1/3/6, substeps
57/54/66, solve calls 67/64/76, Newton iterations 107/122/159, Jacobian builds
107/122/159, FD Jacobian columns 1498/2562/4452, residual-eval lower bound
1672/2748/4687 (lower bound counts one line-search trial per Newton step;
trials beyond the first are not instrumented), wall 0.245/0.840/2.675 s, wall
per substep 4.29/15.56/40.53 ms, wall per simulated second 48.9/168.1/535.0 s.
Contact and screening sub-costs are not separately timed (reported as
unobserved); pre-screen rejects 15/12/24, screen splits 15/12/24, recorded
event-switch splits 0/0/0, total n_splits 25/22/34 (the difference of 10 per
run is the recorded switch-split count n_switch_split_candidates, not a
separately timed cost).

data/figures/ (20 files): 19 static SVG + replay.html. Static: fig_q1_tetra_states,
fig_q2_states, fig_q3_q4_edges_vs_time, fig_q4_edge_splitting,
fig_q1_edges_vs_time, fig_q1_grids_mean_edge, fig_volume_vs_time,
fig_height_vs_time, fig_base_area_vs_time, fig_q4_final_edges,
fig_q4_z_final, fig_q4_radius_change, fig_q5_spins, fig_q5_friction_power,
fig_q5_torque_on_p0, fig_cost_counters, fig_cost_wall, fig_refinement_error,
plus anim_Q1_g3.svg (SMIL, 65 real nominal frames, 6.5 s loop) and
replay.html (interactive replay of Q1, Q2, Q4_D1, Q4_D1F with slider, edge
table, V_s and z display; true scale with 20 mm scale bar, no magnification).
All figures are generated from sealed nominal-state CSVs, at true scale.
