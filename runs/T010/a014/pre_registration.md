# T010 a014 pre-registration: corrective Q4 controls, G4 extension, analysis, figures

Frozen before any a014 simulation is executed. Inputs read-only: a010 design
(sha e022da75...), a011 runs (sha 50a577d2...), a013 gate evaluation
(sha bf2402de...). a013 showed that three pre-registered premises were
physically false for TET(0.048) (q=0.96): (1) no-drive subcases S0/D0 are not
static because contact forces and the contact z-gradient act from t=0;
(2) u=+0.15 is weaker than the contact gradient so W_drive < 0 in Q3/Q4_S1;
(3) A5 G1-G2/G2-G3 plain RMS exceeds legacy tolerances for Q2/Q5 (w, v) and
Q4_D0/D1 (z, marginal). The original gate table of a013 stays unchanged and is
reported as such. This attempt adds new runs and new gates (A7, A5') to test
the corrected premises; it does not relax or overwrite any original gate.

## 1. New runs (solver unchanged: physicsN f25932a6..., engineN 51a020ec...)

(1) G4 grid: k_max = 0.01/256 = 3.90625e-5, n_nominal_cells 128, limits
lim_omega = lim_lambda = 640*k = 0.025, lim_rel_motion = 8*k = 3.125e-4
(same scaling family as G1-G3; equals T009 g4 limits). Runs l2x_<case>_g4 for
the 8 main cases (Q1, Q2, Q3, Q4_S0, Q4_S1, Q4_D0, Q4_D1, Q5), T=0.005.
(2) Non-contacting Q4F controls on TET(0.062): q = 0.062/0.05 = 1.24 > 1.2
(cohesion cutoff); with z(5 ms) <= 5e-4 (S) or 6.2e-4 (D) the radii growth keeps
q > 1.239, so no pair can enter the interaction range; pair potential, force,
friction and z-gradient are exactly zero and only the drive term enters dz/dt.
Cases (all v=w=z=0, gamma=1, T=0.005, t0=0):
Q4_S0F all MAT_S u=0; Q4_S1F all MAT_S u=0.15; Q4_D0F MAT_S on p0,p1 and
MAT_D on p2,p3 u=0; Q4_D1F same materials u=0.15. Runs l2x_<case>_g<g> for
G1, G2, G3 (12 runs). Q4_S1F is also the non-contacting counterpart of Q3.

## 2. New gates

A7 (Q4F, every grid):
- all pairs q_min > 1.2 over all nominal nodes (records no interaction);
- S0F and D0F: max displacement, max |w|, max |z| <= 1e-12 (exact static);
- S1F: max displacement <= 1e-12, max |w| <= 1e-12, z particle spread
  <= 1e-12 at every node, final z > 0, W_drive > 0, per-particle drive work
  equal <= 1e-10 relative, final z vs exact isolated response
  z_iso(t) = (chi*gamma*u/kappa)(1-exp(-kappa*t/eta)) relative <= 1e-5;
- D1F: max displacement <= 1e-12, max |w| <= 1e-12, z within each material
  group spread <= 1e-12 at every node, mean z_S - mean z_D > 1e-6, final
  radii r_S > r_D, W_drive > 0, each material's final z vs z_iso relative
  <= 1e-5.
A5' (supplementary convergence, 8 main cases): G3-G4 common nominal nodes
(every second G4 node, 65 nodes), full [0,0.005] and early [0,3.125e-4] plain
RMS per field <= legacy tolerances (x 1e-5, v 1e-3, w 1e-2, z 1e-5); TW RMS
reported. Status SUFFICIENT vs still INSUFFICIENT; no relaxation. The frozen
A5 gate remains the G1-G2/G2-G3 table from a013.

## 3. Analysis outputs (read-only over a011/a014 runs)

data/a5_g3g4.csv; data/a7_q4f.csv; data/q4f_final.csv (edge/radius/z tables);
data/q5_pairs.csv (per nominal node and pair: q, d, wt_norm, wn, D_cn_pow,
D_ct_pow, |tau| on both particles) and data/q5_pair_totals.csv (per grid pair
cumulative D_cn, D_ct, contact steps, max slip); data/geom_<case>_g<grid>.csv
for the 8 main cases at G1-G4 (t, six edges, V_s, base area, height, COM,
effective radii, z, U, K, E_tot); data/merged_status.json (original a013
counts + A5' + A7 + Q3==Q4_S1 identity); data/cost.csv (N=2,3,4 G2 cost
counters and derived counts).

## 4. Figures (from real data; true scale, no magnification unless labelled)

At least: fig_q1_tetra_states.svg (3D wireframes initial/intermediate/final),
fig_q2_states.svg (process), fig_q3_q4_edges.svg (six edges vs time S1, D0, D1),
fig_q1_edges_vs_time.svg (six edges and grid comparison), fig_volume_height.svg
(V_s/V0 and height vs time), fig_q4_bars.svg (final edges and z per particle
for S1, D1, D1F), fig_q5_spin_torque.svg (spins and per-pair tangential power),
fig_cost_scaling.svg (N=2/3/4 counters/time), fig_refinement_error.svg
(plain RMS vs grid pair with tolerance lines), plus a short animated SVG of Q1
G3 (SMIL frames) and an interactive HTML replay (Q1, Q2, Q4_D1, Q4_D1F frames,
slider, true-scale note and 2 cm scale bar, numeric edge/volume display).
All files under data/figures/. Budget: <= 1200 s wall for this attempt.
