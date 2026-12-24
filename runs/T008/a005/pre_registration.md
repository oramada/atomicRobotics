# T008 a005 Pre-Registration - Formal Layer 2 Three-Particle Scheme-C Experiments

Frozen before any formal trajectory or analysis execution. This attempt runs the 38 runs defined
in params/experiment_params.json (identical file/hash as a004) with the a004-validated engine
(byte-identical src/physics3.py, ref3.py, engine3_c.py, common_t008.py) and evaluates them with
pre-registered thresholds in params/gates_layer2.json and src/analyze_layer2.py.

## Scope and fixed setup

- Physics and solver settings are copied unchanged from a004/Layer 1: h=0.025, lambda=0.12, rho=8,
  K=20000, Gamma=0.25, delta=0.2, mu=0.65, epsilon=0.005; Newton tolerance 1e-12; event max depth
  10; max 16 extra Newton bisections; screen min-step floor k_cell/2^20; scheme C local bounds
  pointwise at evaluated checkpoints (pre-step start, stage midpoint via row and analytic stage,
  endpoint) with rejection by bisection and no z clipping and no rejected candidate in the ledger.
- 30 formal runs = 10 cases x 3 grids (g1 3.125e-4/lims .2,.2,2.5e-3; g2 1.5625e-4/.1,.1,1.25e-3;
  g3 7.8125e-5/.05,.05,6.25e-4) and 8 invariance runs (grid 1, T_inv=0.0025).
- Each run stores raw substeps, trajectory, nominal states, cells, rejected candidates, per-pair
  events JSON (pre/stage/post states, simultaneous pairs, split/Newton/screen context),
  Newton failure and split logs, and summary JSON. All writes exclusive.
- No author paper or author physical code is modified; author code is not used as an oracle here.

## Run-level numeric gates (all runs, all groups; run_numeric in gates_layer2.json)

A run's numeric pass requires: COMPLETED with no failure; max scaled Newton residual <= 1e-12
(also checked <=1e-8 manuscript level); per-substep normalized energy residual
max(|R_disc|, |delta_E - ledger|)/(1+work_scale) <= 1e-10 on substeps CSV; cumulative normalized
energy gap |E_end-E_start - ledger|/(1+total_abs_work) <= 1e-10; pairing residuals
(dg_work_pair_resid, damp_power_resid, dw_work_err) <= 1e-12 abs; net stage force norm and
torque norm (from substeps) <= 1e-8 abs; P_proj == 0; momentum drift from initial <= 1e-6 times
P_scale with P_scale = max(|P0|, m sum_i |v_i0|, m*0.01) (absolute floor when initial P=0);
angular momentum drift <= 1e-6 times L_scale with L_scale = max(|L0|, sum_i(m |x_i0-cm||v_i0| +
I|w_i0|), m*h*max(v_char,0.01), I) (absolute floor when initial L=0 and zero center speed);
local screen compliance k*omega_loc <= lim_omega*(1+1e-12), k*lambda_loc <= lim_lambda*(1+1e-12),
pred and actual relative motion <= lim_rel_motion*(1+1e-12); z_abs_max < 1.0; min pair distance
>= 0.035; D_resp, D_cn, D_ct >= 0; max nf depth attempted and accepted and failed bisections
recorded.

## Trajectory convergence gates (all 10 formal cases)

For each case compare nominal grid-cell states at exact common g1 cell-boundary times (no
interpolation, tolerance 1e-10 s). D12 = RMS over times/components g1 vs g2, D23 = RMS g2 vs g3
restricted to the same g1 times. For each field x,v,w,z: pass if (D23 < D12 or D12 <= floor[f])
AND D23 <= finest_tol[f], with floors x 1e-13, v 1e-12, w 1e-10, z 1e-12 and finest_tol
x 1e-5 m, v 1e-3 m/s, w 1e-2 1/s, z 1e-5. Convergence is required independently of the energy
ledger. RMS and max differences are saved in data/convergence.csv.

## Symmetry gates

EXP2 each grid: max |x_B(t)| <= 1e-10 m, max |v_B(t)| <= 1e-9 m/s (B initial rest at origin, not
forced); mirror residuals A vs reflected C <= 1e-9 m in x, 1e-8 m/s in v, 1e-7 in w (axial
pseudovector reflection), 1e-9 in z; equal counts of contact entries and exits for pairs 01 and
12 with each count >=1; first entry time bracket mid difference <= 1e-6 s.
EXP4 each grid: max side-length spread <= 1e-9 m, max z spread <= 1e-9, max COM position <=
1e-10 m, max COM velocity <= 1e-9 m/s, all three pair contact entries >=1, all three entry
bracket times within 1e-6 s, at least one substep with all three pairs compressed.
EXP7 each grid: transformed a_in state (swap labels 0<->2 and reflect x, velocities, axial spins)
matches c_in_mirror within x 1e-8, v 1e-7, w 1e-6, z 1e-8; each of a_in and c_in_mirror shows
nonzero B velocity max >= 1e-9 m/s; report a_out B velocity sign relation.

## Coverage gates (must actually realize multi-contact behavior)

EXP1 each grid: pairs 02 and 12 have zero contact/cutoff events and min q > 1.2 at all accepted
state checks; pair 01 has >=1 contact entry and >=1 exit. Also compare against T007 a004 scheme C
two-particle reference at the same grid: final A,B state differences <= x 1e-5 m, v 1e-3 m/s,
w 1e-2 1/s, z 1e-5; contact entry/exit counts equal to T007 n_cross_q1_down/up.
Same-step implementation consistency: one fixed step k=1e-5 from enter and drive_near initial
states, solve particles 0,1 both with unmodified T006 dg_solver.attempt_substep (two-particle)
and physics3.attempt_substep3 with distant third particle; both accepted; A,B differences
<= x 1e-8 m, v 1e-7 m/s, w 1e-6 1/s, z 1e-8.
EXP3 each grid: pair 01 contact entries >=1 and pair 12 contact entries >=1; first 01 entry time
< first 12 entry time; zero pair 02 contact/cutoff events.
EXP5 each grid: max simultaneous compressed pairs >=2, >=2 pairs with nonzero friction
dissipation steps, max spin >=1e-6, nonzero tangential slip and D_ct recorded.
EXP6 each grid: at least one contact transition (entry or exit) occurs; final z spread >=1e-3;
per-particle signed drive work totals, per-particle positive/negative work sums, and aggregate
step-level positive/negative sums all finite and reported (both accounting conventions).
EXP7 coverage listed above; base EXP2 run also used for comparison.

## Invariance gates (grid 1, T_inv=0.0025)

Compare at all 9 nominal cell times after mapping labels back to baseline exp5 g1 truncated at
T_inv: all six particle permutations, reverse pair accumulation order, and rigid rotation plus
translation (matrix/vector in experiment_params.json). Pass requires max abs x diff <=1e-9 m,
v <=1e-7 m/s, w <=1e-5 1/s, z <=1e-9; each cumulative energy term W_drive, D_resp, D_contact_n,
D_contact_t, delta_E_sum difference <= 1e-14 + 1e-6*|baseline|; event key multiset (mapped pair
id, event type) identical and matched event t_est differences <=1e-5 s.

## Cost, failure and overall flags

Cost table compares exp1 enter/drive_near runs vs T007 a004 scheme C summaries (wall, process,
solve calls, substeps, Newton iterations, Newton failures, max nf attempted); A/B not rerun.
Overall Layer 2 pass = all 38 runs numeric pass AND all 10 convergence cases pass AND all symmetry
checks pass AND all coverage checks pass AND same-step checks pass AND T007 reference checks pass
AND all 8 invariance checks pass. Any failed gate is reported, not relaxed; failed attempts are
sealed with logs and a fresh attempt is required for any algorithmic/test change. Analysis writes
data/analysis_summary.json and the CSV tables; runner logs and all run files are preserved.
