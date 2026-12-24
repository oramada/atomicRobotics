# T008 a004 Pre-Registration - Layer 2 Three-Particle Scheme-C Engine Validation

This attempt ONLY validates the new three-particle trajectory engine and the pre-registered
Layer 2 experiment parameter set through unit and smoke tests. No formal trajectory result from
this attempt is used for scientific conclusions; formal runs are a later attempt using the same
frozen physics core and experiment parameters.

## Frozen code and parameters

- src/common_t008.py (to_native converts numpy float/bool subclasses to plain Python types)
- src/physics3.py (21-unknown three-particle implicit midpoint / pairwise discrete-gradient core,
  unchanged from Layer 1 PASS a003)
- src/ref3.py (independent pure-Python reference, unchanged)
- src/engine3_c.py (three-particle scheme-C engine: pre-screen analytic local bounds, solve,
  command kink split, contact/cutoff switch split, post-screen analytic local bounds, commit;
  per-pair events; max_nf_depth_attempted updated at every candidate interval entry)
- src/experiment_defs.py (deterministic builder of experiment_params.json)
- params/experiment_params.json (18 cases, 30 formal runs = 10 cases x 3 grids, 8 invariance runs)
- src/test_a004.py (unit and regression tests)

All files ASCII, compiled, frozen by data/code_hashes.json and code_snapshot/ before execution.
Formal Layer 2 runs are pre-registered in a later attempt after these tests pass; the experiment
case definitions and grids are frozen in experiment_params.json now, before any trajectory.

## Pre-registered experiment set (exact states in params/experiment_params.json)

Grids (same as T007 scheme C): g1 k_max=3.125e-4 lim_omega=lim_lambda=0.2 lim_rel_motion=2.5e-3;
g2 k_max=1.5625e-4 lims 0.1/0.1/1.25e-3; g3 k_max=7.8125e-5 lims 0.05/0.05/6.25e-4. Control
period 0.01 is 32/64/128 k_max; every formal T is an integer multiple of every k_max.

1. exp1_enter, exp1_drive_near: T006/T007 representative two-particle states enter (T=0.06) and
   drive_near (T=0.4, ramp-hold u_max=0.2 slew=4 kink=0.05) on particles 0,1; particle 2 placed
   about 0.5 m away, at rest, zero z, same material as particle 0. Coverage requires zero contact
   and cutoff events and pair distance to particle 2 remaining above 1.2*(r_i+r_j) for all time.
2. exp2_symmetric_squeeze: x=(-0.053,0),(0,0),(0.053,0); v=(+0.15,0,0),0,(-0.15,0,0); uniform
   c=[0.5,0.8,1.5,2.0], gamma=1, u=0, T=0.08. Symmetric A -> B <- C collision.
3. exp3_sequential_collision: x0=(-0.064,0,0), x1=0, x2=(+0.064,0,0); v0=(+0.4,0,0), v1=v2=0;
   uniform material; u=0; T=0.08.
4. exp4_triangle_contraction: equilateral triangle side 0.062, zero centroid, initial velocities
   of magnitude 0.15 pointing to centroid (equations in experiment_defs.py); uniform material;
   u=0; T=0.08.
5. exp5_friction_spin: a003 registered state multi_contact_3d (all three pairs compressed, 3D
   non-collinear positions, nonzero velocities/spins/z, heterogeneous material), u=0.15 const,
   T=0.005.
6. exp6_broadcast_drive: x0=(-0.05025,0,0), x2=(0.0504,0.003,0), rest zero; c rows
   [[0.5,1.0,0.5,1.0],[0.5,0.5,2.0,2.0],[0.5,0.5,1.0,1.0]], gamma=[1.0,0.5,1.0]; ramp_hold u_max=0.6
   slew=6 kink=0.1 (|u|<=1, |udot|<=8), T=0.2. Pair 01 starts at q=1.005 just inside cohesive zone
   so differential dilation can create/destroy contact.
7. exp7_a_in, exp7_c_in_mirror, exp7_a_out: EXP2 geometry/horizon T=0.04 with perturbation
   eps=1e-8 m: x0 += eps; x2 -= eps (exact spatial mirror of a_in); x0 -= eps (opposite sign).
8. Invariance runs (grid 1, T=0.0025, same material/drive as exp5 identity):
   six particle permutations of the exp5 state (identity is included; formal exp5 g1 truncated at
   0.0025 serves as the identity baseline for comparison), reverse pair accumulation order
   (PAIRS_REV), and a rigid rotation about axis (1,2,3) by 0.7 rad plus translation
   (0.3,-0.7,1.2) applied to x, v, w (matrix stored in params).

## Unit and regression test gates (all must pass in a004)

- ASCII and compile checks; experiment_params legality (states, material ranges, u bounds, T
  integer multiples, 18 cases, 30 formal + 8 invariance runs).
- u_fn ramp-hold values; event classification directions for contact/cutoff entry/exit/excursion.
- One-cell engine smoke on a copy of exp2: COMPLETED, all raw files written, no `np.float64(`
  text in CSV, Newton residual <=1e-12, local k*omega <= lim, k*lambda <= lim, normalized ledger
  identity gap <=1e-10.
- Regression test for corrected depth statistics: a solver stub that fails once then delegates
  must yield max_nf_depth_attempted=1, max_nf_depth_accepted=1, n_newton_bisect_splits=1,
  max_nf_depth_failed_candidate=0; an always-failing stub must yield FAILED with
  numerical_fault_newton_after_16_extra_bisections, max_nf_depth_attempted=16,
  max_nf_depth_accepted=0, n_newton_bisect_splits=16, n_newton_fail_candidates=17.
- Pre-screen bisection floor test with tiny limits must fault with
  local_screen_fault_at_min_substep, max_scr_depth_attempted=20, zero solve calls.
- Newton tolerance guard and non-integer T guard raise errors.

## Failure rule

If any test fails, a004 is sealed with logs and a ledger FAIL; fixes occur in a new attempt. No
frozen file is edited in place.
