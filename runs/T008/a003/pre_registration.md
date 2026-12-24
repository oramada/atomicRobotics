# T008 a003 Pre-Registration - Layer 1 Static Algebra and Single-Step Verification

Frozen before any execution of layer1_checks.py or test_layer1.py. This attempt performs NO trajectory integration beyond single candidate substeps called directly from physics3.attempt_substep3. It must pass before any Layer 2 formal trajectory attempt.

## 1. Scope and read-only inputs

- Physics parameters fixed: h=0.025, lambda=0.12, rho=8, K=20000, Gamma=0.25, delta=0.2, mu=0.65, epsilon=0.005. m=rho*vol, vol=4*pi*h^3/3, I=0.4*m*h^2.
- Author cross-check source: Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/atomlab/material.py, used read-only and never as the sole oracle.
- Independent reference src/ref3.py is pure Python math, imports neither physics3 nor atomlab, and encodes manuscript lines 526-588 and 1167-1174 directly.
- Engine core src/physics3.py implements the 21-unknown three-particle implicit midpoint / pairwise discrete-gradient residual of the T008 proposal (ledger E000238).

## 2. States

Three legal pre-registered three-particle states in params/layer1_params.json: multi_contact_3d (all three pairs in compression q<1, nonzero 3D velocities and spins, u=0.15), cohesive_3pair (all three pairs in 1<q<1.2 cohesive range, u=0.1), mixed_three_regimes (one compressed pair, one cohesive pair, one pair beyond cutoff, u=0.2). Every state has |z|<1, center separation above 1.4h=0.035 m, material coefficients inside manuscript ranges.

## 3. Checks and gates (all must pass for Layer 1 PASS)

A. Independent reference and author cross-check on all 3 states:
- Compare ref3 total potential against author material.internal energy: abs diff <= 1e-12*max(1,|U|).
- Compare ref3 per-particle force, moment, internal z-gradient, rate, drive, total loss against author material.internal arrays: componentwise max abs diff <= 1e-11*max(1,max_abs_ref_component).
- Compare per-pair contact loss sums: total loss equals sum of three pair losses within 1e-14 relative.
- Verify net internal force sum over 3 particles <= 1e-12 times sum of pair force magnitudes; net angular torque about origin including spin torques <= 1e-12 times torque scale; dissipative mechanical power + total contact loss <= 1e-12*max(1,loss).
- Verify multi_contact_3d actually has all three q<1, cohesive_3pair all three 1<q<1.2, mixed_three_regimes one each regime (coverage gate).

B. Potential gradient and discrete gradient:
- Central finite differences of total potential (ref3) on states multi_contact_3d and cohesive_3pair (inside smooth branches, |q-1|>=0.02 and |q-1.2|>=0.02) must match analytic conservative forces and analytic internal z-gradients: relative max error <= 1e-5 with steps dx=2.5e-7 m, dz=1e-5.
- One-sided analytic limits at q=1 and q=1.2 vs pair_scalars at q +/- 1e-9 must match expected limits in params/layer1_params.json within abs 1e-3. Central finite differences crossing these stiffness jumps are not used as errors.
- Discrete-gradient endpoint work identity for all three pairs across a finite perturbation of d and z on both smooth states: |g0*Delta d + g1*Delta z_i + g2*Delta z_j - (U_plus-U_minus)| <= 1e-14 + 1e-12*|Delta U|.

C. Single-step conservation and accounting (attempt_substep3 from multi_contact_3d and mixed_three_regimes at k=1e-4 and k=5e-5, u constant, dissipation enabled):
- candidate accepted and newton_scaled_resid <= 1e-12;
- net stage internal force norm <= 1e-12 * force_scale and net stage torque including spin <= 1e-12 * torque_scale;
- every pair D_cn>=0, D_ct>=0, total D_resp>=0; D_contact_total equals sum over 3 pairs; author loss at stage equals (D_contact_total/k) within 1e-11 relative;
- pairing residuals dg_work_pair_resid, damp_power_resid, dw_work_err <= 1e-16 absolute (and finite);
- R_disc <= 1e-14 absolute and normalized energy residual max(|R_disc|, |delta_E-(W_drive-D_resp-D_contact)|)/(1+work_scale) <= 1e-10;
- dP_norm <= 1e-12 absolute and dL_norm <= 1e-12 absolute on the single step;
- per-step delta_E equals E_post-E_pre from independent node_quantities3 within 1e-14.

D. Static bound cross-check (support for Layer 2, not replacing full matrix check in a future attempt): for each of the 3 states verify analytic_bounds3 omega_loc^2 and lambda_loc are finite positive and equal to the block-row formula recomputed independently in ref3-style scalar arithmetic within 1e-12 relative. (Full random-state 9x9 and 3x3 Hessian matrix norm verification is performed as part of a003 checks too via independent finite-difference Hessian construction; see layer1_checks implementation: 200 fixed deterministic legal random states plus the 3 registered states, checking ||M^-1/2 H_mech M^-1/2||_2 <= omega_loc^2 and spectral radius of D_z^-1 Hzz <= lambda_loc, tolerance 1+1e-10 relative.)

## 4. Failure and sealing rules

If any gate fails, layer1_checks exits non-zero, the attempt is sealed with its logs, ledger FAIL is recorded, and no Layer 2 formal run is started until a fresh attempt fixes the defect without changing the physics or relaxing these gates. Outputs use exclusive 'x' creation inside runs/T008/a003. Code files are frozen by data/code_hashes.json and code_snapshot/ before execution. SHA256SUMS.txt is generated last excluding itself and verified in memory.

## 5. Change log relative to failed attempt a002

a002 executed the identical physics, states and gates but failed at the final JSON serialization
because numpy scalars were passed to json.dumps. a003 changes only the IO layer and wording:
- common_t008.to_native recursively converts numpy scalars/arrays to Python native types before
  JSON/CSV output.
- The section D code tolerance is set to 1+1e-10 to match this document exactly (a002 code used
  1+1e-9; observed a002 maxima were ratio_mech 1.0000000000000009 and ratio_resp 1.0, satisfying
  both; this is a tightening, not a relaxation).
- No physics parameter, state, solver setting or acceptance threshold was relaxed.
