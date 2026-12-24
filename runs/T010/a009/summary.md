# T010 a009 summary: Layer-1 validation (FAILED attempt, kept)

Frozen pre-registration: sha256 578037047960261cfceccea7ded9211ec55683269ce3d318bc4702bf470da6bc.
Script: src/test_layer1.py (sha256 6be041b556fe132b7ce3ec4a8b62697546d8416eea98643c5442f1af992f17e8).
Run: 14 s, 300 checks, 4 failed: FAIL static loss_signed (SQ, SQ2),
FAIL degen single_step_fourth_inert_z, FAIL degen fourth_zero_z.
Harness exited 0 despite failures (its main() returned 0 unconditionally), which
contradicts the pre-registered "exit 0 only if all pass"; a defect of the test
harness, not of the solver.

## Evidence that passed (all other 296 checks)

- L1a static vs author material.internal(): potential, force, moment, grad, drive,
  rate, power relative diffs <= 5.9e-16 on SQ and SQ2; self + six pair potential
  decomposition 1.5e-16 / 1.7e-16; normal and tangential dissipation >= 0;
  central-difference checks h=1e-7: force_x 5.6e-11 (SQ) 4.1e-11 (SQ2),
  grad_z 4.2e-9 / 5.8e-9 (threshold 1e-6).
- L1b 50 seeded random 4-particle states: worst omega_full/omega_loc =
  1.0000000000000002 (gate <= 1+1e-10), worst rho(D^-1 Hzz)/lambda_loc = 1.0;
  each particle has exactly 3 neighbors, incident sums re-derived exactly;
  mechanical Hessian vs finite differences rel 2.79e-11.
- L1c single steps (SQ, SQ2, Q5_init at k=1.5625e-4 and k/8): all 84 checks pass.
  |sum F|/F_scale <= 1.2e-16, |sum torque|/T_scale <= 1.0e-16, dg residual/work
  <= 1.6e-14, damp power residual/work <= 1e-16, ledger gap/work <= 1.6e-14,
  D_resp/D_cn/D_ct >= 0, pair sums equal totals, Newton residual <= 1e-12.
- L1c forward vs reversed pair order on SQ2 single step: all 9 rows rel diff
  <= 4.0e-14.
- L1d degeneracy single step (N4 vs physics3 on first three): x 6.8e-21,
  v 2.8e-16, w 6.2e-15, z 8.7e-16 (threshold 1e-10); fourth particle x, v, w
  exactly 0.
- L1d 5 ms G3 runs: deg_n4 COMPLETED 125 substeps 8.41 s; deg_n3fresh COMPLETED
  125 substeps 3.68 s; nominal times identical (65 nodes). First three particles
  N4 vs fresh 3-particle engine3_c: plain/TW RMS x 1.17e-16, v 6.9e-14,
  w 2.3e-13, z 8.4e-15. N4 vs sealed T009 a002 p1_exp5_g3: plain/TW RMS
  x 1.17e-16, v 6.9e-14, w 2.3e-13, z 8.4e-15; fresh 3-particle vs sealed:
  exactly 0.0 for all four fields. Fourth displacement 0.0.

## The two failures and their diagnosis

1) loss_signed (SQ rel 1.38e-2, SQ2 rel 1.52e-2). The test compared
   dc_t - dc_n with author loss. Author loss = sum(slip . damp) = normal term +
   tangential term, both non-negative dissipated powers; our stored quantities
   dc_n_pow and dc_t_pow are the same two non-negative powers. An in-memory
   recomputation (no file written) gives dc_n + dc_t = 0.5203748078132805 vs
   author loss 0.5203748078132805 on SQ (rel 0.0) and 0.5353205043654568 vs
   0.535320504365457 on SQ2 (rel 4.15e-16). The formula in the test was a
   decomposition typo; force, moment, rate, drive, power, grad and potential
   already matched at machine precision.

2) single_step_fourth_inert_z (7.812245695e-6) and fourth_zero_z
   (4.989597787e-4). The pre-registration assumed the fourth isolated particle's
   internal state z stays 0 under the uniform broadcast u=0.15. In the author
   model (material.internal, response) an isolated particle still obeys
   dz/dt = (vol*chi*gamma*u - vol*kappa*z)/(vol*eta), exact solution
   z_iso(t) = chi*gamma*u/kappa * (1 - exp(-kappa*t/eta)). With chi=0.8, gamma=1,
   u=0.15, kappa=1, eta=1.2: z_iso(7.8125e-5) = 7.812245692e-6 (observed
   7.812245695e-6, rel 3.5e-10) and z_iso(0.005) = 4.989597786e-4 (observed
   4.989597787e-4, rel 2.3e-10). The fourth particle has no neighbors inside the
   interaction range, its x, v, w stay exactly 0, and the first three particles
   are unaffected (RMS above). The expectation of an inert z was wrong; the
   observed z is the exact isolated response of the author kernel.

## Consequence

a009 is sealed as FAILED and preserved; no Layer-2 motion was started. A new
attempt a010 repeats Layer 1 with harness-only corrections: loss compared as
dc_n + dc_t; inert-z expectation replaced by comparison against the exact
isolated response z_iso(t) (relative <= 1e-8); exit code 1 when any check fails;
the placeholder "accepted" row filled with value 1.0. Solver, physics,
parameters, grids, cases, gates and limits are unchanged.
