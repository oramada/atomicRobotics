# T010 a010 summary: Layer-1 validation v2 (PASSED, 300/300)

Pre-registration: sha256 e022da753b88a583abfad30314ea9b5cb40635d42109f1e1abad15c0da3f1739.
Harness: src/test_layer1.py sha256 602e762107cc34040d785406688d1c8edf7025901c530cc34079055706f92b44.
Solver unchanged from a009: physicsN.py f25932a6..., engineN.py 51a020ec...,
params4p.json 01e57338....
Changes vs a009 (harness only): loss = dc_n + dc_t; fourth-particle z compared
with the exact isolated response z_iso(t) (rel <= 1e-8); exit code 1 on failure;
accepted row value 1.0. Note: labels copied inside the harness still print the
attempt string "a009" (l1_summary.json attempt field and run labels
a009_L1d_N4 / a009_L1d_N3fresh); the attempt directory is a010.

Result: L1_DONE checks 300 failed 0; EXIT 0.

## Layer-1 results

L1a static (SQ and SQ2) vs author material.internal(): potential, force,
moment, grad, drive, rate, loss, power and pair decomposition rel diff
<= 5.9e-16 (loss exactly 0.0 on SQ, 4.1e-16 on SQ2); dissipation pieces
non-negative; FD h=1e-7: force_x 5.6e-11 / 4.1e-11, grad_z 4.2e-9 / 5.8e-9.

L1b bounds on 50 seeded random 4-particle states: worst omega_full/omega_loc
= 1.0000000000000002 (gate <= 1+1e-10); worst rho(D^-1 Hzz)/lambda_loc = 1.0;
all particles have 3 neighbors; incident sums exact; mechanical Hessian vs FD
rel 2.79e-11.

L1c single-step conservation (SQ, SQ2, Q5_init; k=1.5625e-4 and k/8): 84/84
pass. Worst |sum F|/F_scale 1.2e-16, |sum torque|/T_scale 1.0e-16, dg residual
/work 1.6e-14, damp power residual/work 1e-16, ledger gap/work 1.6e-14,
D_resp/D_cn/D_ct >= 0, pair sums equal totals, Newton residual <= 1e-12.
Forward vs reversed pair order (SQ2): all 9 rows rel <= 4.0e-14.

L1d degeneracy: single step N4 vs physics3 on first three particles:
x 6.8e-21, v 2.8e-16, w 6.2e-15, z 8.7e-16; fourth x/v/w exactly 0 and
z rel error vs z_iso(k) 3.535e-10. 5 ms G3 runs: N4 COMPLETED 125 substeps
7.24 s; fresh 3-particle COMPLETED 125 substeps 3.02 s; 65 identical nominal
times. N4 first three vs fresh 3-particle and vs sealed T009 a002
p1_exp5_g3: plain/TW RMS x 1.17e-16, v 6.9e-14, w 2.3e-13, z 8.4e-15; fresh
3-particle vs sealed exactly 0.0. Fourth displacement 0.0, |v|,|w| 0.0 and
z final rel error vs z_iso(0.005) 2.350e-10.

All Layer-1 gates pass; Layer-2 motion may start.
