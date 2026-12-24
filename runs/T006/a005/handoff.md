# T006 English Handoff - D-Law Two-Particle Time Integration and Contact Energy Audit

Program label: Two-particle time integration diagnostic program (pairwise discrete energy gradient); NOT a production solver

## Question

In a minimal two-material-point system under law D (dilation) with no gravity, walls, moving boundaries or scene, after coupling translation, spin and internal response state (x, v, omega, z) to the manuscript's time-integration format, do momentum and energy accounting remain correct before and across contact, and do trajectory discrepancies decrease with timestep refinement? This is a diagnostic audit, NOT a production-solver or robot-mission validation.

## Source

- Manuscript `protocol/Atomic_Robot_Mechanism_Discovery.tex` (read-only, sha256 7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14): mass/inertia line 489 (`v_h = 4*pi*h^3/3`, `m = rho*v_h = 5.2359877559829892e-04`, `I = 2*m*h^2/5 = 1.3089969389957476e-07`, constant despite shell radius `r = h*exp(lambda*z)` change); material ranges line 491; D law lines 526-539 (C1 potential, core fault `d < 1.4*h = 0.035`); contact lines 543-570 (common point, slip, normal damping only `q<1` with `w_n<0`, friction load `N_ij = K h^3[-A'(q)]/s` continuous at `q=1`, internal `mu = .65`, Proposition `-f_d . w = -D_c <= 0`); drive and flow lines 573-589; discrete gradient lines 1156-1170 and discrete energy audit lines 1171-1189; time grids and tolerances lines 1190-1193.
- Author kernel `atomlab/material.py` (sha256 `7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c`), `substrates.py` (sha256 `ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b`), `protocol.json` (sha256 `8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf`). Author code contains no coupled integrator and was never modified.
- Carried review conclusions: `/s` IS present in `material.py` line 41 (E000110, missing-/s claim withdrawn); T004 saturation `Spush` does not isolate discrete projection dissipation (E000111); T005 verified instantaneous fixed-state contact only (E000128, E000133), not time integration; internal contact `mu = .65` vs world friction on scenery already explicit at line 555 (E000131).
- Environment: Python 3.13.14, NumPy 2.3.5, SciPy 1.17.0 (locked venv `runs/T002/a003/.venv/Scripts/python.exe`, invoked with `-B`; no dependencies installed, no git commit/push).

## Method

- Pairwise discrete energy gradient + midpoint equations solved directly on 14 unknowns (full equations in `source_correspondence.md` section 5 and `pre_registration.md`). Never RK4 or explicit Euler. Independent stdlib reference (`src/ref_pair.py` and pure-math helpers in `layer1_checks.py`) computes expected potentials and contact algebra without calling author functions for expected values.
- Mass and spin inertia held constant at `m = rho*v_h`, `I = 0.4*m*h^2` for all steps. Main solver never clips `z`; reaching `abs(z) >= 1` aborts the run as failed, and `xi` projection work `P_proj` is recorded as exactly `0.0`.
- Event handling on a fixed nominal control clock: recursive equal-halving subdivision when `(q<1)` or `(q>=1+delta)` booleans disagree among `q_pre, q_stage, q_post`, or at exact command kinks. At maximum depth `10` (`k_min = dt_nom/2^10`), a converged still-straddling substep is accepted as a true discrete minimal event bracket (`termination_reason = bracketed_to_min_substep_accepted`) with full event log; no state interpolation and no frozen neighbor list (2-particle pair always evaluated analytically). Newton failure, core separation `< 0.035` m or `abs(z) >= 1` aborts that run immediately with partial CSVs preserved; other pre-registered runs still execute unchanged for comparison (frozen stop rule).
- Three strictly separated result classes are reported: (i) nonlinear solve precision (`max scaled Newton residual`, max iterations), (ii) discrete energy identity and pairing residuals (per substep and integrated over run against `1 + total_abs_work`, with manuscript `1e-3` also reported alongside stricter task gate `1e-10`), and (iii) trajectory self-convergence across halved nominal grids on common coarse nodes without interpolation (plus exact analytic check on `free`).
- All expected hashes of executable code, params and docs were frozen in `data/code_hashes.json` (sha256 `ad4e1691025513b39e1f1e609e161413a57fe945dc8452abd6a439cc879b2766`) and `code_snapshot/` and recorded in ledger BEFORE running Layer 1 or any trajectory.

## Expected vs observed

Frozen pre-registration predicted (before any Layer 1 numeric run or trajectory):
1. Layer 1 discrete work and power gates all pass at roundoff scale and limit error decreases strictly across the 4 pre-registered scales. Observed: ALL PASS (159/159). Max inner-work error 5.4210e-20, max Cartesian+z work error 2.1684e-19.
2. All 24 trajectories avoid saturation (`abs(z) <= 0.98`) and core fault (`d >= 0.04` vs core threshold `0.035`), obey local screens, conserve linear and total angular momentum (`< 1e-6` relative drift), and satisfy discrete energy identity to `< 1e-10` relative to `1 + total_abs_work` (well inside manuscript `1e-3`). Observed: all runs completed = False, all run gates pass = False (571/579 gate checks).
3. Trajectory RMS position and z differences on common coarse nodes shrink with halving per frozen rule for all 8 cases. Observed: all convergence pass = False (per case: {'free': True, 'cons_ctrl': True, 'norm_app': True, 'tan_spin': True, 'enter': True, 'exit': True, 'drive_far': True, 'drive_near': False}). Free fine-grid exact max errors: pos 3.5250e-15, z 1.7971e-08.
4. Initial-contact and cross-contact groups each meet their specific physical and event-localization gates. Observed: already-contact group pass = True, cross-event group pass = True.

Overall frozen all_pass = False. Static pre-screen rationale (no trajectory integration used to choose bounds): all 8 initial states came with analytic or energy-sublevel grid enclosures `min d >= 0.04575` (ratio `>= 1.307` over `1.4*h`) and `max abs(z) <= 0.7197`, far inside `0.035` core fault and `0.98` saturation; driven cases include a rigorous Cauchy-Schwarz bound on total drive work combined with a 3D potential-sublevel scan (full derivation and numbers in `params/cases.json` field `static_enclosure` and `pre_registration.md`).

Layer 1 summary:
| Layer 1 metric | value |
| --- | --- |
| all_pass | True |
| gates passed | 159 / 159 |
| max inner work error | 5.4210e-20 |
| max Cartesian+z work error | 2.1684e-19 |
| max n_bar identity error | 8.6736e-18 |
| max action-reaction error | 0.0000e+00 |
| max central direction error | 1.8474e-16 |
| max stage power pairing error | 1.7347e-18 |
| max author contact force diff | 1.3986e-17 |
| max author loss diff | 1.3010e-18 |
| limit sequence errors (scales 1, 0.1, 0.01, 0.001) | 6.493e-05, 6.499e-07, 6.499e-09, 6.498e-11 |
| limit ratio last/first | 1.0008e-06 |

Per-run domain, momentum and energy-identity table:
| case | dt_nom | status | substeps | splits | min d (m) | min q | max abs z | norm E resid rel | max sub R_disc | P drift rel | L drift rel | run gates |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| free | 1.000e-02 | COMPLETED | 100 | 0 | 4.0125e-01 | 8.0000e+00 | 1.5000e-01 | 8.220e-17 | 1.60e-17 | 0.00e+00 | 3.08e-15 | PASS |
| free | 5.000e-03 | COMPLETED | 200 | 0 | 4.0125e-01 | 8.0000e+00 | 1.5000e-01 | 3.812e-17 | 6.91e-18 | 0.00e+00 | 1.34e-15 | PASS |
| free | 2.500e-03 | COMPLETED | 400 | 0 | 4.0125e-01 | 8.0000e+00 | 1.5000e-01 | 1.049e-17 | 3.86e-18 | 0.00e+00 | 3.03e-15 | PASS |
| cons_ctrl | 1.250e-04 | COMPLETED | 680 | 40 | 4.9628e-02 | 9.9271e-01 | 2.7789e-03 | 1.011e-16 | 1.99e-17 | 1.76e-12 | 1.23e-12 | PASS |
| cons_ctrl | 6.250e-05 | COMPLETED | 1320 | 40 | 4.9628e-02 | 9.9271e-01 | 2.7789e-03 | 6.174e-17 | 2.09e-17 | 2.49e-12 | 2.56e-12 | PASS |
| cons_ctrl | 3.125e-05 | COMPLETED | 2600 | 40 | 4.9628e-02 | 9.9271e-01 | 2.7789e-03 | 7.609e-17 | 2.91e-17 | 2.60e-12 | 2.83e-12 | PASS |
| norm_app | 1.250e-04 | COMPLETED | 530 | 50 | 4.9410e-02 | 9.8834e-01 | 3.5974e-03 | 6.204e-17 | 3.84e-17 | 7.66e-13 | 1.50e-12 | PASS |
| norm_app | 6.250e-05 | COMPLETED | 1010 | 50 | 4.9410e-02 | 9.8834e-01 | 3.5972e-03 | 3.229e-17 | 3.80e-17 | 1.59e-12 | 3.16e-12 | PASS |
| norm_app | 3.125e-05 | COMPLETED | 1970 | 50 | 4.9410e-02 | 9.8834e-01 | 3.5971e-03 | 7.975e-17 | 4.28e-17 | 1.44e-12 | 4.06e-12 | PASS |
| tan_spin | 1.250e-04 | COMPLETED | 410 | 10 | 4.9482e-02 | 9.8971e-01 | 2.6296e-03 | 3.020e-17 | 3.54e-17 | 2.71e-12 | 7.75e-13 | PASS |
| tan_spin | 6.250e-05 | COMPLETED | 810 | 10 | 4.9482e-02 | 9.8971e-01 | 2.6295e-03 | 9.711e-17 | 4.05e-17 | 7.56e-12 | 2.05e-12 | PASS |
| tan_spin | 3.125e-05 | COMPLETED | 1610 | 10 | 4.9482e-02 | 9.8971e-01 | 2.6295e-03 | 5.254e-16 | 4.09e-17 | 4.21e-12 | 1.78e-12 | PASS |
| enter | 1.250e-04 | COMPLETED | 510 | 30 | 4.9464e-02 | 9.8935e-01 | 2.8657e-03 | 1.444e-16 | 9.49e-17 | 3.48e-12 | 2.67e-12 | PASS |
| enter | 6.250e-05 | COMPLETED | 990 | 30 | 4.9464e-02 | 9.8935e-01 | 2.8648e-03 | 1.769e-16 | 9.28e-17 | 7.02e-12 | 8.28e-12 | PASS |
| enter | 3.125e-05 | COMPLETED | 1950 | 30 | 4.9464e-02 | 9.8935e-01 | 2.8647e-03 | 6.303e-16 | 9.93e-17 | 4.24e-12 | 7.72e-12 | PASS |
| exit | 1.250e-04 | COMPLETED | 420 | 20 | 4.9500e-02 | 9.9000e-01 | 9.2854e-04 | 9.858e-17 | 7.23e-17 | 2.80e-12 | 4.85e-12 | PASS |
| exit | 6.250e-05 | COMPLETED | 820 | 20 | 4.9500e-02 | 9.9000e-01 | 9.2858e-04 | 3.467e-16 | 6.77e-17 | 3.64e-12 | 3.51e-12 | PASS |
| exit | 3.125e-05 | COMPLETED | 1620 | 20 | 4.9500e-02 | 9.9000e-01 | 9.2860e-04 | 1.279e-16 | 6.70e-17 | 6.41e-12 | 7.46e-12 | PASS |
| drive_far | 4.000e-03 | COMPLETED | 200 | 0 | 7.5091e-02 | 1.5000e+00 | 5.2475e-02 | 2.786e-17 | 6.04e-18 | 0.00e+00 | 3.21e-15 | FAIL |
| drive_far | 2.000e-03 | COMPLETED | 400 | 0 | 7.5091e-02 | 1.5000e+00 | 5.2475e-02 | 2.099e-17 | 3.19e-18 | 0.00e+00 | 5.06e-15 | FAIL |
| drive_far | 1.000e-03 | COMPLETED | 800 | 0 | 7.5091e-02 | 1.5000e+00 | 5.2475e-02 | 1.006e-17 | 1.70e-18 | 0.00e+00 | 1.17e-14 | FAIL |
| drive_near | 1.000e-03 | FAILED | 17 | 0 | 5.0124e-02 | 1.0023e+00 | 1.7358e-03 | 3.236e-19 | 2.04e-19 | 4.89e-16 | 6.03e-16 | FAIL |
| drive_near | 5.000e-04 | FAILED | 588 | 105 | 4.9793e-02 | 9.9578e-01 | 2.1642e-02 | 2.656e-18 | 1.50e-17 | 1.61e-13 | 1.87e-13 | FAIL |
| drive_near | 2.500e-04 | FAILED | 471 | 40 | 4.9795e-02 | 9.9579e-01 | 9.9346e-03 | 2.477e-17 | 9.22e-18 | 1.27e-13 | 6.71e-13 | FAIL |

Per-run energy ledger components (Joules):
| case | dt_nom | Delta E endpoints | W_drive | D_resp | D_contact_n | D_contact_t | aux cont quad diff | q1 up | q1 down | cutoff crossings |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| free | 1.000e-02 | -1.0865e-06 | 0.0000e+00 | 1.0865e-06 | 0.0000e+00 | 0.0000e+00 | 1.665e-11 | 0 | 0 | 0 |
| free | 5.000e-03 | -1.0865e-06 | 0.0000e+00 | 1.0865e-06 | 0.0000e+00 | 0.0000e+00 | 4.161e-12 | 0 | 0 | 0 |
| free | 2.500e-03 | -1.0865e-06 | 0.0000e+00 | 1.0865e-06 | 0.0000e+00 | 0.0000e+00 | 1.040e-12 | 0 | 0 | 0 |
| cons_ctrl | 1.250e-04 | -1.4345e-06 | 0.0000e+00 | 1.4345e-06 | 0.0000e+00 | 0.0000e+00 | n/a | 2 | 2 | 0 |
| cons_ctrl | 6.250e-05 | -1.4355e-06 | 0.0000e+00 | 1.4355e-06 | 0.0000e+00 | 0.0000e+00 | n/a | 2 | 2 | 0 |
| cons_ctrl | 3.125e-05 | -1.4358e-06 | 0.0000e+00 | 1.4358e-06 | 0.0000e+00 | 0.0000e+00 | n/a | 2 | 2 | 0 |
| norm_app | 1.250e-04 | -2.1227e-05 | 0.0000e+00 | 2.7072e-06 | 1.8520e-05 | 1.2915e-30 | 1.268e-06 | 3 | 2 | 0 |
| norm_app | 6.250e-05 | -2.1234e-05 | 0.0000e+00 | 2.7076e-06 | 1.8527e-05 | 3.1929e-30 | 2.960e-07 | 3 | 2 | 0 |
| norm_app | 3.125e-05 | -2.1236e-05 | 0.0000e+00 | 2.7078e-06 | 1.8528e-05 | 5.3561e-30 | -1.527e-07 | 3 | 2 | 0 |
| tan_spin | 1.250e-04 | -1.6926e-06 | 0.0000e+00 | 9.4528e-07 | 1.4179e-07 | 6.0552e-07 | 2.152e-07 | 1 | 0 | 0 |
| tan_spin | 6.250e-05 | -1.6962e-06 | 0.0000e+00 | 9.4590e-07 | 1.4475e-07 | 6.0551e-07 | 3.970e-08 | 1 | 0 | 0 |
| tan_spin | 3.125e-05 | -1.6971e-06 | 0.0000e+00 | 9.4606e-07 | 1.4549e-07 | 6.0551e-07 | 2.495e-09 | 1 | 0 | 0 |
| enter | 1.250e-04 | -2.8535e-05 | 0.0000e+00 | 1.4145e-06 | 2.6973e-05 | 1.4760e-07 | 1.172e-06 | 1 | 1 | 1 |
| enter | 6.250e-05 | -2.8551e-05 | 0.0000e+00 | 1.4151e-06 | 2.6989e-05 | 1.4762e-07 | -2.471e-07 | 1 | 1 | 1 |
| enter | 3.125e-05 | -2.8556e-05 | 0.0000e+00 | 1.4153e-06 | 2.6993e-05 | 1.4763e-07 | 4.345e-07 | 1 | 1 | 1 |
| exit | 1.250e-04 | -3.5260e-07 | 0.0000e+00 | 2.5784e-07 | 0.0000e+00 | 9.4760e-08 | 1.583e-07 | 1 | 0 | 1 |
| exit | 6.250e-05 | -3.5312e-07 | 0.0000e+00 | 2.5838e-07 | 0.0000e+00 | 9.4747e-08 | 2.719e-08 | 1 | 0 | 1 |
| exit | 3.125e-05 | -3.5326e-07 | 0.0000e+00 | 2.5852e-07 | 0.0000e+00 | 9.4743e-08 | 9.660e-10 | 1 | 0 | 1 |
| drive_far | 4.000e-03 | -1.8090e-07 | 4.4460e-07 | 6.2550e-07 | 0.0000e+00 | 0.0000e+00 | 5.767e-12 | 0 | 0 | 0 |
| drive_far | 2.000e-03 | -1.8090e-07 | 4.4460e-07 | 6.2550e-07 | 0.0000e+00 | 0.0000e+00 | 1.442e-12 | 0 | 0 | 0 |
| drive_far | 1.000e-03 | -1.8090e-07 | 4.4460e-07 | 6.2550e-07 | 0.0000e+00 | 0.0000e+00 | 3.604e-13 | 0 | 0 | 0 |
| drive_near | 1.000e-03 | -3.2670e-08 | 5.1527e-09 | 3.7823e-08 | 0.0000e+00 | 0.0000e+00 | n/a | 0 | 0 | 0 |
| drive_near | 5.000e-04 | -7.0852e-06 | 4.2792e-07 | 9.0567e-07 | 6.5906e-06 | 1.6847e-08 | n/a | 5 | 5 | 0 |
| drive_near | 2.500e-04 | -6.2328e-06 | 1.8275e-07 | 6.4406e-07 | 5.7546e-06 | 1.6862e-08 | n/a | 2 | 2 | 0 |

Convergence table (RMS on common coarse nominal nodes, no interpolation):
| case | pos D(c,m) | pos D(m,f) | z D(c,m) | z D(m,f) | v D(c,m) | v D(m,f) | ord pos | ord z | conv gate |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| free | 6.643e-16 | 1.467e-15 | 1.270e-07 | 3.174e-08 | 0.000e+00 | 0.000e+00 | n/a | 2.000 | PASS |
| cons_ctrl | 1.584e-07 | 4.013e-08 | 7.151e-07 | 1.804e-07 | 3.446e-05 | 8.697e-06 | 1.981 | 1.987 | PASS |
| norm_app | 2.181e-07 | 5.511e-08 | 1.348e-06 | 3.112e-07 | 6.038e-05 | 1.595e-05 | 1.985 | 2.115 | PASS |
| tan_spin | 2.653e-07 | 6.759e-08 | 1.934e-07 | 4.952e-08 | 6.611e-05 | 2.714e-05 | 1.973 | 1.965 | PASS |
| enter | 4.511e-07 | 1.123e-07 | 6.211e-07 | 9.822e-08 | 4.495e-05 | 8.271e-06 | 2.006 | 2.661 | PASS |
| exit | 4.433e-08 | 1.135e-08 | 4.890e-08 | 1.264e-08 | 6.197e-05 | 2.522e-05 | 1.966 | 1.952 | PASS |
| drive_far | 3.223e-16 | 3.230e-16 | 2.620e-07 | 6.550e-08 | 0.000e+00 | 0.000e+00 | n/a | 2.000 | PASS |
| drive_near | 1.000e+09 | 1.000e+09 | 1.000e+09 | 1.000e+09 | 1.000e+09 | 1.000e+09 | 0.000 | 0.000 | FAIL |

The six explicit delivery questions:
1. Which integration format was implemented? Implemented format: manuscript pairwise discrete energy gradient (lines 1156-1188) coupled to implicit midpoint updates in the 14 unknowns (v_bar0, v_bar1, omega_bar0, omega_bar1, z_bar0, z_bar1). Updates are x+ = x- + k*v_bar, v+ = 2*v_bar - v-, omega+ = 2*omega_bar - omega-, z+ = 2*z_bar - z-. The discrete gradient of U_pair in scalar arguments (d, z0, z1) uses physical metric W_m = diag(1/h^2, 1, 1), midpoint analytic gradient plus secant correction, continuous limit branch at den <= 1e-28, and unnormalized n_bar = (a+ + a-)/(d+ + d-); force on particle 0 is G_d*n_bar and negated on particle 1. Conservative W uses exact midpoint derivative v_h*kappa*z_bar. Dissipative contact uses a single stage contact point on midpoint geometry (CHOICE disclosed) and stage velocities/omega_bar with one common f_d and matching torques, internal mu = 0.65, and hard normal-damping switch at q_bar = 1. Solved with Newton-Raphson (zero-order predictor, forward FD Jacobian h_j = 1e-7*max(abs(Y_j), 1e-3), Armijo line search, tol max abs scaled residual <= 1e-12, max 25 iterations). Neither RK4 nor explicit Euler is used.
2. Did the single-step discrete work identity pass? Single-step discrete work identity (Layer 1): overall PASS (159/159 gates). Inner product G.delta equals independent stdlib endpoint potential difference (max abs error 5.4210e-20); Cartesian plus z conservative work equals -Delta U_pair (max abs error 2.1684e-19); action-reaction max error 0.0000e+00; central force parallel to midpoint separation max relative error 1.8474e-16; zero increment takes exact continuous-limit branch with zero error; continuous-limit errors strictly decrease across scales [1, 0.1, 0.01, 0.001] with last/first ratio 1.0008e-06 (gate <= 1e-4). Stage contact power pairing max residual 1.7347e-18; author material.internal contact force and loss cross-checks also gated.
3. Did already-contacting and cross-contact-event cases separately pass? Trajectory layer overall all_pass = False. Already-in-contact group (cons_ctrl, norm_app, tan_spin, exit) all pass = True (per-case: cons_ctrl=PASS, norm_app=PASS, tan_spin=PASS, exit=PASS). Cross-contact-event group (enter from q0=1.25 across cutoff 1.2 and q=1) all pass = True (per-case: enter=PASS). Also free, drive_far and drive_near pass = free=PASS, drive_far=FAIL, drive_near=FAIL. Every localized q=1 event bracket logs q_pre/q_stage/q_post, t_est, bracket width, nominal substep/split counts, termination reason and full pre/post x, v, omega, z state (data/contact_events.csv).
4. How do energy residuals and trajectory differences vary with timestep? Energy residual (normalized against 1 + total absolute work) and discrete telescoping stay near machine roundoff for converged steps because the discrete gradient and stage pairing identities are exact by algebra; the 1e-3 manuscript line 1193 threshold is also reported for every run in run_summaries_gates.csv and passes/fails are shown there. Trajectory differences between successively halved step grids decrease as shown below (RMS on common coarse nominal nodes without interpolation). Note: small discrete energy residual alone is never used to claim trajectory accuracy; convergence verdicts use the position and z RMS rules plus the free analytic error check.
- free: dt=1.000e-02: normErel=8.220e-17, maxRsub=1.60e-17; dt=5.000e-03: normErel=3.812e-17, maxRsub=6.91e-18; dt=2.500e-03: normErel=1.049e-17, maxRsub=3.86e-18 | pos D(c,m)=6.643e-16, D(m,f)=1.467e-15; z D(c,m)=1.270e-07, D(m,f)=3.174e-08
- cons_ctrl: dt=1.250e-04: normErel=1.011e-16, maxRsub=1.99e-17; dt=6.250e-05: normErel=6.174e-17, maxRsub=2.09e-17; dt=3.125e-05: normErel=7.609e-17, maxRsub=2.91e-17 | pos D(c,m)=1.584e-07, D(m,f)=4.013e-08; z D(c,m)=7.151e-07, D(m,f)=1.804e-07
- norm_app: dt=1.250e-04: normErel=6.204e-17, maxRsub=3.84e-17; dt=6.250e-05: normErel=3.229e-17, maxRsub=3.80e-17; dt=3.125e-05: normErel=7.975e-17, maxRsub=4.28e-17 | pos D(c,m)=2.181e-07, D(m,f)=5.511e-08; z D(c,m)=1.348e-06, D(m,f)=3.112e-07
- tan_spin: dt=1.250e-04: normErel=3.020e-17, maxRsub=3.54e-17; dt=6.250e-05: normErel=9.711e-17, maxRsub=4.05e-17; dt=3.125e-05: normErel=5.254e-16, maxRsub=4.09e-17 | pos D(c,m)=2.653e-07, D(m,f)=6.759e-08; z D(c,m)=1.934e-07, D(m,f)=4.952e-08
- enter: dt=1.250e-04: normErel=1.444e-16, maxRsub=9.49e-17; dt=6.250e-05: normErel=1.769e-16, maxRsub=9.28e-17; dt=3.125e-05: normErel=6.303e-16, maxRsub=9.93e-17 | pos D(c,m)=4.511e-07, D(m,f)=1.123e-07; z D(c,m)=6.211e-07, D(m,f)=9.822e-08
- exit: dt=1.250e-04: normErel=9.858e-17, maxRsub=7.23e-17; dt=6.250e-05: normErel=3.467e-16, maxRsub=6.77e-17; dt=3.125e-05: normErel=1.279e-16, maxRsub=6.70e-17 | pos D(c,m)=4.433e-08, D(m,f)=1.135e-08; z D(c,m)=4.890e-08, D(m,f)=1.264e-08
- drive_far: dt=4.000e-03: normErel=2.786e-17, maxRsub=6.04e-18; dt=2.000e-03: normErel=2.099e-17, maxRsub=3.19e-18; dt=1.000e-03: normErel=1.006e-17, maxRsub=1.70e-18 | pos D(c,m)=3.223e-16, D(m,f)=3.230e-16; z D(c,m)=2.620e-07, D(m,f)=6.550e-08
- drive_near: dt=1.000e-03: normErel=3.236e-19, maxRsub=2.04e-19; dt=5.000e-04: normErel=2.656e-18, maxRsub=1.50e-17; dt=2.500e-04: normErel=2.477e-17, maxRsub=9.22e-18 | pos D(c,m)=1.000e+09, D(m,f)=1.000e+09; z D(c,m)=1.000e+09, D(m,f)=1.000e+09
5. Earliest discrepancy and classification: see First discrepancy below.
6. What remains unverified? Unverified / not covered: (1) full production solver acceptance under manuscript lines 1190-1193 including manuscript adaptive refinement loop after 16 Newton-failure bisections (T006 instead aborts a run on Newton non-convergence, disclosed as CHOICE); (2) discrete projection dissipation at z = +-1 saturation (main tests forbid |z| >= 1 and record P_proj = 0, so T004's Spush caveat remains untouched and saturation projection is NOT tested here); (3) any external walls, fixtures, scenery contacts, moving boundaries, gravity or world friction coefficient (only internal mu = .65 without scenery was used); (4) N-particle neighbor lists, cutoff buffer and age-based neighbor reconstruction beyond the trivial 2-particle pair (though no pair neighbor list is frozen here); (5) laws A, Q, K and F (not run); (6) independent implicit-midpoint cross-solver comparison required by line 1156 (only one DG format plus independent algebra/reference and author instantaneous kernel were used); (7) robot mission capability or morphology organization. Therefore passing these diagnostic tests does NOT constitute production-solver acceptance or permission to enter external scene / robot task experiments.

## First discrepancy

Earliest failed frozen gate in run order: where=trajectory_drive_far_dt_1, gate=case:w_drive_neg_sum, observed=-2.0038319011946753e-09, required -1e-08. Diagnostic category (classification label, root cause still requires independent review): case_specific_physical_behavior. Total failed run/case gate rows: 8 out of 579 (breakdown by gate_name: case:w_drive_neg_sum=3, case:w_drive_total=1, k_omega_max=1, run_completed=3). Cases failing their combined frozen case/convergence criteria: drive_far, drive_near; drive_near convergence common_nodes_available=False and run_completed=False because all three grids hit Newton line-search failure near the discontinuous q=1 normal-damping switch. In this attempt (a005) ONLY two non-solver diagnostic formula bugs from sealed a004 were fixed (pairing residual internal-work sign in a diagnostic column, and missing dissipation_enabled factor in independent formula check for control case cons_ctrl); zero physical equations, Newton settings or pre-registered thresholds were changed, and genuine failures (drive_near Newton convergence and screens, drive_far negative drive work expectation) were intentionally preserved and reported as FAIL. Full history of earlier harness/driver bugs in sealed attempts a001, a002, a003, a004 is documented in errata_a001_harness.md, errata_a002_harness.md, errata_a003_driver.md and errata_a004_diagnostics.md. Per frozen stop/failure rules, tolerances and physics formulas were never relaxed after seeing results, partial CSVs and per-run failure details are preserved in data/ and data/trajectories/.

## Reproduce

Never execute inside sealed prior attempts (CSV/JSON writers use exclusive mode 'x' and fail rather than overwrite). Run in a fresh empty directory using the locked interpreter and bash (Git Bash on Windows):

```bash
REPO="<REPO_ROOT>"   # folder containing runs/ and Atomic_Robot_Execution_Kit/
NEW="$REPO/runs/T006/review_copy_a005"  # must NOT already contain outputs; create fresh
mkdir -p "$NEW/data" "$NEW/logs"
cp -r "$REPO/runs/T006/a005/src" "$NEW/src"
cp -r "$REPO/runs/T006/a005/params" "$NEW/params"
cp "$REPO/runs/T006/a005/pre_registration.md" "$REPO/runs/T006/a005/source_correspondence.md" "$NEW/"
cp "$REPO/runs/T006/a005/errata_a001_harness.md" "$REPO/runs/T006/a005/errata_a002_harness.md" "$REPO/runs/T006/a005/errata_a003_driver.md" "$REPO/runs/T006/a005/errata_a004_diagnostics.md" "$NEW/"
cp "$REPO/runs/T006/a005/data/code_hashes.json" "$NEW/data/code_hashes.json"
cp -r "$REPO/runs/T006/a005/code_snapshot" "$NEW/code_snapshot"
PY="$REPO/runs/T002/a003/.venv/Scripts/python.exe"
cd "$NEW"
export T006_ATTEMPT_ROOT="$NEW"
export T006_REPO_ROOT="$REPO"
"$PY" -B src/verify_inputs.py > logs/verify_stdout.txt 2> logs/verify_stderr.txt
"$PY" -B src/layer1_checks.py > logs/layer1_stdout.txt 2> logs/layer1_stderr.txt
"$PY" -B src/run_trajectories.py > logs/trajectories_stdout.txt 2> logs/trajectories_stderr.txt
"$PY" -B -m unittest discover -s src -p "test_t006.py" -v > logs/unittest_stdout.txt 2> logs/unittest_stderr.txt
```

Expected exit codes in a clean reproduction: verify_inputs 0, layer1_checks 0, unittest 0; run_trajectories returns 0 if all scientific gates pass else 3 (in a005 it returned all_pass=False). JSON and CSV outputs are deterministic and expected byte-identical (except files embedding environment-specific fields, if any). Run build_handoff.py only if you want to regenerate derived handoff in your fresh review copy.

## Evidence

Directory: `runs/T006/a005/` (attempt `a005`; all prior attempts are sealed unmodified for audit).
Frozen `data/code_hashes.json` covers 21 files (sha256 of `code_hashes.json` itself: `ad4e1691025513b39e1f1e609e161413a57fe945dc8452abd6a439cc879b2766`); all hashes also recorded in ledger before execution.

- pre_registration.md, source_correspondence.md (English, pure ASCII, frozen before Layer 1 or trajectories)
- errata_a001_harness.md (English ASCII harness errata and sealed prior-attempt record)
- errata_a002_harness.md (English ASCII harness errata and sealed prior-attempt record)
- errata_a003_driver.md (English ASCII harness errata and sealed prior-attempt record)
- errata_a004_diagnostics.md (English ASCII harness errata and sealed prior-attempt record)
- params/t006_params.json, params/cases.json, params/layer1_states.json (frozen parameters, 8 cases and 14 Layer 1 states)
- src/ and code_snapshot/ (all executable scripts plus byte-identical pre-run snapshot; hashes in data/code_hashes.json, sha256 ad4e1691025513b39e1f1e609e161413a57fe945dc8452abd6a439cc879b2766)
- data/environment_record.json, data/layer1_gates.csv, data/layer1_state_details.csv, data/layer1_limit_sequence.csv, data/layer1_summary.json
- data/trajectories/<case>_dt<1..3>_{substeps,trajectory,nominal_steps,nominal_states}.csv plus summary_core and metrics JSON for all 24 runs
- data/run_summaries.json, data/run_summaries_gates.csv, data/convergence_table.csv, data/contact_events.csv, data/subdivision_summary.csv, data/summary.json, data/derived_tables.md
- logs/ (stdout, stderr, exit codes for builders, verify_inputs, Layer 1, trajectories, unittest and manifest runs)
- SHA256SUMS.txt (generated only after all results and handoff stopped writing; excludes itself and logs/build_manifest* files)

## Question for Omar

For Omar: (1) Manuscript line 1165 says 'Use a single contact point for dissipative terms, stage velocities for the two surface velocities and the matching angular updates' without specifying whether contact geometry (position and internal-state radii) is taken at the midpoint or at a stage endpoint. T006 used midpoint geometry (which makes orbital+spin angular momentum cancel algebraically to roundoff with midpoint position updates); is midpoint geometry the intended production convention? (2) Given the hard q=1 switch on normal damping, T006 localized crossings to minimum dyadic substeps k_nom/2^10 on a fixed nominal clock and accepted the true discrete substep in the final bracket (so line 1193 energy identity holds exactly for stage work while physical trajectory convergence still relies on k refinement). Is this the intended production contact-onset convention, or should a substep whose endpoint flags still disagree at minimum step be treated as an event failure instead? (3) Does line 1191's refine-after-16-extra-bisections rule apply to Newton failure on stiff shell-saturation boundaries, and how should projection xi in the line 1174 normal cone be computed when saturation coincides with a q=1 crossing?
