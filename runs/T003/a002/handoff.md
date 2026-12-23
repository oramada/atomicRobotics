# T003 handoff: T002 scenario A reproduction, T=2.0 fixed-step windows and energy accounting

Status: READY_FOR_REVIEW. Actor WB. Task T003. Final attempt `runs/T003/a002`; `a001` preserved (raw data hash-identical, only my summarize pairing field was wrong).

## Question

Can T002 scenario A be reproduced step-for-step under the same velocity Verlet rule and author `substrates.conservative`? Over T=2.0 at five fixed total step counts, does the k2 monotone turning-point energy rise continue, reverse, or depend on dt, and where do step-wise energy changes arise and cancel in the exact Velocity Verlet energy identity?

## Source

- `atomlab/material.py` sha256 `7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c`.
- `atomlab/substrates.py` sha256 `ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b`.
- `protocol.json` sha256 `8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf`.
- `protocol/Atomic_Robot_Mechanism_Discovery.tex` sha256 `7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14`.
- T002/a003 manifest sha256 `e68cfb1ef21a5754e7cc703de365d05de1bce2d5ca82575009be5edc61ebedad`; all 42 entries verified.
- Locked interpreter: Python 3.13.14, NumPy 2.3.5, SciPy 1.17.0 from `runs/T002/a003/.venv`; author `atomlab` imported from the kit path.
- Physics: h=0.025, rho=8.0, K=20000.0, Gamma=0.25, delta=0.2; mass m=rho*4*pi*h^3/3; s=2h=0.05; fixed z=0; q0=1.1; b=(1,1).

## Method

Pre-registration and params were frozen before any trajectory (pre_registration.md sha256 `c4aabd1f07f3572763784ca5b4f3ceb4c074dfc0aaed76513af33fd9567cdf85`; params sha256 `c08e7d116a63a234722457b9727c02e2cfda235b2d770b605c26f481136e3558`). Stage 1 repeated T002 A at k/k2/k4 to T=0.2 and compared every numeric column, steps, crossings and old-grid turning points against T002 raw CSVs with strict number parsing (no eval); gate 1e-12. Stage 2 ran only after Stage 1 passed: five fixed total steps N=6400, 12640, 12800, 12960, 25600, dt=2/N to T=2.0, same initial state and velocity Verlet with real author calls; no clipping, drive, damping, COM fixing or energy correction. Stage 3 applied the exact step identity offline (derived in `logs/energy_identity_derivation.md`) with per-step residual gate 1e-12 and sum gates 1e-10.

Stop conditions (non-finite, d<1.4h, q>1.2, order loss) did not occur in any run; across the five runs q stayed in (0.979363321, 1.100880697).

## Stage 1: reproduction of T002 A

- All three runs match T002 raw CSV on every numeric column with max absolute difference `0.0e+00`; row counts 641/1281/2561, step sequences identical; first-mismatch record: `None`.
- k: rows 641; crossings down/up 7/7; old-grid turning count 14; turning max diff vs T002 raw `0.0e+00`, vs T002 derived `0.0e+00`; pass True.
- k2: rows 1281; crossings down/up 7/7; old-grid turning count 14; turning max diff vs T002 raw `0.0e+00`, vs T002 derived `0.0e+00`; pass True.
- k4: rows 2561; crossings down/up 7/7; old-grid turning count 14; turning max diff vs T002 raw `0.0e+00`, vs T002 derived `0.0e+00`; pass True.
- k2 first-seven outer turning dE values: 3.720389e-08, 1.435469e-07, 3.039533e-07, 4.194530e-07, 5.043505e-07, 5.837121e-07, 6.811306e-07; inner: 4.944032e-08, 1.523929e-07, 3.309755e-07, 4.654004e-07, 5.614856e-07, 6.431889e-07, 7.340790e-07; all rising: True. This is a repeatability check with the same equations, not independent physics validation.

## Stage 2: T=2.0 at five fixed total step counts

- First seven turning points rising monotonically (dead zone 1e-12) in both definitions and both kinds: N = [12800]. All other fixed step counts fail the first-seven monotone pattern; their first-seven lists are in the sequence table.
- First clear fall after index 7 per N (old_grid; Hermite indices identical): 6400: inner idx 8, outer idx 9; 12640: inner idx 9, outer idx 8; 12800: inner idx 12, outer idx 12; 12960: inner idx 13, outer idx 12; 25600: inner idx 9, outer idx 8.
- N=12800 details: first-seven inner values end at 7.340790e-07; post-7 maximum at idx 74 value 1.059743e-06; first fall at idx 12 value 1.040570e-06 (inner), outer idx 12 value 9.611395e-07. After idx 7 the inner sequence ranges 4.943063e-08 to 1.059743e-06 (min at idx 63, max at idx 74), longest rising run 11 transitions (idx 42-53), last value 1.059743e-06. It therefore rises, reverses, falls below the 7th value at inner idx 16, and shows recurring rise and fall bands within T=2.0; no unbounded increase is seen through this window.
- N=12800 window values: at T=0.2 dE(end)=6.723562e-07, max|dE|=7.340790e-07 at t=0.175625; at T=2.0 dE(end)=1.033599e-06 (1.1760% of |E0|), max|dE|=1.059743e-06 at t=1.986875.
- Definition agreement: old-grid and Hermite classifications differ for 0 sequences; max absolute turning dE difference between definitions is 2.612e-09. Both definitions agree on fall indices; only the estimated magnitudes differ slightly, so no classification is ambiguous.

### Stage 2 window metrics (auto-extracted)

| N | T | dE_end | dE_end/|E0| | max|dE| (t) | max pos dE (t) | min neg dE (t) | max|P| | max|COM| |
|---|---|---|---|---|---|---|---|---|
| 6400 | 0.2 | -6.175785e-09 | -0.0070% | 9.224228e-07 (0.121563) | 9.224228e-07 (0.121563) | -5.254889e-07 (0.038437) | 0.000e+00 | 0.000e+00 |
| 6400 | 1.0 | -7.183124e-08 | -0.0817% | 1.017228e-06 (0.310625) | 1.017228e-06 (0.310625) | -6.263140e-07 (0.960938) | 0.000e+00 | 0.000e+00 |
| 6400 | 2.0 | 4.674375e-08 | 0.0532% | 1.017228e-06 (0.310625) | 1.017228e-06 (0.310625) | -6.771284e-07 (1.744063) | 0.000e+00 | 0.000e+00 |
| 12640 | 0.2 | -4.237955e-08 | -0.0482% | 2.317426e-07 (0.177690) | 1.612240e-07 (0.040506) | -2.317426e-07 (0.177690) | 0.000e+00 | 0.000e+00 |
| 12640 | 1.0 | -3.282880e-08 | -0.0374% | 2.444222e-07 (0.339715) | 1.751992e-07 (0.715665) | -2.444222e-07 (0.339715) | 0.000e+00 | 0.000e+00 |
| 12640 | 2.0 | -3.653004e-08 | -0.0416% | 2.444222e-07 (0.339715) | 1.774205e-07 (1.903956) | -2.444222e-07 (0.339715) | 0.000e+00 | 0.000e+00 |
| 12800 | 0.2 | 6.723562e-07 | 0.7650% | 7.340790e-07 (0.175625) | 7.340790e-07 (0.175625) | -1.554023e-07 (0.015625) | 0.000e+00 | 0.000e+00 |
| 12800 | 1.0 | 5.044250e-07 | 0.5739% | 1.059742e-06 (0.283750) | 1.059742e-06 (0.283750) | -1.554049e-07 (0.583281) | 0.000e+00 | 0.000e+00 |
| 12800 | 2.0 | 1.033599e-06 | 1.1760% | 1.059743e-06 (1.986875) | 1.059743e-06 (1.986875) | -1.554117e-07 (1.687344) | 0.000e+00 | 0.000e+00 |
| 12960 | 0.2 | -7.127514e-08 | -0.0811% | 1.766983e-07 (0.146451) | 8.914307e-08 (0.013580) | -1.766983e-07 (0.146451) | 0.000e+00 | 0.000e+00 |
| 12960 | 1.0 | -2.913965e-08 | -0.0332% | 1.767674e-07 (0.767593) | 9.037679e-08 (0.310648) | -1.767674e-07 (0.767593) | 0.000e+00 | 0.000e+00 |
| 12960 | 2.0 | -6.866830e-08 | -0.0781% | 1.768274e-07 (1.388735) | 9.037679e-08 (0.310648) | -1.768274e-07 (1.388735) | 0.000e+00 | 0.000e+00 |
| 25600 | 0.2 | -1.706645e-09 | -0.0019% | 5.379190e-08 (0.038359) | 4.987081e-09 (0.094531) | -5.379190e-08 (0.038359) | 0.000e+00 | 0.000e+00 |
| 25600 | 1.0 | -4.197796e-08 | -0.0478% | 5.451348e-08 (0.902656) | 8.812816e-09 (0.472656) | -5.451348e-08 (0.902656) | 0.000e+00 | 0.000e+00 |
| 25600 | 2.0 | -4.462044e-09 | -0.0051% | 5.791269e-08 (1.960313) | 8.812816e-09 (0.472656) | -5.791269e-08 (1.960313) | 0.000e+00 | 0.000e+00 |

### Stage 2 turning sequences (auto-extracted from turning_all.csv)

| N | def | kind | pts | first7 rising | first fall idx/value | longest rising run | last idx/value | fell below 7th (idx) | post7 min/max |
|---|---|---|---|---|---|---|---|---|---|
| 6400 | old_grid | inner | 74 | False | 8 / 3.773897e-07 | 2 (idx 15-17) | 74 / 6.788373e-07 | yes (8) | 1.402064e-07 / 1.017228e-06 |
| 6400 | old_grid | outer | 74 | False | 9 / 9.387994e-08 | 2 (idx 11-13) | 74 / 4.712062e-08 | yes (16) | -1.215563e-07 / 4.629869e-07 |
| 6400 | hermite | inner | 74 | False | 8 / 3.754093e-07 | 2 (idx 15-17) | 74 / 6.788207e-07 | yes (8) | 1.382947e-07 / 1.017224e-06 |
| 6400 | hermite | outer | 74 | False | 9 / 9.387967e-08 | 2 (idx 11-13) | 74 / 4.712010e-08 | yes (16) | -1.215563e-07 / 4.629863e-07 |
| 12640 | old_grid | inner | 74 | False | 9 / 2.715905e-08 | 2 (idx 13-15) | 74 / 1.307719e-07 | yes (10) | -3.474877e-08 / 1.774205e-07 |
| 12640 | old_grid | outer | 74 | False | 8 / -5.052387e-08 | 2 (idx 14-16) | 74 / -3.643087e-08 | yes (8) | -5.607320e-08 / 6.110258e-09 |
| 12640 | hermite | inner | 74 | False | 9 / 2.704198e-08 | 2 (idx 13-15) | 74 / 1.307536e-07 | yes (10) | -3.458301e-08 / 1.774201e-07 |
| 12640 | hermite | outer | 74 | False | 8 / -5.052385e-08 | 2 (idx 14-16) | 74 / -3.643089e-08 | yes (8) | -5.607314e-08 / 6.110258e-09 |
| 12800 | old_grid | inner | 74 | True | 12 / 1.040570e-06 | 11 (idx 42-53) | 74 / 1.059743e-06 | yes (16) | 4.943063e-08 / 1.059743e-06 |
| 12800 | old_grid | outer | 73 | True | 12 / 9.611395e-07 | 11 (idx 21-32) | 73 / 1.033664e-06 | yes (15) | 1.362468e-11 / 1.033693e-06 |
| 12800 | hermite | inner | 74 | True | 12 / 1.040477e-06 | 11 (idx 42-53) | 74 / 1.059923e-06 | yes (16) | 4.943398e-08 / 1.059923e-06 |
| 12800 | hermite | outer | 73 | True | 12 / 9.611395e-07 | 11 (idx 21-32) | 73 / 1.033664e-06 | yes (15) | 1.362468e-11 / 1.033693e-06 |
| 12960 | old_grid | inner | 74 | False | 13 / 8.535668e-08 | 6 (idx 6-12) | 74 / 2.888552e-08 | yes (17) | 2.237981e-08 / 9.037679e-08 |
| 12960 | old_grid | outer | 74 | False | 12 / -1.395718e-09 | 6 (idx 17-23) | 74 / -6.857054e-08 | yes (16) | -7.065749e-08 / -4.685970e-12 |
| 12960 | hermite | inner | 74 | False | 13 / 8.549951e-08 | 6 (idx 6-12) | 74 / 2.902516e-08 | yes (17) | 2.254383e-08 / 9.054571e-08 |
| 12960 | hermite | outer | 74 | False | 12 / -1.395718e-09 | 6 (idx 17-23) | 74 / -6.857054e-08 | yes (16) | -7.065749e-08 / -4.685970e-12 |
| 25600 | old_grid | inner | 74 | False | 9 / -1.646083e-09 | 2 (idx 2-4) | 74 / -2.555506e-09 | yes (9) | -6.625025e-09 / 8.812816e-09 |
| 25600 | old_grid | outer | 74 | False | 8 / -1.412149e-08 | 2 (idx 2-4) | 74 / -4.443924e-09 | yes (8) | -4.383652e-08 / 4.936465e-09 |
| 25600 | hermite | inner | 74 | False | 9 / -1.648284e-09 | 2 (idx 2-4) | 74 / -2.559482e-09 | yes (9) | -6.625388e-09 / 8.812030e-09 |
| 25600 | hermite | outer | 74 | False | 8 / -1.412149e-08 | 2 (idx 2-4) | 74 / -4.443924e-09 | yes (8) | -4.383652e-08 / 4.936465e-09 |

## Stage 3: offline step-wise energy accounting

- All accounting gates pass: `{'closure_full_abs_le_1e-10': True, 'per_step_max_abs_residual_le_1e-12': True, 'sum_abs_residual_le_1e-10': True, 'sum_residual_abs_le_1e-10': True, 'telescope_diff_abs_le_1e-10': True}`.
- Per-step max |residual| ranges 4.695e-19 to 4.755e-19; largest sum |residual| 1.267e-15; largest telescope mismatch 4.196e-22; full closure equals the signed residual sum for every run.
- The last RHS term is listed separately in every table; over a fixed dt it telescopes to the endpoint force-squared difference (mismatch <= 4.196e-22), so it is a boundary term and not continuous per-step work input.
- N=12800 split: first_seven sum dE 7.3408e-07 (net/abs 0.175, pos/neg 533/591); later sum dE 2.9952e-07 (net/abs 0.007, pos/neg 5866/5810); all sum dE 1.0336e-06 equals final E-E0. Inward-cross sum -8.1313e-06 (abs 8.1313e-06) versus outward-cross sum 9.1685e-06 (abs 9.1685e-06); pure_low abs 3.0600e-05 net -3.7924e-09; pure_high abs 1.3066e-06 net 1.1120e-10.

### Split totals first seven vs later (auto-extracted)

| N | split | steps | sum dE | sum |dE| | sum dU | sum work | sum last | closure | pos/neg steps | net/abs |
|---|---|---|---|---|---|---|---|---|---|---|
| 6400 | first_seven | 562 | 5.7812e-07 | 1.7616e-05 | 4.9341e-07 | -7.6184e-07 | 8.4654e-07 | 1.69e-18 | 266/296 | 0.033 |
| 6400 | later | 5838 | -5.3137e-07 | 1.8030e-04 | -2.8076e-06 | 3.1231e-06 | -8.4690e-07 | 3.98e-18 | 2928/2910 | -0.003 |
| 6400 | all | 6400 | 4.6744e-08 | 1.9792e-04 | -2.3142e-06 | 2.3613e-06 | -3.5709e-10 | 5.66e-18 | 3194/3206 | 0.000 |
| 12640 | first_seven | 1109 | -2.1846e-08 | 4.5265e-06 | -1.8835e-07 | -4.8217e-08 | 2.1472e-07 | -1.54e-18 | 523/586 | -0.005 |
| 12640 | later | 11531 | -1.4684e-08 | 4.7212e-05 | -2.2570e-06 | 2.4571e-06 | -2.1482e-07 | 4.56e-18 | 5790/5741 | -0.000 |
| 12640 | all | 12640 | -3.6530e-08 | 5.1738e-05 | -2.4453e-06 | 2.4089e-06 | -9.7038e-11 | 3.02e-18 | 6313/6327 | -0.001 |
| 12800 | first_seven | 1124 | 7.3408e-07 | 4.2043e-06 | 7.2635e-07 | -2.0467e-07 | 2.1240e-07 | 3.87e-18 | 533/591 | 0.175 |
| 12800 | later | 11676 | 2.9952e-07 | 4.5002e-05 | 1.9650e-07 | 3.1539e-07 | -2.1237e-07 | -2.60e-17 | 5866/5810 | 0.007 |
| 12800 | all | 12800 | 1.0336e-06 | 4.9206e-05 | 9.2285e-07 | 1.1072e-07 | 3.2822e-11 | -2.21e-17 | 6399/6401 | 0.021 |
| 12960 | first_seven | 1137 | 2.5149e-08 | 3.9844e-06 | -1.7898e-07 | -1.5387e-10 | 2.0428e-07 | 2.17e-18 | 541/596 | 0.006 |
| 12960 | later | 11823 | -9.3817e-08 | 4.1423e-05 | -2.3717e-06 | 2.4822e-06 | -2.0438e-07 | -5.63e-18 | 5938/5885 | -0.002 |
| 12960 | all | 12960 | -6.8668e-08 | 4.5407e-05 | -2.5506e-06 | 2.4821e-06 | -9.6523e-11 | -3.46e-18 | 6479/6481 | -0.002 |
| 25600 | first_seven | 2247 | 2.2139e-09 | 1.0979e-06 | -2.9807e-09 | -4.7305e-08 | 5.2500e-08 | 8.53e-18 | 1065/1182 | 0.002 |
| 25600 | later | 23353 | -6.6759e-09 | 1.1552e-05 | -1.8464e-06 | 1.8922e-06 | -5.2517e-08 | -1.84e-17 | 11726/11627 | -0.001 |
| 25600 | all | 25600 | -4.4620e-09 | 1.2650e-05 | -1.8494e-06 | 1.8449e-06 | -1.7637e-11 | -9.83e-18 | 12791/12809 | -0.000 |
### Per-class totals (auto-extracted; split=all)

| N | class | steps | sum dE | sum |dE| | sum dU | sum work | sum first two | sum last | closure | pos/neg |
|---|---|---|---|---|---|---|---|---|---|---|
| 6400 | inward_cross | 74 | -3.5849e-05 | 3.5849e-05 | 6.7877e-05 | -1.0458e-04 | -3.6701e-05 | 8.5151e-07 | -4.74e-20 | 0/74 |
| 6400 | outward_cross | 74 | 3.5908e-05 | 3.5951e-05 | -6.6220e-05 | 1.0296e-04 | 3.6741e-05 | -8.3269e-07 | -3.59e-19 | 71/3 |
| 6400 | pure_low | 978 | -1.1838e-08 | 1.2092e-04 | -1.5838e-06 | 1.5908e-06 | 6.9343e-09 | -1.8772e-08 | 6.44e-18 | 488/490 |
| 6400 | pure_high | 5274 | -4.1838e-10 | 5.1981e-06 | -2.3877e-06 | 2.3877e-06 | -1.8460e-11 | -3.9992e-10 | -3.74e-19 | 2635/2639 |
| 12640 | inward_cross | 74 | -9.6683e-06 | 9.6683e-06 | 1.9682e-05 | -2.9412e-05 | -9.7303e-06 | 6.2015e-08 | -1.19e-19 | 0/74 |
| 12640 | outward_cross | 74 | 9.6326e-06 | 9.6326e-06 | -1.8553e-05 | 2.8244e-05 | 9.6914e-06 | -5.8777e-08 | -1.25e-19 | 74/0 |
| 12640 | pure_low | 1996 | -6.8681e-10 | 3.1106e-05 | -1.0719e-06 | 1.0744e-06 | 2.5429e-09 | -3.2297e-09 | 2.60e-18 | 996/1000 |
| 12640 | pure_high | 10496 | -1.1568e-10 | 1.3310e-06 | -2.5024e-06 | 2.5024e-06 | -1.0100e-11 | -1.0557e-10 | 6.59e-19 | 5243/5253 |
| 12800 | inward_cross | 74 | -8.1313e-06 | 8.1313e-06 | 1.5940e-05 | -2.4122e-05 | -8.1816e-06 | 5.0291e-08 | 2.41e-19 | 0/74 |
| 12800 | outward_cross | 74 | 9.1685e-06 | 9.1685e-06 | -1.4007e-05 | 2.3220e-05 | 9.2131e-06 | -4.4566e-08 | -6.27e-20 | 74/0 |
| 12800 | pure_low | 2033 | -3.7924e-09 | 3.0600e-05 | -1.9446e-06 | 1.9465e-06 | 1.9337e-09 | -5.7261e-09 | -1.54e-17 | 1014/1019 |
| 12800 | pure_high | 10619 | 1.1120e-10 | 1.3066e-06 | 9.3440e-07 | -9.3432e-07 | 7.6693e-11 | 3.4502e-11 | -6.87e-18 | 5311/5308 |
| 12960 | inward_cross | 74 | -7.3542e-06 | 7.3542e-06 | 4.0598e-05 | -4.8069e-05 | -7.4707e-06 | 1.1648e-07 | 1.51e-19 | 0/74 |
| 12960 | outward_cross | 74 | 7.2854e-06 | 7.2854e-06 | -4.0778e-05 | 4.8181e-05 | 7.4024e-06 | -1.1699e-07 | 5.00e-20 | 74/0 |
| 12960 | pure_low | 1998 | 2.7596e-10 | 2.9501e-05 | 1.7822e-07 | -1.7846e-07 | -2.3640e-10 | 5.1236e-10 | 1.28e-18 | 1003/995 |
| 12960 | pure_high | 10814 | -1.0473e-10 | 1.2663e-06 | -2.5489e-06 | 2.5489e-06 | -8.4471e-12 | -9.6283e-11 | -4.95e-18 | 5402/5412 |
| 25600 | inward_cross | 74 | -2.3681e-06 | 2.3681e-06 | 4.4693e-06 | -6.8408e-06 | -2.3716e-06 | 3.4423e-09 | -3.43e-20 | 0/74 |
| 25600 | outward_cross | 74 | 2.3637e-06 | 2.3637e-06 | -4.4067e-06 | 6.7737e-06 | 2.3671e-06 | -3.3989e-09 | -1.08e-19 | 74/0 |
| 25600 | pure_low | 4122 | 2.8852e-11 | 7.5937e-06 | -5.9182e-08 | 5.9254e-08 | 7.2154e-11 | -4.3302e-11 | -7.47e-18 | 2060/2062 |
| 25600 | pure_high | 21330 | -1.8421e-11 | 3.2459e-07 | -1.8528e-06 | 1.8528e-06 | -6.5983e-13 | -1.7761e-11 | -2.21e-18 | 10657/10673 |

## First discrepancy / anomaly classification

- Author implementation bug: none found. Stage 1 reproduces T002 raw A bitwise (`0.0e+00` max difference); Stage 3 residuals are at roundoff; no stop condition occurred.
- Record/script issues: T002/a003 Stage 1 summary attempt mislabel a001 is documented in `errata.md` and appended as CORRECTION (E000055 contains corrupted text; E000056 restates it). In T003, my a001 summarize script mis-paired old_grid/Hermite rows and reported max value difference 0.0; fixed only in `a002` (true max 2.612e-09); a001 preserved and raw data SHA256 identical between a001 and a002.
- Main numerical finding (UNKNOWN cause, not attributed to the q=1 stiffness contrast alone): over the 0.2 window the T002 k2 first seven rose monotonically, but over T=2.0 only N=12800 shows that monotone first-seven pattern; its turning dE reverses at idx 12, falls below the 7th value by idx 16, and shows recurring rise and fall bands (post7 range 4.943063e-08 to 1.059743e-06) while neighboring N=12640/12960 and far N=6400/25600 do not share the first-seven rise. This is step-size dependent bounded-looking oscillation within this window, not evidence of unbounded energy growth or of a physics violation.
- Energy accounting shows where changes arise: crossing steps carry opposite-signed large contributions that largely cancel, pure-side steps have large absolute sums with near-zero net, and the last RHS term telescopes to an endpoint boundary term. It does not establish why N=12800 is special or whether a longer window would stay bounded.

## Scope limits

Fixed z=0, dilation law only, two equal masses, conservative pair force only, velocity Verlet diagnostic (not the paper's implicit midpoint or discrete-gradient solver). No damping, drive, spin, contact, field, dynamic z, multi-point system, module emergence, robot motion or task success; no event restart and no T004. Maximum q stayed below 1.2, so q=1.2 was not crossed.

## Reproduce

From `runs/T003/a002` with the locked T002/a003 interpreter:

    ../../T002/a003/.venv/Scripts/python.exe -B src/verify_inputs.py
    ../../T002/a003/.venv/Scripts/python.exe -B src/reproduce_stage1.py
    ../../T002/a003/.venv/Scripts/python.exe -B src/long_window.py
    ../../T002/a003/.venv/Scripts/python.exe -B src/energy_accounting.py
    ../../T002/a003/.venv/Scripts/python.exe -B src/summarize_t003.py
    ../../T002/a003/.venv/Scripts/python.exe -B src/build_handoff.py

## Evidence

- Pre-registration, params, errata, energy identity derivation in `logs/energy_identity_derivation.md`.
- Stage 1: `repro_A_k*.csv`, `stage1_reproduction.json`, `stage1_reproduction_fields.csv`, `stage1_k2_first7.csv`.
- Stage 2: five `long_A_N*.csv`, `long_window_metrics.csv`, `long_window_summary.json`, `turning_all.csv`, `turning_sequence_summary.csv`, `turning_pivot.csv`.
- Stage 3: `accounting_N*.csv`, `energy_accounting_groups.csv`, `energy_accounting_summary.json`, `derived_accounting_splits.csv`.
- Summary: `derived_summary.json`, `data/derived_tables.md`, `handoff.md`; SHA256 manifest `SHA256SUMS.txt` covers files except .venv/__pycache__/itself and its digest is in the final ledger event.
- Prior attempt: `runs/T003/a001` preserved; raw data files SHA256 identical to a002 except my summarize script/output correction.

## Question for Omar

Within T=2.0 only N=12800 shows the T002 first-seven monotone rise; its turning dE reverses at idx 12, falls below the 7th value at idx 16, and oscillates between 4.943063e-08 and 1.059743e-06, while neighboring N=12640/12960 do not show the first-seven rise and all five N eventually fall below their 7th value. Is this step-size-specific bounded oscillation acceptable as Velocity Verlet behavior near the C1 q=1 crossing, or should production solvers log q=1 events and run a step-size convergence audit before using such trajectories?
