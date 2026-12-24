# T004 handoff: local scalar drive and energy accounting on the dilation law

Status: READY_FOR_REVIEW. Actor WB. Task T004, final attempt `runs/T004/a001`. Scope is the minimal fixed-position local-drive check only; not a production solver, not solver acceptance, not robot or module evidence.

## Question

Does the author `material.internal` + dilation law implement the manuscript local drive `p_i = v_h chi_i gamma_i u(t)`, saturation at `z=+-1`, internal eta damping, contact-dissipation sign, `W(z)` plus pair potential, and the continuous energy identity `dE/dt = sum p_i dz_i/dt - sum v_h eta_i (dz_i/dt)^2 - D_c`? Can a minimal diagnostic integration confirm the power balance and converge with step size without changing the author code?

## Source

- `protocol/Atomic_Robot_Mechanism_Discovery.tex` sha256 `7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14`.
- `protocol.json` sha256 `8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf`.
- `atomlab/material.py` sha256 `7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c`.
- `atomlab/substrates.py` sha256 `ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b`.
- `tests/test_pair_physics.py` sha256 `0680b6193e68439e029feb8843818829dc9228a8629d1efc38fa7103ffc9fd91`.
- Locked interpreter: `runs/T002/a003/.venv/Scripts/python.exe`, Python 3.13.14, NumPy 2.3.5, SciPy 1.17.0; author `atomlab` imported from the kit path.
- Source-audit facts (details in `data/source_audit.md`): `material.internal` computes `drive=vol*chi*gamma*u`, checks `|u|<=1` and `|z|<=1` but does not check `|u_dot|<=8` or response-parameter ranges; `response` suppresses outward rate at `z=+-1` but does not project a discrete step; `energy` is `W + sum U_ij` while `substrates.potential` is pair-only; `loss=slip*damp` has the sign of dissipated contact power; `internal` has no moving-boundary/external-work term and no discrete projection ledger. A static reading also finds the tangential contact coefficient lacks the paper's `1/s_ij` factor (source-only, contact was not run). Existing `test_pair_physics.py` covers only static pair energy/force, balance/relabeling, finite-difference gradient and one-sided joins; it does not cover time, drive, saturation, energy accounting, contacts or moving boundaries.

## Method

Pre-registration sha256 `6e43876c82b5b9acd3a528e553007f64f2f49dfb8a988abd4b684d8a36c6eb2e`; params sha256 `c8773d6388dd0d70d1f58d70f61d4f1f3a29b7e2334ce0f64d5eb7a7b549237c`. Both were frozen before any trajectory. Physics from `protocol.json`: h=0.025, rho=8.0, K=20000.0, Gamma=0.25, delta=0.2, lambda=0.12, mu=0.65, epsilon=0.005. Default material `b=1, chi=1, eta=1, kappa=1, gamma=1`; fixed positions, v=0, spin=0, no contacts, no boundary motion, no controller. Single particles use the origin; pairs use distance `d=2h q` along `(0.6,0.8,0)` with `q=1.1` (near, interacting) or `q=1.5` (far, noninteracting).

Static kernel checks call `material.internal` once at specified `(z,u)`. Time runs use a small **diagnostic** fixed-position RK4 for z only (explicitly not a production midpoint or discrete-gradient solver), with stage/final clipping to `[-1,1]` counted; `T=2.0`, `dt=0.04` (50 steps) and `dt=0.02` (100 steps); power and dissipation are integrated by composite Simpson on stored nodes. Residual is `R = Delta E - integral(power) + integral(diss_internal) + integral(loss_contact)`. Gates: kernel 1e-12, zero 1e-15, single exact 1e-5, identity |R|<=1e-8, convergence ratio >=4 for Splus/Sminus/S05/Pnear05, contact loss <=1e-15, pair symmetry 1e-12.

## Expected vs observed

All pre-registered gates passed: `all_pass=True`, failures=[]. Static kernel checks passed 7/7. `S0` stayed exactly zero (`R=0.0`).

`Splus` final z: coarse `0.8646647107932665`, fine `0.8646647163964265` against exact `0.8646647167633873` (max exact error coarse/fine `8.114235283684934e-09` / `4.987513735343896e-10`); `Sminus` is its negative. Positive and negative commands both give positive drive power: static `K_plus` rate/power `1.0`/`6.544984694978737e-05`, `K_minus` rate/power `-1.0`/`6.544984694978737e-05`.

Main residual and exact-error table:

| case | dt_tag | dt | deltaE | W_drive | D_mat | D_contact | R | max_abs_z | clips | max_abs_loss | final_z1 | max_exact |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S0 | coarse | 0.04 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| S0 | fine | 0.02 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| Splus | coarse | 0.04 | 2.4466627443316758e-05 | 5.6592175037255614e-05 | 3.212555355435058e-05 | 0.0 | 5.9604117228309085e-12 | 0.8646647107932665 | 0.0 | 0.0 | 0.8646647107932665 | 8.114235283684934e-09 |
| Splus | fine | 0.02 | 2.446662776041176e-05 | 5.6592173478053845e-05 | 3.21255460909794e-05 | 0.0 | 3.7333731348369523e-13 | 0.8646647163964265 | 0.0 | 0.0 | 0.8646647163964265 | 4.987513735343896e-10 |
| Sminus | coarse | 0.04 | 2.4466627443316758e-05 | 5.6592175037255614e-05 | 3.212555355435058e-05 | 0.0 | 5.9604117228309085e-12 | 0.8646647107932665 | 0.0 | 0.0 | -0.8646647107932665 | 8.114235283684934e-09 |
| Sminus | fine | 0.02 | 2.446662776041176e-05 | 5.6592173478053845e-05 | 3.21255460909794e-05 | 0.0 | 3.7333731348369523e-13 | 0.8646647163964265 | 0.0 | 0.0 | -0.8646647163964265 | 4.987513735343896e-10 |
| S05 | coarse | 0.04 | 6.116656860829189e-06 | 1.4148043759313904e-05 | 8.031388388587645e-06 | 0.0 | 1.4901029307077271e-12 | 0.43233235539663323 | 0.0 | 0.0 | 0.43233235539663323 | 4.057117641842467e-09 |
| S05 | fine | 0.02 | 6.11665694010294e-06 | 1.4148043369513461e-05 | 8.03138652274485e-06 | 0.0 | 9.333432837092381e-14 | 0.43233235819821325 | 0.0 | 0.0 | 0.43233235819821325 | 2.493756867671948e-10 |
| Pnear05 | coarse | 0.04 | -3.634219000190265e-05 | 4.4781317860715054e-05 | 8.112278822284131e-05 | 0.0 | -7.196397763993296e-10 | 0.684208749438268 | 0.0 | 0.0 | 0.684208749438268 | - |
| Pnear05 | fine | 0.02 | -3.6342188706524106e-05 | 4.478135663399256e-05 | 8.112350033516997e-05 | 0.0 | -4.500534669872776e-11 | 0.6842087695468592 | 0.0 | 0.0 | 0.6842087695468592 | - |
| Pfar05 | coarse | 0.04 | 1.2233313721658379e-05 | 2.8296087518627807e-05 | 1.606277677717529e-05 | 0.0 | 2.9802058614154543e-12 | 0.43233235539663323 | 0.0 | 0.0 | 0.43233235539663323 | - |
| Pfar05 | fine | 0.02 | 1.223331388020588e-05 | 2.8296086739026922e-05 | 1.60627730454897e-05 | 0.0 | 1.8666865674184761e-13 | 0.43233235819821325 | 0.0 | 0.0 | 0.43233235819821325 | - |

Step convergence (expected ~16 for fourth-order error):

| case | R_coarse | R_fine | ratio |
|---|---|---|---|
| Pnear05 | -7.196397763993296e-10 | -4.500534669872776e-11 | 15.990095159508522 |
| S05 | 1.4901029307077271e-12 | 9.333432837092381e-14 | 15.965218336235813 |
| Sminus | 5.9604117228309085e-12 | 3.7333731348369523e-13 | 15.965218336235813 |
| Splus | 5.9604117228309085e-12 | 3.7333731348369523e-13 | 15.965218336235813 |

Pair checks: `Pfar05` matches the single-particle trajectory exactly (max z diff `0.0`, max |U_pair| `1.6940658945086007e-21`). `Pnear05` differs strongly: final z `0.6842087695468592` vs single `0.43233235819821325`, delta U_pair `-6.698198741660645e-05`, while delta W relative to single `2.4523141769979395e-05`. Its total deltaE is negative (`-3.6342188706524106e-05`) even though drive work is positive, because attractive pair binding energy is released; this is exactly why pair potential cannot be attributed to local drive power.

Boundary summary:

| case | final_z1 | final_rate | R | clips | clip_total | max_exact |
|---|---|---|---|---|---|---|
| Snearplus | 0.998646647163964 | 0.0013533528360359112 | -1.2202342935898604e-15 | 0.0 | 0.0 | 4.987454893523591e-12 |
| Snearminus | -0.998646647163964 | -0.0013533528360359112 | -1.2202342935898604e-15 | 0.0 | 0.0 | 4.987454893523591e-12 |
| Spush | 1.0 | 0.0 | -2.197903536106746e-07 | 4.0 | 0.015231343316666424 | - |

`Snearplus`/`Snearminus` stay interior with no clipping and match the exact solution (final errors `3.669842207898455e-12` / `3.669842207898455e-12`). `Spush` (kappa=0.5, equilibrium 2) clips 4 events, ends at z=`1.0` with rate `0.0`; its naive residual is `-2.197903536106746e-07`, which is not an identity failure but shows the unrecorded projection term `-xi^T Delta z` that the manuscript says must be reported separately.

Added local tests: `src/test_local_drive.py`, five unittest methods cover static sign/saturation, input rejection, single energy identity, pair/single separation and active saturation projection; all five pass with the locked interpreter. `tests/test_pair_physics.py` in the repository was not modified.

## First discrepancy

No discrepancy in the pre-registered local-drive behavior: the author kernel matched every static check and all interior energy residuals converged at fourth order. Two ancillary discrepancies were found: (1) the optional new test script first run had a test-only KeyError (`arr['W_drive']` vs `arr['power']`), preserved as `logs/test_local_drive_v1_failed*` and fixed before the v2 5/5 pass; no trajectory or summary changed. (2) Source-only and not executed: `material.py` line 41 uses `-mu*k*a/sqrt(...)` for tangential contact without the `1/s_ij` present in the paper's `N_ij=K h^3[-A'(q)]/s_ij`; this is a contact-term question and must not be reported as a proven physics failure without a contact test.

## Reproduce

```
cd runs/T004/a001
../../T002/a003/.venv/Scripts/python.exe -B src/verify_inputs.py
../../T002/a003/.venv/Scripts/python.exe -B src/kernel_checks.py
../../T002/a003/.venv/Scripts/python.exe -B src/run_all.py
cd src
../../../T002/a003/.venv/Scripts/python.exe -B -m unittest test_local_drive -v
cd ..
../../T002/a003/.venv/Scripts/python.exe -B src/build_handoff.py
../../T002/a003/.venv/Scripts/python.exe -B src/build_manifest.py
sha256sum -c SHA256SUMS.txt
```

## Evidence

- `pre_registration.md`, `params/t004_params.json`, `data/source_audit.md`
- `data/kernel_checks.csv`, `data/kernel_validation.json`
- `data/trajectory_<case>_<dt>.csv` for S0/Splus/Sminus/S05/Pnear05/Pfar05 at coarse/fine and Snearplus/Snearminus/Spush at fine
- `data/residuals.csv`, `data/boundary_summary.csv`, `data/summary.json`
- `logs/` (stdout/stderr/exit codes, including preserved failed first test run)
- `src/` all scripts including `local_drive.py`, `run_all.py`, `test_local_drive.py`
- `SHA256SUMS.txt` manifest generated after this handoff; its digest is in the final ledger event

Conclusion for solver entry: this step is not sufficient to enter full production solver implementation. The minimal local-drive and energy-accounting boundary is now reproducible and clear, but a production solver would still require an independent implicit-midpoint/discrete-gradient pair, contact and moving-boundary work, projection accounting, dynamic positions, and resolution of the source-level question below; ask Omar before implementing it.

## Question for Omar

Before entering a full production solver, should we first resolve the source-level contact tangential-coefficient discrepancy (code `-mu*k*a/sqrt(...)` lacking the paper's `1/s_ij` in `N_ij=K h^3[-A'(q)]/s_ij`) and confirm that `|u_dot|<=8`, response-parameter bounds, and the discrete projection-dissipation ledger are intended to be enforced by the solver layer rather than `material.internal`?

