# T004 a001 pre-registration (before any new experiment was run)

Language note: this is the English translation of `runs/T004/a001/pre_registration.md`, added in `runs/T004/a002` as language-compliance errata. The original Chinese file is preserved unchanged; no parameter, gate, command, or result was changed.

## Purpose

Verify the minimal reproducible behavior of the manuscript Appendix B.1 / `\subsection{One scalar command and local energy conversion}` local-drive equation and continuous energy identity on the author `atomlab.material.internal`. Only the dilation law, fixed particle positions, no contact, no external boundary motion, no drive controller, and no scene are studied. No production solver is implemented; the manuscript, protocol, author code, and old attempts are not modified.

## Sources and read-only inputs

- Manuscript: `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/protocol/Atomic_Robot_Mechanism_Discovery.tex`, sha256 `7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14`
- Protocol parameters: `.../protocol.json`, sha256 `8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf`
- Author kernel: `.../atomlab/material.py`, sha256 `7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c`
- Author pair potential: `.../atomlab/substrates.py`, sha256 `ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b`
- Tests: `atomicRobotics/tests/test_pair_physics.py`, sha256 `0680b6193e68439e029feb8843818829dc9228a8629d1efc38fa7103ffc9fd91`
- Source audit note: `data/source_audit.md` (generated before pre-registration and referenced read-only).

## Interpreter and execution method

- The interpreter is fixed to `runs/T002/a003/.venv/Scripts/python.exe`, reused read-only; no new environment is created or modified.
- Run scripts with `-B` to prevent writing `__pycache__`; run from `runs/T004/a001`.
- Import the author package from the `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit` path by inserting that path into `sys.path`; do not modify it.
- First run `src/verify_inputs.py` to check Python 3.13.14, NumPy 2.3.5, SciPy 1.17.0, and source hashes; stop immediately on mismatch and do not run later experiments.
- Save all commands, stdout, stderr, and exit codes in `logs/`; print numbers in a plain decimal round-trip format (`repr(float(...))` or equivalent).

## Input parameters (frozen)

Taken from `protocol.json`: `h=0.025, rho=8.0, K=20000.0, Gamma=0.25, delta=0.2, lambda=0.12, mu=0.65, epsilon=0.005`.

Material coefficients default to `b=1.0, chi=1.0, eta=1.0, kappa=1.0`, `gamma=1.0`; all lie within the manuscript ranges `b,chi in [0,1], eta in [0.25,4], kappa in [0.5,2]`. Volume `v_h=4*pi*h^3/3`.

Geometry: direction `n=(0.6,0.8,0.0)`. A single particle is at the origin; for a pair, `x0=(0,0,0)`, `x1=d*n`, `d=2*h*q` (at `z=0`), with the near pair at `q=1.1` and the far pair at `q=1.5`. In all tests `x`, `v=0`, and `spin=0` stay fixed throughout.

Time: `T=2.0`. Two time steps: `dt_coarse=0.04` (50 steps), `dt_fine=0.02` (100 steps); both have an even number of steps, so composite Simpson is available.

## Diagnostic integrator (explicitly not a production solver)

Because `material.internal()` returns only rates and does not integrate time, this round implements a small fixed-position diagnostic integrator `src/local_drive.py`:

- Only the internal state `z` is integrated; every stage evaluation calls the author `material.internal(x, 0, 0, z_stage, c, u, gamma, p)` with fixed positions, zero velocity, and zero spin.
- Use classical fourth-order Runge-Kutta, clipping each stage state to `[-1,1]` before calling the kernel; after each full step clip to `[-1,1]` again, and record the clip count and total clipped amount `clip_total`.
- This differs from the coupled implicit midpoint or pairwise discrete-gradient production solver required by the manuscript; it does not update `x,v,omega`, does not implement contact, boundary, or controller, and its results must not be called full-solver acceptance.
- The main energy-identity tests require `clip_count==0`; only the explicitly labelled boundary-push test allows clipping, and it is used only to check the constraint, with projection dissipation not counted as drive work.
- At each node use `material.internal()` to record energy, rates, `power=sum p_i zdot_i`, `loss` contact dissipation (expected 0), and internal damping dissipation computed from `v_h*eta_i*rate_i^2`.
- Drive work `W_drive=integral sum p_i zdot_i dt` and damping dissipation `D_mat=integral sum v_h eta_i zdot_i^2 dt` are integrated with composite Simpson from node values; contact dissipation `D_contact=integral loss dt` likewise.
- Define residual `R = [E(T)-E(0)] - W_drive + D_mat + D_contact`; the continuous identity requires `R=0`.

## Pre-registered checks and pass criteria

### A. Single-step kernel static checks (no time integration)

1. `K_zero`: single particle `z=0,u=0`. Expected `rate=0, power=0, energy=0, grad=0, loss=0`; absolute error <= `1e-15`.
2. `K_plus`: single particle `z=0,u=+1`. Analytic `rate=+1` (because `v_h eta rate = v_h chi gamma u - v_h kappa z`), `power=+v_h`; absolute error <= `1e-12`.
3. `K_minus`: single particle `z=0,u=-1`. Analytic `rate=-1`, `power=+v_h` (drive power is still positive: `p` and `zdot` have the same sign); absolute error <= `1e-12`.
4. `K_boundary`: single particle at `(z,u)=(+1,+1),(+1,-1),(-1,-1),(-1,+1)`. Expected rates `0,-2,0,+2` and `power` `0,+2v_h,0,+2v_h` (`z=+1,u=-1`: `drive=-v_h, grad=+v_h, rate=-2`, `power=(-v_h)(-2)=+2v_h`; `z=-1,u=+1`: `drive=+v_h, grad=-v_h, rate=+2`, `power=+2v_h`); absolute error <= `1e-12`.
5. `K_validation`: `u=1.0000001` or `|z|=1.0000001` should raise `ValueError`; `u=+-1.0` is legal. Record only whether it raises; do not modify source.

### B. Time-integration main tests (after all A pass)

For each of `S0, Splus, Sminus, S05, Pnear05, Pfar05`, run both `dt_coarse` and `dt_fine`:

- `Splus` analytic solution `z(t)=1-e^{-t}`, expected `z(2)=0.8646647167633873`; `Sminus` is its negative.
- `S0` expected `z(t) identically 0`, `delta E=0`, `W_drive=D_mat=0`.
- `S05` analytic solution `z(t)=0.5(1-e^{-t})`, expected `z(2)=0.43233235838169365`.
- `Pnear05` and `Pfar05` have no closed-form solution; no analytic value is required.
- All main tests require no clipping `clip_count==0`, all `|z|<=1`, `max|loss|<=1e-15`.
- Single-particle exact-solution error requirement: `Splus/Sminus` at both dt values satisfy `|z_T-z_exact|<=1e-5`, and fine error is smaller than coarse; same for `S05`.
- Energy-identity residual requirement: each main test `|R|<=1e-8`; for `Splus,Sminus,S05,Pnear05` additionally require `|R_fine| < |R_coarse| / 4` (observed convergence ratio at least 4; expected about 16; report truthfully if higher than the threshold).
- `Pfar05` should agree with two independent single-particle copies of `S05`: `max_t |z_pair_i(t)-z_S05(t)| <= 1e-12`, and `max_t |U_pair(t)|<=1e-15` (a far pair should have no pair-potential contribution over the whole trajectory). `Pnear05` should show a clear difference from the single particle (expected different `z` trajectory and nonzero `U_pair` change), and report the difference; record only, do not set a "must equal" gate.
- Symmetry: for `Pnear05` and `Pfar05`, max absolute `z1-z2` <= `1e-12`.

### C. Boundary/near-boundary integration tests (only `dt_fine=0.02`)

- `Snearplus`: single particle `z0=0.99,u=+1,kappa=1`; analytic `z(t)=1-0.01e^{-t}`, `z(2)=0.9986466471676339`. Require all `|z|<=1`, `clip_count==0`, `|z_T-analytic|<=1e-8`.
- `Snearminus`: `z0=-0.99,u=-1`; analytic negative; same thresholds.
- `Spush`: single particle `z0=0.99,u=+1,kappa=0.5` (unconstrained equilibrium 2, above +1). Require all `|z|<=1`, `clip_count>=1`, final `z_T` within `1+-1e-12`, final `rate_T=0`; record first clipping step/time. This test only illustrates the constraint and projection and is not included in the energy-identity residual threshold.

### D. Failure criteria and stop conditions

If any of the following occurs, preserve original output and a minimal reproduction, stop any unapproved adjustment, and record FAIL / report truthfully in the ledger:

- Environment version or source hash differs from pre-registration;
- `material.internal` returns non-finite values, raises an unexpected exception, or any main test has `|z|>1`;
- Any main test clips, or contact dissipation `max|loss|>1e-15`;
- Single-step kernel static check exceeds threshold;
- Single-particle exact-solution error exceeds threshold, or fine error is not smaller than coarse;
- Energy identity `|R|>1e-8`, or the four specified main tests' residuals do not shrink by at least 4x;
- `Pfar05` difference from single particle exceeds `1e-12` or far-pair potential energy exceeds `1e-15`;
- Any boundary test leaves `[-1,1]`, or `Spush` does not clip / does not stop at +1.

Do not relax thresholds, change time steps, change parameters, or change the physical formula after seeing results. On failure, report actual values and residual step-size behavior and classify as Implementation difference / Integration error / Theoretical issue / Undetermined; do not fix author physics by yourself.

## Output files

- `data/kernel_checks.csv`, `data/kernel_validation.json`
- `data/trajectory_<case>_<dt>.csv` (per-time raw state and power/dissipation/energy)
- `data/residuals.csv` (per main test case x dt: W_drive, D_mat, D_contact, delta E, residual, error, clips, convergence ratio)
- `data/boundary_summary.csv`
- `data/summary.json`
- `logs/`: environment, source hashes, commands, stdout, stderr, exit codes
- `src/`: all run scripts and modules
- `params/t004_params.json`
- `pre_registration.md`, `data/source_audit.md`, `handoff.md`, `SHA256SUMS.txt`

## Expectations and uncertainty (before running)

- Expected: the constrained linear single-particle case matches the formula exactly; residuals show about 4th-order convergence across the two steps; in `Pnear` the pair potential couples into `W`, so the energy difference cannot all be attributed to local drive injection.
- Uncertainty: the degree of nonlinearity for the near pair, whether residuals are dominated by floating-point roundoff, and the first clipping time of `Spush`; these must be decided by actual run results, not written as conclusions in advance.
