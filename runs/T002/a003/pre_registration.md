# T002 pre-registration (written before any author-kernel execution)

Task: T002. Actor: WB. Attempt: `runs/T002/a001`.
Purpose: (1) compare the delivered `atomlab` dilation kernels against the T001 table and finite differences through real calls; (2) only if every Stage 1 gate passes, run a diagnostic two-point conservative release with velocity Verlet at three step sizes.

Scope limits: this is not a formal integrator acceptance, not a multi-point system, not the paper's production solvers, and not evidence about robot motion or mechanism emergence.

## Fixed environment and sources

- Isolated venv `runs/T002/a001/.venv` created by system Python 3.13.14.
- Only locked packages installed: NumPy 2.3.5, SciPy 1.17.0.
- Author package imported from `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/atomlab`.
- Read-only inputs and hashes:
  - long manuscript `protocol/Atomic_Robot_Mechanism_Discovery.tex` sha256 `7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14`;
  - `protocol.json` sha256 `8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf`;
  - `atomlab/substrates.py` sha256 `ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b`;
  - `atomlab/material.py` sha256 `7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c`;
  - `requirements.txt` sha256 `1668a3152e33680d94637b13421c15e68bd97cd8701f7f555c691f5bc5c0b9f3`.
- Physics parameters from `protocol.json` `physics`: `h=0.025, rho=8.0, K=20000.0, Gamma=0.25, delta=0.2, lambda=0.12, mu=0.65, epsilon=0.005`.

## Stage 1: delivered code vs T001 table and finite differences

### Inputs (same as T001, dilation law only)

- `b` cases: `b1_1=(1.0,1.0)`, `b0_1=(0.0,1.0)`.
- `z=(0.0,0.0)`, direction `n=(0.6,0.8,0.0)`, `s=2h=0.05`.
- `q_target in {0.9, 1.0, 1.1, 1.2, 1.3}`; for each q use the exact `d` stored in T001 `analytic_cases.csv` (from `q*s`) and `x_i=(0,0,0)`, `x_j=d*n`.
- Reference: all 10 rows of T001 `data/analytic_cases.csv` (`U, Fi_x, Fi_y, Fi_z, Fj_x, Fj_y, Fj_z`).
- Author calls actually executed (no reimplementation):
  - `atomlab.substrates.potential("dilation", dx, z, b, p)`;
  - `atomlab.substrates.conservative("dilation", dx, z, b, p)`;
  - `atomlab.material.internal(x, v, spin, z, c, u, gamma, p)` with `v=0`, `spin=0`, `z=0`, `u=0.0`, `gamma=1.0`, `c` rows `(b_i, chi=0.5, eta=1.0, kappa=1.0)` and `(b_j, 0.5, 1.0, 1.0)`. These chi/eta/kappa values are T002 test choices inside the README bounds `[0,1],[0,1],[0.25,4],[0.5,2]`, not paper prescriptions. Internal state is not advanced; the returned `rate` is recorded, never assumed zero.
  - For the force on j, call the functions again with labels and `dx` swapped and use the actually returned force on the first point; manual negation is not accepted as an independent output.
- Note: `internal` builds its neighbor list with radius `2*r.max()*(1+delta)=0.06`; at q=1.3 (d=0.065) the pair is outside the list and the returned pair force/energy must be zero, which matches B.1. This is a neighbor-cutoff check, not a test of nonzero long-range behavior.

### Gates

1. Scalar comparison for each of the 10 rows and each returned quantity (potential, conservative energy, internal energy, Fi components, Fj components): `abs(author - reference) <= 1e-12 + 1e-9*abs(reference)`.
2. Pair-sum norm `||Fi + Fj|| <= 1e-10` for both kernels using separately returned forces.
3. Label-exchange force difference `||Fi_swapped - Fj|| <= 1e-10` (and `||Fj_swapped - Fi|| <= 1e-10`) using actual swapped calls; report energy swap difference too.
4. Centered finite differences of `substrates.potential` for non-boundary q in {0.9,1.1,1.3}: 2 b cases x 3 q x 2 step sizes (`s*1e-5`, `s*1e-6`) x 2 particles x 3 coordinates = 72 checks. Negative gradient compared with author `conservative` force component; gate `abs(numeric - analytic) <= 1e-7 + 1e-5*abs(analytic)`. Report actual output, T001 reference, difference, tolerance, worst case.
5. Boundary q in {1.0,1.2}: no cross-piece finite difference used for pass/fail. Using author `potential` and `conservative`, sample offsets `{1e-2,1e-4,1e-6,1e-7}` on each side and compare with exact B.1 one-sided limits. Gates: q0 value and left/right analytic limits agree within `1e-12` for U and radial derivative; at finest offset `1e-7`, one-sided secant differs from side slope limit by `<= 1e-6`. Report per-side samples.
6. Any gate failure: save minimal reproduction (inputs and returned values) and stop; do not run Stage 2 and do not change gates or source.

### Pre-run expectations and counterexamples

- Expect all author outputs to match T001 to roundoff (scalar differences ~1e-16 or less), all pair/swap gates at roundoff, FD errors of order 1e-10 to 1e-9 (inside tolerance), boundary gates pass, and `internal` `rate=0.0` because z=0, u=0 (recorded, not assumed).
- Counterexamples that would be findings: a force sign or factor mismatch; internal omitting or double-counting the pair energy; internal pair sum nonzero; q=1.1 pair omitted by neighbor radius; boundary limit mismatch; any scalar error above the tight 1e-12-scale gate.

## Stage 2: conditional conservative release pilot

Runs only if all Stage 1 gates pass.

### Model and integrator

- Two equal point masses `m = rho * (4*pi*h^3/3) = 5.235987755982989e-4`, no spin.
- 1D along x; `x_i=(-d0/2,0,0)`, `x_j=(+d0/2,0,0)`, `v=0`, fixed `z=0`.
- Force per step from real `atomlab.substrates.conservative("dilation", ...)` calls: `Fi` from `dx=x_j-x_i` and `Fj` from swapped `dx=x_i-x_j`. `U` from the same returned energy.
- Velocity Verlet: `v_half = v_n + 0.5*dt*F_n/m`; `x_{n+1} = x_n + dt*v_half`; `F_{n+1}` recomputed; `v_{n+1} = v_half + 0.5*dt*F_{n+1}/m`.
- Forbidden: distance clipping, velocity correction, manual energy addition, fixing the center of mass, using `material.internal` (it contains contact damping), or any damping/drive/external force.
- Step sizes `dt in {0.01/32, 0.01/64, 0.01/128}` (`3.125e-4, 1.5625e-4, 7.8125e-5`); steps `N in {640, 1280, 2560}` to final time 0.2.
- Stop a trajectory at the first step where `d < 1.4*h = 0.035` or any position/velocity/energy is non-finite; record first anomaly index and values, keep preceding rows.

### Scenarios

- A: `q0=1.1`, `b=(1,1)`, `d0=1.1*s`.
- B: `q0=1.3`, `b=(1,1)`, `d0=1.3*s` (zero force region).
- C: `q0=1.1`, `b_i=0,b_j=1` (`b=(0,1)`), `d0=1.1*s` (cohesion switched off).

### Recorded per-step columns

time, both positions and velocities, `d`, `q`, both forces, kinetic energy, potential energy, total energy, total momentum, center of mass, plus `E-E0` and energy asymmetry between the two swapped author calls.

### Metrics (auto-extracted from raw rows)

- max absolute energy drift `max|E-E0|`, max signed `max(E-E0)`, max positive deviation `max(0, max(E-E0))`.
- max momentum drift `max||P-P0||`, max COM drift `max||COM-COM0||`.
- first downward crossing of q=1: first step with `q_n<1` and `q_{n-1}>=1`, reported as bracket `[t_{n-1}, t_n]`; min and max q.
- A additionally reports `max|E-E0| / |E0|`; B and C must not divide by zero (report absolute only).
- Compare three step sizes by drift values and ratios when dt halves; do not force monotone order.
- Do not attribute a single error value to the q=1 stiffness jump; the 20x number is the ratio of second derivatives on the two sides of q=1, not a 20x jump in force.

### Pre-run expectations and counterexamples

- Analytic predictions: E0(A) = U(q=1.1) = -8.7890625e-5; compression turning point `q_min ~= 0.9795120`; max kinetic energy ~6.8359375e-5; motion confined to q in [~0.9795, ~1.1]; first q=1 crossing expected near t~0.01; then rebound/oscillation within the 0.2 window.
- B and C: zero force and energy identically zero at every step; all drifts zero.
- Expected numerical trend: velocity Verlet energy drift bounded and decreasing as dt shrinks; report whether ratios are near 4 per halving without requiring it.
- Findings/counterexamples: A never crosses q=1 (window or sign fault); A escapes beyond q=1.2 or q<0.7; secular/positive energy gain; non-decreasing drift when dt shrinks; nonzero momentum/COM drift for symmetric pair; B or C moving; or any non-finite/core-separation stop. Record raw trajectory; do not tune parameters or rewrite physics.
