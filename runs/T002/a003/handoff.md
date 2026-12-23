# T002 handoff: author atomlab pair kernels and conditional conservative release

Status: READY_FOR_REVIEW. Actor: WB. Task: T002. Final attempt directory: `runs/T002/a003`.
Prior attempts: `runs/T002/a001` (evidence check and errata succeeded; Stage 1 script v1 exited 2 on a T002 shape bug), `runs/T002/a002` (Stage 1 ran; T002 swapped-label map bug caused 12 sign-flipped scalar rows). Both are preserved read-only. Original T001 files, the manuscript and the execution kit were not modified.
Ledger: T002 events start at E000026; final READY_FOR_REVIEW event and manifest hash are appended in `LEDGER.md`.

## Question

Do `atomlab.substrates.potential`, `atomlab.substrates.conservative` and `atomlab.material.internal` dilation kernels reproduce the T001 Appendix B.1 table and finite differences under real calls with locked NumPy 2.3.5 / SciPy 1.17.0? If and only if all Stage 1 gates pass, what happens when two equal masses at q=1.1 or q=1.3 are released under the author conservative force alone with velocity Verlet at three step sizes?

## Source

- Manuscript `protocol/Atomic_Robot_Mechanism_Discovery.tex` sha256 `7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14`.
- `protocol.json` sha256 `8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf`; physics `h=0.025, rho=8.0, K=20000.0, Gamma=0.25, delta=0.2, lambda=0.12, mu=0.65, epsilon=0.005`.
- `requirements.txt` sha256 `1668a3152e33680d94637b13421c15e68bd97cd8701f7f555c691f5bc5c0b9f3` pins `numpy==2.3.5`, `scipy==1.17.0`.
- `atomlab/substrates.py` sha256 `ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b`; `atomlab/material.py` sha256 `7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c`.
- Isolated venv from Python 3.13.14 with only NumPy 2.3.5 and SciPy 1.17.0 (`logs/env_report.txt`, `logs/pip_freeze.txt`). Actual import paths and source hashes are recorded in `data/stage1_summary.json` and `data/release_summary.json`.

## Method

### Evidence protection and errata

- Recomputed `runs/T001/a001/SHA256SUMS.txt`: sha256 `eaa4c6f6922f04eacc870006842a2a82e266823ab6ec3949ef603834620586ad`, matching E000023; all 23 listed files pass. The nine data/summary files in a001 and a002 have identical SHA256.
- Independently recomputed all eight q=1.2 left samples from B.1; stored CSV U and radial force match exactly. Four corrections are appended as CORRECTION events E000030-E000033 and written in `errata.md` (sha256 `f4a06d8d3ea9cf9d90e714e7090e67897932b7b5a22671cd856d56c62ed3dc75`): handoff line 85 q=1.2 left U values; handoff line 82 b-group attribution of the finest secant residual; a002 summary attempt label; handoff line 4 ledger range. Original T001 files were not replaced.

### Stage 1 (real author calls)

- Inputs identical to T001: `b=(1,1)` and `b=(0,1)`, `z=(0,0)`, direction `(0.6,0.8,0)`, `q_target in {0.9,1.0,1.1,1.2,1.3}`, `d` from T001 `analytic_cases.csv`, `x_i=(0,0,0)`, `x_j=d*n`.
- Actual calls: `substrates.potential("dilation", dx, z, b, p)`, `substrates.conservative(...)`, `material.internal(x, v=0, spin=0, z=0, c, u=0, gamma=1, p)`. Swapped calls produced forces on j and label-exchange checks; manual negation was not accepted as an independent output.
- Internal test choices `chi=0.5, eta=1.0, kappa=1.0` are inside README bounds and recorded in `params/t002_params.json`; internal state was not advanced.
- Pre-registered gates: scalar `abs diff <= 1e-12 + 1e-9*abs(ref)`; pair-sum and swap norms `<= 1e-10`; 72 centered FD components at steps `s*1e-5, s*1e-6` with tolerance `1e-7 + 1e-5*abs(F)`; boundary offsets `1e-2,1e-4,1e-6,1e-7`, limit gate `1e-12`, finest secant gate `1e-6`.
- Stage 2 was authorized only if every Stage 1 gate passed.

### Stage 2 (diagnostic release, not a production solver test)

- Two equal masses `m=rho*4*pi*h^3/3=5.235987755982989e-4`, 1D along x, symmetric about the origin, `v=0`, fixed `z=0`; no spin, damping, drive, external force or contact kernel.
- Forces per step came from real `substrates.conservative("dilation", ...)` calls for both orientations. Velocity Verlet only; no distance clipping, velocity correction, manual energy addition or COM fixing. Stop if `d<1.4h=0.035` or non-finite (none occurred).
- Scenarios: A `q0=1.1, b=(1,1)`; B `q0=1.3, b=(1,1)`; C `q0=1.1, b=(0,1)`. Step sizes `0.01/32, 0.01/64, 0.01/128` with `N=640,1280,2560` to T=0.2; every step saved.
- Scope: fixed-z conservative diagnostic only; not the paper's implicit midpoint or discrete-gradient solver; does not evolve z; no claim about multi-point systems, module emergence, robot motion or task success. A max q stayed below 1.2, so this pilot does not test a q=1.2 crossing.

### Attempts

- a001: evidence check and errata succeeded; Stage 1 exited 2 because the T002 helper treated internal rate/grad/drive (length 2) as length 3. Traceback in `runs/T002/a001/logs/stage1_exception.txt`.
- a002: Stage 1 executed; all physical gates except scalar passed; 12 `internal_swapped` rows were exact sign flips from mapping swapped `force[0]` (old j) to `Fi` instead of `Fj`. Other 218 scalar rows passed. Preserved.
- a003: only T002 helper code was fixed; author code unchanged; fresh locked venv; Stage 1 passed and Stage 2 ran.

## Expected vs observed

### Stage 1: all gates pass

- Scalars: 230 rows, all pass; max absolute difference `1.1102230246251565e-16` (`conservative Fi_x`, `b1_1`, q=0.9; tolerance `5.15e-10`). By source: potential max `3.08e-35`, conservative `1.11e-16`, conservative_swapped `1.11e-16`, internal `2.22e-17`, internal_swapped `2.22e-17`.
- Norms/swaps: 10 rows all pass; pair-sum norms and actual swapped-force differences are exactly `0.0`; max substrates swapped vs T001 Fj norm `1.57e-16`; internal vs T001 force norms `2.78e-17`.
- Finite differences of author potential: 72/72 pass; max absolute error `3.9408276641950124e-10` (`b1_1`, q=0.9, `s*1e-5`, i, y); worst error/tolerance ratio `1.364e-4` (`b1_1`, q=1.1, `s*1e-5`, i, y). Reproduces T001's independent `3.940826553971988e-10` to roundoff.
- Boundary: 32 samples; max `|U_author-U_B1| = 6.94e-24`; max radial `|F_author-F_B1| = 1.39e-15`; finest-offset secant residual max `3.1250006159167267e-7` at `b0_1`, q0=1.0, left (within `1e-6`); this confirms the corrected b-group attribution.
- `internal` at q=1.3 returns zero pair force/energy because the neighbor radius is 0.06 and d=0.065; matches B.1 zero (cutoff check only).
- Fixed z=0, u=0 internal rate is NOT zero with a pair present. For `b1_1`: q=0.9 rate_x `-35.367765131532316`, grad_x `0.0023148148148148164`; q=1.0 both 0; q=1.1 rate_x `1.1817254524573244`, grad_x `-7.73437500000001e-5`; q=1.2 rate ~`1.5e-15` (roundoff); q=1.3 zero. `material.py` lines 33-34 add pair `grad_z`; `response()` gives `rate=(drive-grad)/(vol*eta)`. This is model behavior, not a scalar/energy mismatch; it contradicts only my pre-registered naive expectation of zero rate. Internal state was not advanced.

### Stage 2: released motion and step sizes

Main metrics (from `data/release_metrics.csv`; generated table in `data/derived_handoff_tables.md`):

| case | dt_tag | dt | rows | E0 | max_abs_E_drift | rel_A | max_pos_E_dev | max_P drift | max_COM drift | min_q | max_q | first q=1 bracket |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | k | 0.0003125 | 641 | -8.7890624999999915e-05 | 9.2242280614395302e-07 | 0.010495121705460098 | 9.2242280614395302e-07 | 0 | 0 | 0.97937765828157275 | 1.1003475262293787 | [0.01125, 0.0115625] |
| A | k2 | 0.00015625 | 1281 | -8.7890624999999915e-05 | 7.340789918132499e-07 | 0.0083521876401863177 | 7.340789918132499e-07 | 0 | 0 | 0.97940571270926391 | 1.1005774631573342 | [0.01125, 0.01140625] |
| A | k4 | 7.8125e-05 | 2561 | -8.7890624999999915e-05 | 5.3791896726694609e-08 | 0.00061203224720150372 | 4.9870812331923985e-09 | 0 | 0 | 0.97951130602146574 | 1.1000004046951095 | [0.01125, 0.011328125] |
| B | all | - | 641/1281/2561 | 0 | 0 | - | 0 | 0 | 0 | 1.3 | 1.3 | none |
| C | all | - | 641/1281/2561 | 0 | 0 | - | 0 | 0 | 0 | 1.1000000000000001 | 1.1000000000000001 | none |

- A behaved qualitatively as predicted: inward attraction, q=1 crossing, compression, rebound and oscillation; 7 downward and 7 upward q=1 crossings in 0.2; no anomaly or non-finite stop. min_q stayed 0.9794-0.9795; max_q 1.1000-1.1006.
- Analytic turning point from E0(A): `q_min=0.9795120358523336`. Observed min_q absolute errors: k `1.3438e-4`, k2 `1.0632e-4`, k4 `7.30e-7`. k and k2 overshoot outer q=1.1 (max q 1.10035 and 1.10058); k4 gives 1.1000004.
- B and C are identically static to all recorded digits: zero force, energy, velocity and position change; zero momentum/COM drift; no crossings. This confirms zero conservative force at q=1.3 and removal of attraction at q=1.1 when b_i=0.
- Momentum and COM drift are exactly `0.0` in all nine trajectories; separately returned forces sum to `0.0`; the two energy calls agree exactly. Newton's third law and translation symmetry show no violation.
- Energy is not exactly conserved by the discretization. Relative to `|E0(A)|=8.7890625e-5`, max absolute drift is `1.0495%` (k), `0.8352%` (k2), `0.0612%` (k4); maximum signed deviations are positive for k/k2, while k4 has max positive deviation `4.99e-9` and max absolute `5.38e-8`. Drift decreases overall with dt, but ratios are not clean: `k2/k=0.795816`, `k4/k2=0.073278`, `k4/k=0.058316` (clean second-order halving would be ~0.25).
- Unexpected pattern within the fixed 0.2 window: k2 `E-E0` at consecutive compression turning points increases monotonically from `4.944e-8` (t=0.0134375) to `7.341e-7` (t=0.175625), and at outer turning points from `3.720e-8` to `6.811e-7`. For k the turning-point deviations fluctuate between `2.88e-8` and `9.224e-7`; for k4 they stay roughly `-3.7e-8` to `+5.0e-9`. Full sequences are in `data/derived_handoff_tables.md`.
- The 20x number is the ratio of second derivatives on the two sides of q=1, not a 20x force jump. A single error value is not attributed to that stiffness contrast here.

## First discrepancy / anomaly classification

- Implementation Bug in author code: none for the dilation pair kernel. All 230 scalar rows, 10 norm/swap rows, 72 FD rows and 32 boundary samples pass; outputs match the T001 table and B.1.
- Prior T001 record errata: four items appended as E000030-E000033 with values, line numbers and impact in `errata.md`; originals untouched.
- T002 script bugs: a001 shape error and a002 swapped-label map error, preserved and fixed without changing physical formulas, gates or parameters.
- Pre-registration expectation error: expected zero rate at z=0,u=0; actual nonzero rate at q=0.9/1.1 follows from pair `grad_z`; no gate depends on that expectation.
- Numerical anomaly (UNKNOWN cause, not a physics violation): k2 shows monotone positive energy growth at turning points and non-clean convergence ratios in 0.2. Velocity Verlet is symplectic, but this window has only 7 cycles and 14 crossings of a C1 kink, so phase sampling and kink-crossing error cannot be separated without a dedicated test. No runaway, escape, negative kinetic energy or non-finite value occurred.
- Scope: Stage 2 freezes z=0; ignores damping, drive, contact, spin and field; is not the paper's production solver; does not test multi-point systems, module emergence, robot motion or task success. No T003 started.

## Reproduce

From `runs/T002/a003`:

    ./.venv/Scripts/python.exe -B src/stage1_compare.py
    ./.venv/Scripts/python.exe -B src/stage2_release.py
    ./.venv/Scripts/python.exe -B src/summarize_t002.py
    sha256sum -c SHA256SUMS.txt

Fresh environment: `python -m venv .venv`; `./.venv/Scripts/python.exe -m pip install --disable-pip-version-check --no-input numpy==2.3.5 scipy==1.17.0`. Commands and prior-attempt hashes: `logs/reproduce_commands.txt`, `logs/previous_attempts_hashes.txt`.

## Evidence

- `pre_registration.md`, `params/t002_params.json`, `errata.md`.
- Stage 1: `src/stage1_compare.py`, `data/stage1_cases_raw.csv`, `data/stage1_scalar_compare.csv`, `data/stage1_norm_checks.csv`, `data/stage1_fd_compare.csv`, `data/stage1_boundary_author.csv`, `data/stage1_summary.json`, `logs/stage1_*.txt`.
- Stage 2: `src/stage2_release.py`, nine `data/release_<case>_<dt>.csv` trajectories, `data/release_metrics.csv`, `data/release_summary.json`.
- Derived: `src/summarize_t002.py`, `data/derived_checks.json`, `data/derived_handoff_tables.md`, `logs/summarize_stdout.txt`.
- Environment: `logs/env_report.txt`, `logs/pip_freeze.txt`, `logs/venv_create_stdout.txt`, `logs/pip_install_stdout.txt`.
- Prior attempts: `runs/T002/a001/logs/stage1_exception.txt`, `runs/T002/a001/data/t001_evidence_check.json`, `runs/T002/a002/data/stage1_scalar_compare.csv`; hashes in `logs/previous_attempts_hashes.txt`.
- `SHA256SUMS.txt` covers all a003 files except `.venv`, `__pycache__` and itself; its SHA256 is in the final ledger event.

## Question for Omar

Within the fixed 0.2 window, k2 produced monotone positive energy drift at consecutive turning points while k and k4 did not, and drift ratios were not clean O(dt^2) (k2/k=0.796, k4/k2=0.073). Given that the q=1 join is C1 with a 20x second-derivative contrast, should production solvers treat q=1 as an explicit event surface with step hitting/restart, and what numerical audit would you require before deciding whether this dt-dependent energy behavior is acceptable?
