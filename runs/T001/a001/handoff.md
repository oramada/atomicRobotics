# T001 handoff: isolated two-point conservative pair (Appendix B.1)

Status: READY_FOR_REVIEW. Actor: WB. Task: T001. Attempt directory: `runs/T001/a001`.
Ledger events for this handoff: E000007-E000022 (see `LEDGER.md`; reviewer events may be interleaved).

## Question

For the version-2 long manuscript, does the Appendix B.1 pair law

- define a conservative central force consistent with `-dU/dx_i`,
- satisfy Newton's third law and label-exchange symmetry,
- give repulsion below rest separation and attraction in the cohesive shell,
- join in energy and first derivative at `q = 1` and `q = 1 + delta`,
- and agree with the delivered `atomlab` pair implementation,

when evaluated for two fixed-internal-state points with `b_i=b_j=1`, `z_i=z_j=0`, direction
`(3,4,0)/5`, and `q in {0.9, 1.0, 1.1, 1.2, 1.3}`, plus a `b_i=0` attraction-zone control?

## Source

- Manuscript (read-only): `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/protocol/Atomic_Robot_Mechanism_Discovery.tex`
  sha256 `7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14`, 1393 lines.
  Definitions: Appendix B.1, lines 524-544; eq. (B.1) lines 527-533, eq. (B.2) lines 534-536,
  force definition line 538, `dU/dz_i` lines 585-586.
- PDF `atomicRobotics.pdf` sha256 `1290ea73da9e76d7fe49da24b8634b83a6f85824427411b7f4032b64223dd034`, 47 pages.
  Page 18 contains Appendix B.1 and matches the LaTeX text. Section 8.1 in the PDF is
  "Stage the computation before committing to a full study"; it mandates validation of isolated
  interactions but contains no pair formula. The pair formula is in B.1 only.
- `protocol.json` sha256 `8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf`:
  `h=0.025, K=20000, Gamma=0.25, delta=0.2, lambda=0.12, rho=8`.
- T001-chosen inputs (not paper prescriptions): `b=(1,1)` and control `b=(0,1)`, `z=(0,0)`,
  direction `(3,4,0)/5`, q grid, FD steps, boundary offsets.

## Method

- Pure Python standard library (`math`, `csv`, `json`), no NumPy/SciPy.
- Implemented A, B, U and the analytic pair force directly from B.1 in
  `src/independent_pair.py`; no calculation was copied from `atomlab`.
  With `s=r_i+r_j`, `q=d/s`:
  `A=0.5*max(1/q-1,0)^2`, `A'=-max(1/q-1,0)/q^2`,
  `B=1` for `q<=1`, `(1-((q-1)/delta)^2)^2` for `1<q<1+delta`, `0` for `q>=1+delta`,
  `B'=-4*t*(1-t^2)/delta` on the middle piece (`t=(q-1)/delta`) else 0,
  `U=K*h^3*A - Gamma*h^2*b_i*b_j*B`,
  `dU/dd=(K*h^3*A' - Gamma*h^2*b_i*b_j*B')/s`, `f_i=(dU/dd)*n`, `f_j=-f_i`.
- Non-boundary q (0.9, 1.1, 1.3): central difference of `U(x_i,x_j)` with respect to each
  coordinate of i and of j, steps `s*1e-5` and `s*1e-6` (`s=0.05`), per-component gate
  `|numeric-analytic| <= 1e-7 + 1e-5*|analytic|`.
- Boundary q (1.0, 1.2): no cross-piece finite difference used for pass/fail. Exact one-sided
  analytic limits of U and dU/dd; samples at q0 +/- {1e-2, 1e-4, 1e-6, 1e-7}; one-sided secant slopes.
  Pre-registered checks: left/right limits agree within 1e-12; finest secant differs from limit by <=1e-6.
- Third law: `||f_i+f_j|| <= 1e-10`; swapped labels: `||f_i(swapped)-(-f_i)|| <= 1e-10`;
  plus a rigid-translation central-difference net-force diagnostic.
- Author-code consistency was checked by source inspection only; the reference package requires
  NumPy/SciPy and T001 restricted this task to the standard library. It was not executed.

## Expected vs observed

Expected: all non-boundary components pass; repulsion at q=0.9, attraction at q=1.1, zero at q>=1.2;
energy and first derivative continuous at q=1 and 1.2; third law exact to roundoff.

Observed (`b=1, z=0, n=(0.6,0.8,0)`; force on i, analytic):
| q | U | f_i | radial f dot n | regime |
|---|---|---|---|---|
| 0.9 | +1.7727623456790143e-3 | (-0.5144032921810703, -0.6858710562414271, 0) | -0.8573361138 | repulsive |
| 1.0 | -1.5625e-4 | (0,0,0) | 0 | equilibrium |
| 1.1 | -8.789062499999966e-5 | (0.0140625, 0.01875, 0) | +0.0234375 | attractive |
| 1.2 | 0 | (0,0,0) | 0 | cutoff |
| 1.3 | 0 | (0,0,0) | 0 | zero |

Control `b=(0,1)`: at q=0.9, U=+1.9290123456790144e-3 (cohesion term absent) and f is the same
repulsive value as b=(1,1) because B'=0 for q<1; for q in {1.0,1.1,1.2,1.3}, U=0 and f=0 exactly.
This confirms that the cohesive term scales with `b_i*b_j` and contributes zero force in the
attraction shell when `b_i=0`.

- 72 component checks (2 b-cases x 3 non-boundary q x 2 steps x 2 particles x 3 coordinates): all pass.
  Max absolute error 3.940826553971988e-10 (q=0.9, b=1, step s*1e-5); max error/tolerance 1.364e-4
  (q=1.1, b=1, step s*1e-5). Minimum tolerance is 1e-7, so all errors are >7000x below gate.
- Third law: across all 10 (b,q) base cases, max `||f_i+f_j|| = 0.0`, max swap residual `= 0.0`,
  swap energy difference `= 0.0`, rigid-translation net-force diagnostic `= 0.0` (binary64 exact).
- Boundary limits: U and slope limits from left and right equal the q0 value with absolute difference
  `0.0` for both b cases at q0=1.0 and 1.2. Finest-offset (q offset 1e-7) one-sided secant vs slope
  limit: max 3.125000628149653e-7 at b=1, q0=1, left side; analytic limit slope is 0. Sample behavior:
  at b=1, q0=1: U(1-1e-2)=-1.4030774920926418e-4, U(1-1e-7)=-1.5624999999843753e-4,
  limit -1.5625e-4; U(1+1e-2)=-1.554697265625e-4, U(1+1e-7)=-1.562499999999219e-4.
  At q0=1.2: U(1.2-1e-2)=-8.4375e-7, U(1.2-1e-7)=-8.4375e-13, U(1.2+)=0, limit 0.

## First discrepancy / anomaly classification

- Implementation Bug: none found in Appendix B.1 pair potential or force.
  Static line map: `atomlab/substrates.py` lines 22-25 (A,B,U), lines 55-62 (s,q,B',comp,du,grad_z,radial);
  `atomlab/material.py` lines 16, 24, 27-34, 42-44 (r, dx/q, A',B', potential, deriv, grad_z, f, scatter).
  All match the manuscript formulas. `atomlab/tests` never call the pair kernel (only contracts/admin).
- Numerical Error: only central-difference truncation/roundoff <= 3.94e-10, well inside gate.
  A representational detail: q_target=1.1 evaluates to q=1.1000000000000003 because the unit vector
  (0.6,0.8,0) is not exact in binary64; recorded in all CSV files.
- Theoretical Gap / unstated regularity: the paper claims energy and first derivative match; true.
  But U is only C1, not C2. Exact second derivative `d2U/dd2` jumps at q=1 from 125 (compression side,
  `K*h^3/s^2`) to 6.25 (attraction side, `4*Gamma*h^2/(delta^2*s^2)`), a factor 20; at q=1.2 it jumps
  from -12.5 to 0. Verified numerically from boundary samples (F/(off*s) tends to -125.0000 and +6.2500
  as off tends to 0). This is not a contradiction with B.1's stated C1 claim, but is a
  numerical-regularity issue for step control / event detection / stiffness-based bounds.
  Our pre-registration E000016 initially miscomputed the right-side stiffness as 1.25; corrected in E000021.
- Unexpected Phenomenon: for q<1, B=1 is constant, so cohesion changes the binding energy but exerts
  no force inside the compressed core; affinity affects only 1<q<1+delta. This follows from B.1
  but may matter for interpretation of "attractive well".

## Reproduce

Historical commands from `runs/T001/a001` (personal path removed in this review copy; do not run in place):

    python -B src/run_t001.py --out data
    python -B src/summarize_t001.py
    sha256sum -c SHA256SUMS.txt

An independent replicate was run in `runs/T001/a002` with copied `src/` and `params/` and fresh output;
all nine `data/*.csv` and `data/summary.json` files had identical SHA256 to a001 (ledger E000020).

## Evidence

- `pre_registration.md`: derivation and pre-set gates written before numerical tests.
- `params/t001_params.json`: constants, test inputs, gates, precision.
- `src/independent_pair.py`: stdlib paper implementation.
- `src/run_t001.py`: case generator and checks; `src/summarize_t001.py`: derived tables.
- `data/analytic_cases.csv`, `data/fd_raw_evaluations.csv`, `data/fd_case_errors.csv`,
  `data/third_law.csv`, `data/boundary_limits.csv`, `data/boundary_samples.csv`,
  `data/derived_case_summary.csv`, `data/derived_boundary_summary.csv`, `data/summary.json`.
- `logs/run_stdout.txt`, `logs/run_stderr.txt`, `logs/run_exit.txt`, `logs/summarize_stdout.txt`,
  `logs/summarize_stderr.txt`, `logs/curvature_check.txt`.
- `pdf/content.md` + `pdf/extract.log`: extracted long PDF for page 18 check.
- `SHA256SUMS.txt`: full hash manifest; its own hash is recorded in the final ledger event.

Scope limitation: these tests validate only the isolated two-point B.1 conservative interaction at
fixed z, no damping/drive/contact/integration. They do not prove robot motion, mechanism/module
emergence, task success, training performance or the full model. No T002 work was started.

## Question for Omar

The B.1 pair is only C1 at q=1 and q=1+delta, with a 20x stiffness drop across q=1 (125 to 6.25).
Should q=1 and q=1+delta be treated as explicit non-smooth event surfaces in both solvers' step-control
and discrete-gradient Newton solves, and is the C1-only pair law intended to be sufficient for the
registered `omega_loc` tangent bounds without modifying the physics?
