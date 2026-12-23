# T001 pre-registration (written before any numerical test)

## Source identity (read-only inputs)
- Manuscript: `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/protocol/Atomic_Robot_Mechanism_Discovery.tex`
  sha256 `7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14`, 1393 lines.
- Formula location: Appendix B.1, lines 524-544; eq. (B.1) lines 527-533, eq. (B.2) lines 534-536;
  force definition line 538. PDF `atomicRobotics.pdf` page 18 shows the same B.1 text and equations
  (sha256 `1290ea73da9e76d7fe49da24b8634b83a6f85824427411b7f4032b64223dd034`, 47 pages).
- Section 8.1 (PDF) = "Stage the computation before committing to a full study"; it asks to
  "First validate isolated interactions, a powered contact and one complete mission with both solvers."
  It contains no pair formula; the pair definition is Appendix B.1.
- Constants (paper B.1 and protocol.json `physics`): h=0.025, lambda=0.12, delta=0.20,
  K=20000, Gamma=0.25, rho=8. Values h,K,Gamma,delta are from the source; b_i=b_j=1, z_i=z_j=0,
  direction (3,4,0)/5 and the q grid are T001-chosen test inputs, not paper prescriptions.

## Meaning of the model, in my own words
- Positions x_i, x_j; dx=x_j-x_i; d=|dx|; n=dx/d points from i to j.
  r_i=h*exp(lambda*z_i), s=r_i+r_j, q=d/s.
- U_ij = K h^3 A(q) - Gamma h^2 b_i b_j B(q), with
  A(q)=0.5*max(1/q-1,0)^2,
  B(q)=1 for q<=1, (1-((q-1)/delta)^2)^2 for 1<q<1+delta, 0 for q>=1+delta.
- Paper defines the force on i as f_i=(dU_ij/dd) n and on j as -f_i. This equals -dU/dx_i
  because d(d)/dx_i = -n.
- For q<1: A>0, dA/dq<0, B'=0, so dU/dd<0 and f_i points along -n (away from j): repulsion
  costing energy on compression. For 1<q<1+delta: A=0, B decreases with q, so
  -Gamma h^2 b_i b_j B increases with q, dU/dd>0 and f_i points along +n (toward j): attraction.
  For q>=1+delta: A=B=0 and B'=0, so U=0 and force=0 (finite cohesive reach).
- Exchanging labels i<->j leaves s, q, b_i b_j and U unchanged, flips n, and therefore flips the
  force: the force on new i (old j) must equal -f_i(old i) to roundoff. The unordered-pair sum
  gives zero net internal force (Newton's third law).
- Boundary values: at q=1 both pieces give B=1 and B'=0, A=A'=0; at q=1+delta both give B=0 and
  B'=0. Hence U and its first derivative are continuous, but U is not C^2: the force Jacobian
  jumps. Predicted stiffness d^2U/dd^2: at q=1 from below K h^3/s^2 = 125, from above
  4 Gamma h^2/(delta s^2) = 1.25; at q=1+delta from below -12.5, from above 0 (reference units).

## Independent implementation plan
- Pure Python standard library only (`math`, `csv`, `json`, `hashlib`, `platform`, `sys`).
- Implement A,B,U and analytic pair force from the paper formulas directly, not copied from
  `atomlab`. Evaluate potential from coordinates U(x_i,x_j) and check analytic force by central
  differences of U with respect to each coordinate of x_i and x_j.
- No damping, spin, drive, internal-state evolution or contact: z fixed and velocities zero, so
  the conservative B.1 pair is isolated. No training, no simulation, no paper edits.

## Cases and steps
- b_i,b_j=(1,1), z_i=z_j=0, n=(3,4,0)/5, q_target in {0.9,1.0,1.1,1.2,1.3}.
- Extra control b_i=0,b_j=1 (attraction zone has zero affinity) across the same q grid.
- Non-boundary q (0.9,1.1,1.3): central-difference steps s*1e-5 and s*1e-6 on every coordinate
  of i and j. Acceptance per component: |numeric-analytic| <= 1e-7 + 1e-5*|analytic|.
- Boundary q (1.0,1.2): no cross-piece finite difference used as pass/fail. Report one-sided
  samples at q0 +/- {1e-2,1e-4,1e-6,1e-7}, analytic left/right limits of U and dU/dd at the
  boundary, and one-sided secant slopes. Pre-set engineering check: left/right analytic limits
  agree within 1e-12 absolute in U and slope; at the smallest offset 1e-7 the one-sided secant
  slope differs from the analytic slope limit by <= 1e-6 absolute.
- Third law: norm(f_i+f_j) <= 1e-10 and norm(f_i(swapped)-(-f_i)) <= 1e-10 for every case.
- Counterexample that would refute the implementation/theory link: any component failing the
  tolerance, any pair-sum or swap residual above 1e-10, or a boundary limit mismatch as above.
  Any failure is kept raw and reported; thresholds are not changed.
