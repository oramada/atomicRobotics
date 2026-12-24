# T005 source correspondence: contact force, torque and dissipation

Status labels: SOURCE = directly stated in the manuscript or present literally in source code; INFERENCE = algebraic consequence derived here from SOURCE equations; UNKNOWN = not determinable from source alone.

All statements below are static source inspection (SOURCE or INFERENCE). No contact numeric test has been run yet.

## 0. Authoritative inputs and hashes

- Long manuscript (read-only): `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/protocol/Atomic_Robot_Mechanism_Discovery.tex`
  - sha256 `7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14`
- Protocol parameters (read-only): `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/protocol.json`
  - sha256 `8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf`
  - `physics`: `h=0.025, rho=8.0, K=20000.0, Gamma=0.25, delta=0.2, lambda=0.12, mu=0.65, epsilon=0.005`
- Kernel under test (read-only): `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/atomlab/material.py`
  - sha256 `7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c`
  - Byte-identical to `atomicRobotics/atomlab/material.py` (same sha256). All T005 runs import from the `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit` path, matching T001-T004.
- Pair potential helper (not a contact function): `atomlab/substrates.py`
  - sha256 `ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b`
- Locked interpreter (read-only reuse): `runs/T002/a003/.venv/Scripts/python.exe`
  - Python 3.13.14, NumPy 2.3.5, SciPy 1.17.0; run with `-B` so no `__pycache__` is written anywhere.

## 1. Mandatory corrections carried into T005

1. `/s` in tangential friction (E000110, E000113): `material.py` line 41 literally reads:
   `damp+=(-p["mu"]*k*a/s/np.sqrt((wt*wt).sum(axis=1)+p["epsilon"]**2))[:,None]*wt`
   The `/s` factor IS PRESENT. WB's earlier T004 claim of missing `/s` (E000090, E000099, and faithfully translated into T004 `a002/attachments/source_audit_en.md`) was factually wrong and is withdrawn. T005 does NOT treat a missing `/s` as a known defect. It only checks whether the contact terms agree with the manuscript formulas.
2. T004 `Spush` residual (E000107, E000108, E000111): the T004 saturation residual came from a diagnostic RK4 with stage and endpoint clipping. It cannot isolate or quantify the manuscript's discrete normal-cone projection dissipation `-xi^T delta z` (manuscript lines 1188-1193). Nothing in T005 quantifies that projection term.
3. Scope: T005 is an instantaneous, fixed-state check of two material points under law D (`dilation`). It does not integrate time, update `x`, `v`, `spin`, or `z`, implement a production midpoint or discrete-gradient solver, model external scene contacts, or search missions/morphologies.

## 2. Legal parameters and state ranges (SOURCE)

- Manuscript line 489: inertial mass `m_i = rho * v_h` and spin inertia `I_i = 2*m_i*h^2/5`, where `v_h = 4*pi*h^3/3` (line 485). These masses/inertias do not enter `material.internal`, which returns forces and moments rather than accelerations.
- Manuscript line 490: `h = 0.025`; `b_i, chi_i in [0,1]`, `eta_i in [0.25,4]`, `kappa_i in [0.5,2]`. Manuscript line 526: `-1 <= z_i <= 1`, `lambda = 0.12`, `delta = 0.20`. Line 553: `epsilon = 0.005`. Line 555: `mu = 0.65` for internal material contact.
- `material.py` lines 13-14 check array shapes (`x, v, spin` shape `(n,3)`, `z` shape `(n,)`, `c` shape `(n,4)`), `abs(u) <= 1` and `abs(z) <= 1`. `c` columns are unpacked at line 15 as `b, chi, eta, kappa = c.T` and are not range-checked inside `internal`; T005 supplies only in-range `c` values.

## 3. Geometry, contact point and lever arms

- Manuscript line 526: `r_i = h*exp(lambda*z_i)`, `s_ij = r_i + r_j`, `d_ij = ||x_j - x_i||`, `q = d_ij/s_ij`. Line 538: `n = (x_j - x_i)/d_ij` (unit vector from i toward j).
- Manuscript line 543: contact point `c_ij = x_i + (r_i/s_ij)*(x_j - x_i)`.
  - Lever arm from center i: `c_ij - x_i = (r_i/s_ij)*(x_j - x_i)`.
  - Lever arm from center j: `c_ij - x_j = -(r_j/s_ij)*(x_j - x_i)`.
- Code lines 16, 24, 26, 35 (SOURCE):
  - `r = h*np.exp(lam*z)`; `dx = x[j]-x[i]`; `d = norm(dx)`; `s = r[i]+r[j]`; `q = d/s`; `normal = dx/d`.
  - `ai = dx*(r[i]/s)` (lever arm of i from center to contact point).
  - `aj = ai - dx = (r[i]/s - 1)*dx = -(r[j]/s)*dx` (lever arm of j: `c_ij - x_j`).
- INFERENCE: `ai` and `aj` equal the manuscript lever arms exactly for scalar radii `r_i, r_j`. For `z=0` they reduce to `0.5*dx` and `-0.5*dx`.

## 4. Neighbor search and minimum core separation (SOURCE)

- Manuscript line 539: neighbor list is only an acceleration structure and must include every potentially interacting pair; core separation `d_ij` approaching zero is a resolution fault, with `d < 1.4*h` rejected.
- Code line 21: `ij = cKDTree(x).query_pairs(2*r.max()*(1+delta), output_type="ndarray")`. Neighbor cutoff distance is `2*r.max()*1.2`. Since `s_ij <= 2*r.max()`, any pair with `d_ij <= s_ij*(1+delta)` (the cohesive support cutoff `q <= 1.2`) lies inside the neighbor radius.
- Code line 25: inside the neighbor block, `need(np.all(d>=1.4*h), "resolution fault: core separation")`. At `h=0.025`, `1.4*h = 0.035`. At `z=0`, `s=2*h=0.05`, so `q = d/s` must satisfy `q >= 0.7`. T005 keeps all pair geometries at `q >= 0.8` (or `q >= 1.0` for non-contact), safely above this bound.
- Note (INFERENCE): outside the neighbor cutoff, `F`, `T`, and `loss` receive no pair contribution at all; inside `q >= 1.2`, `B` and `Bprime` and `comp` are all zero anyway, so force and loss are zero on both sides of the cutoff (except possible roundoff-level differences in conservative evaluation, checked explicitly at `q=1.2` and `q=1.25`).

## 5. Relative surface velocity, normal and tangential components

- Manuscript lines 545-546:
  `w = v_j + omega_j x (c_ij - x_j) - v_i - omega_i x (c_ij - x_i)`
  `w_n = n^T w`, `w_t = w - w_n*n`.
- Code lines 36-38 (SOURCE):
  - `slip = v[j] + np.cross(spin[j], aj) - v[i] - np.cross(spin[i], ai)` -> exact `w`, with `aj = c - x_j` and `ai = c - x_i`.
  - `wn = (slip*normal).sum(axis=1)` -> `w_n`.
  - `wt = slip - wn[:,None]*normal` -> `w_t`.
- INFERENCE: spin enters through `omega x (c - x_center)` at the shared contact point `c`, not at the centers. Setting spin to zero removes the spin contribution, and adding a common translation velocity `V0` to both `v` leaves `slip` unchanged.

## 6. Normal load N_ij, normal damping coefficient and tangential regularization

- Manuscript line 528: `A(q) = 0.5*[max(1/q - 1, 0)]^2`.
- Manuscript line 547: `N_ij = K*h^3*[-A'(q)]/s_ij`.
  - INFERENCE from lines 528 and 547: for `q < 1`, `A'(q) = -(1/q - 1)/q^2`, so `-A'(q) = (1/q - 1)/q^2 = comp/q^2 > 0` and `N_ij = k*comp/(q^2*s)` with `k = K*h^3`. For `q >= 1`, `A(q) = 0` and `A'(q) = 0`, hence `N_ij = 0`.
- Manuscript line 553: normal damping coefficient `c_n = 0.5*h^2*sqrt(rho*K)`. At reference parameters `c_n = 0.5*(0.025)^2*sqrt(8*20000) = 0.5*0.000625*400 = 0.125` (SOURCE arithmetic).
- Code lines 27, 30, 39-41 (SOURCE):
  - `comp = np.maximum(1/q - 1, 0)`, `a = -comp/q**2`. Thus `a = A'(q)` and `-k*a/s = k*comp/(q^2*s) = N_ij` for `q<1`, and `0` for `q>=1`.
  - `k = K*h**3` (line 30), `cn = .5*h*h*np.sqrt(p["rho"]*K)` (line 39) = `0.125`.
  - Line 40 normal part: `(cn*np.minimum(wn,0)*(q<1))[:,None]*normal`.
  - Line 41 tangential part: `(-p["mu"]*k*a/s/np.sqrt((wt*wt).sum(axis=1)+p["epsilon"]**2))[:,None]*wt`.

## 7. Dissipative force f^d on i and on j

- Manuscript lines 549-555: for `q < 1`, force ON particle i is
  `f^d_ij = c_n*[-w_n]_+*(-n) + mu*N_ij*w_t/sqrt(||w_t||^2 + epsilon^2)`,
  and its negative on j. "Outside compression set `f^d_ij = 0`." Here `[x]_+ = max(x, 0)`.
- Sign correspondence (INFERENCE):
  - For `w_n < 0` (surfaces approaching, since `w = u_j_surf - u_i_surf` and `n` points from i to j): `min(w_n, 0) = w_n = -[-w_n]_+`, so code normal term `cn*min(wn,0)*(q<1)*normal` equals `c_n*[-w_n]_+*(-n)`, which points along `-n` on particle i (away from j, repulsive damping). For `w_n >= 0` (separating or neutral normal motion) both give zero.
  - Tangential coefficient in code is `-mu*k*a/s = +mu*N_ij` (INFERENCE, using `a = -comp/q^2 = A'(q)`). Code tangential force on i is `+mu*N_ij*wt/sqrt(||wt||^2+epsilon^2)`, identical to manuscript. Since `w_t` is j's tangential surface velocity minus i's, positive `+w_t` friction on i pulls i along with j's sliding and `-f^d` on j slows j's sliding.
  - For `q >= 1`: code `(q<1)` is `0` and `comp = 0` gives `a = 0`, so the entire `damp` vector is zero even if `w` or `w_t` is nonzero. This implements "Outside compression set `f^d_ij = 0`". Cohesive conservative attraction for `1 < q < 1.2` comes only from the conservative term `f = (deriv/s)*normal + damp` via `B(q)` (code lines 29-32, 42), not from `damp`.

## 8. Forces, spin moments and loss in code vs manuscript

- Manuscript lines 538, 557-559:
  - Conservative force on i `f^c_ij = (dU_ij/dd)*n` (line 538), on j negative. Inside `q < 1`, `Bprime = 0` (since `B=1`), so conservative force is purely repulsive radial.
  - Total force on i includes `f^c_ij + f^d_ij`, on j the negative.
  - Spin moment on i from dissipative force: `(c_ij - x_i) x f^d_ij = ai x f^d_ij`; on j: `(c_ij - x_j) x (-f^d_ij) = aj x (-f^d_ij)` (line 558). Manuscript line 560: unordered pairs evaluated once and scattered with opposite signs. Central conservative force has zero lever-cross-force torque because `ai` and `aj` are parallel to `n` (INFERENCE).
- Code lines 30-32, 42-44 (SOURCE):
  - `deriv = k*a - coh*Bprime`, `f = (deriv/s)*normal + damp`. Note `deriv/s = (k*a - coh*Bprime)/s = dU_ij/dd` (INFERENCE: `dq/dd = 1/s`).
  - `np.add.at(F, i, f)`, `np.add.at(F, j, -f)`: `force` is `f^c + f^d` on i and `-(f^c + f^d)` on j.
  - `np.add.at(T, i, np.cross(ai, damp))`, `np.add.at(T, j, np.cross(aj, -damp))`: returned `moment` is ONLY the spin moment from dissipative `damp`; no conservative torque is added (correct for central D-law pair force).
- Baseline subtraction (task requirement; INFERENCE on consequences):
  - For each moving state, evaluate a baseline with identical `x`, `z`, `c`, `u`, `gamma`, and with `v = 0`, `spin = 0`. At zero velocity and spin, `slip = 0`, so `wn = 0`, `wt = 0`, `damp = 0`, `loss` from baseline = 0 (code computes `(slip*damp).sum()` = 0).
  - Therefore `dF_i = F_i(state) - F_i(base)` isolates dissipative force (`f^d` on i, `-f^d` on j), and `dT_i = T_i(state) - T_i(base)` isolates spin torque (equal to `T` itself up to roundoff, since `T_base = 0`).

## 9. Power, dissipation and conservation identities

- Manuscript Proposition lines 561-566:
  - No free internal thrust or torque: internal forces preserve linear and angular momentum (including spin).
  - Dissipative power of active pair: `-f^d_ij . w = -c_n*[-w_n]_+^2 - mu*N_ij*||w_t||^2/sqrt(||w_t||^2+epsilon^2) <= 0`.
- Sign chain (INFERENCE):
  - Define mechanical power delivered TO the particles by contact forces and torques:
    `P_part = sum_i (dF_i . v_i + dT_i . omega_i)`.
  - With `dF_0 = f^d`, `dF_1 = -f^d`, `dT_0 = ai x f^d`, `dT_1 = aj x (-f^d)` and scalar triple product `(a x b).c = b.(c x a)`:
    `P_part = f^d.(v_i + omega_i x ai) - f^d.(v_j + omega_j x aj) = -f^d.w`.
  - With `f^d` as above, `-f^d.w = -c_n*[-w_n]_+^2 - mu*N_ij*||w_t||^2/sqrt(...) = -L_ref`, where `L_ref = c_n*[-w_n]_+^2 + mu*N_ij*||w_t||^2/sqrt(...) >= 0`.
  - Code line 45: `dissip = float((slip*damp).sum())` = `w.f^d = L_ref` (returned as `loss`, non-negative). Hence task relation `sum_i(dF_i.v_i + dT_i.omega_i) = -loss` is the mechanical-power form of the manuscript Proposition (SOURCE + INFERENCE). It is an instantaneous contact power identity only, NOT a full drive-energy audit: `z` is held fixed even though `rate` may be nonzero.

## 10. Discrete projection and solver-layer items outside `material.internal`

- Manuscript lines 1188-1193: discrete audit identity includes `-xi^T delta z` for end-of-step interval projection of `z`, to be recorded separately. Manuscript line 1173: midpoint/discrete-gradient solvers must use a single contact point for dissipative terms, stage velocities for surface velocities and matching angular updates, solve contact onset by subdivision, and never freeze neighbor lists across a possible cutoff crossing.
- Code (SOURCE): `material.internal` computes instantaneous pair forces, moments and loss and continuous response rate `dz`; it has no time integration, stage velocities, contact-onset subdivision, external boundary work, or projection term `xi`. These belong to future solver tasks and are not judged here.

## 11. Existing automated tests: source coverage review (SOURCE)

- `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/tests/test_contracts.py` (sha256 `bbd166343526aac3808830a6c60b4f81ee2ce54db42af2bd0270b73c50e26bc8`): docstring states "File and interface checks only". Covers labels, overwrite refusal, leakage partitions, preflight, malformed arrays, mission schema. No contact.
- `.../tests/test_v2.py` (sha256 `e12d44d112363d298da90268f207fc44b80309f1b68d4760772e56ae1d04ffb4`): docstring states "Administrative and rejection paths only". No contact.
- `atomicRobotics/tests/test_pair_physics.py` (sha256 `0680b6193e68439e029feb8843818829dc9228a8629d1efc38fa7103ffc9fd91`): docstring states "T001/T002 regression checks for Appendix B.1, not a time integration test." Calls `material.internal` only with `v = 0` and `spin = 0` (lines 27-31). Tests energy/radial conservative force, label balance/swap, finite-difference force gradient, and one-sided conservative slope limits at `q = 1.0` and `1.2`. Never passes nonzero velocity or spin, never checks `moment` under motion, `loss`, friction direction/magnitude, or `q < 1` damping.
- Conclusion (SOURCE): existing tests leave all six contact questions of T005 untested. Source reading also found that `material.internal` does not range-check `c` columns or `u_dot` (consistent with its instantaneous kernel role); T005 stays within legal manuscript ranges.
