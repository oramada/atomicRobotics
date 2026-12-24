# T011 static equilibrium and one-sided stability analysis (written before runs)

Evidence class: DERIVATION from the formal manuscript Appendix B (sec:physics)
and author `atomlab/material.py`, to be tested against OBSERVED simulations in
a005. No external fixture, spring, artificial damping or symmetry forcing is
used anywhere.

## 1. Pair law and constants

For a pair with positions x_i, x_j, internal states z_i, z_j:
- r_i = h exp(lambda z_i), s_ij = r_i + r_j, d_ij = ||x_j - x_i||, q_ij = d_ij / s_ij.
- A(q) = 0.5 [1/q - 1]_+^2, so for q < 1: A'(q) = a(q) = -(1/q - 1)/q^2 =
  -q^-3 + q^-2 < 0, and for q >= 1: A(q) = 0, A'(q) = 0.
- B(q) = 1 for q <= 1; B(q) = (1 - t^2)^2 with t = (q-1)/delta for
  1 < q < 1 + delta; B(q) = 0 for q >= 1 + delta.
  Hence B'(q) = 0 for q <= 1 and q >= 1+delta, and
  B'(q) = -4 t (1 - t^2) / delta < 0 for 1 < q < 1 + delta.
  Also B''(q) = -4(1 - 3 t^2)/delta^2 on 1 < q < 1+delta, so B''(1+) = -4/delta^2.
- Pair potential U_ij = k A(q) - coh B(q) with k = K h^3 = 20000 * 0.025^3 =
  0.3125 J and coh = Gamma h^2 b_i b_j. Both reference materials MAT_S and MAT_D
  have b = 0.5, so coh = 0.25 * 0.000625 * 0.25 = 3.90625e-5 J for EVERY pair in
  all tested compositions (4S, 3S1D, 2S2D, 1S3D, 4D). The well bottom is at q = 1
  with U_ij(1) = -coh; for four particles at q=1 the total pair potential is
  6*(-coh) = -2.34375e-4 J (plus W(z) = sum v_h kappa_i z_i^2 / 2 = 0 at z=0).

Derivative `deriv = dU_ij/dq = k A'(q) - coh B'(q)`:
- q < 1: deriv = k a(q) < 0 strictly.
- q = 1: deriv = 0 exactly (both A'(1) and B'(1) are 0; first derivative of U_ij
  is continuous across q = 1).
- 1 < q < 1 + delta: deriv = -coh B'(q) > 0 strictly.
- q >= 1 + delta: deriv = 0 identically.

The conservative force on i from pair (i,j) in code and manuscript is
f^c_i = (deriv / s) n with n = (x_j - x_i)/d. Therefore f^c_i points AWAY from j
(repulsion) for q < 1, is ZERO at q = 1, points TOWARD j (attraction) for
1 < q < 1+delta, and is zero for q >= 1+delta. Pair radial force is zero iff
q = 1 or q >= 1 + delta.

Dissipation terms at v = w = 0:
- slip = 0 -> w_n = 0, w_t = 0 -> damping force f^d = 0 exactly on both sides of
  q = 1.
- Moments from damping are c_i x f^d, which vanish at f^d = 0; conservative pair
  forces are parallel to center-to-center line so their moment about each
  particle center is identically zero.

Internal state equation (u = 0, no external contacts):
v_h eta_i dz_i/dt = -dU/dz_i with
dU/dz_i = v_h kappa_i z_i + sum_{j != i} (-lambda r_i / s_ij * q_ij * deriv_ij).
At z_i = 0 and deriv_ij = 0, both terms vanish, so dz_i/dt = 0.

## 2. Existence and uniqueness for a regular tetrahedron

Place the four particles at a regular tetrahedron with equal z_i = z, equal
radius r, equal center distance d on all six edges, v_i = w_i = 0, u = 0.

Net conservative force on vertex i is the sum of three pair forces along the
three edge unit vectors n_ij. In a regular tetrahedron the three edges from one
vertex form an equilateral triangle base, so pairwise angles between those
three vectors are 60 degrees (cos = 1/2). The squared norm of their sum is
3 + 6*(1/2) = 6, so its norm is sqrt(6) != 0. Therefore the vector sum of three
equal parallel-scaled vectors is zero if and only if the common pair force
magnitude is zero, i.e. deriv = 0, i.e. q = 1 or q >= 1.2.

Case A: q = 1 (exact touching, no overlap). Pair deriv = 0 so pair forces and
pair z-gradients are zero. Remaining z-gradient is v_h kappa_i z, so
dz_i/dt = -kappa_i z / eta_i. This is zero if and only if z = 0. With z = 0,
r = h = 0.025 m and q = d/(2h) = 1 gives center distance d = 0.05 m. Hence the
edge length of the equilibrium tetrahedron (distance between centers) is
**0.050 m**, not 0.048 m (0.048 m gave q = 0.96 compression in T010).

Case B: q >= 1 + delta = 1.2 (outside cohesive reach). All pair terms vanish
identically. Equilibrium requires z = 0 and gives d >= 0.06 m. These are
non-interacting states with zero binding and zero stiffness (neutral to rigid
separation); per task section 6.3 they are NOT used as a mechanical structure.

Conclusion (DERIVATION): for a regular tetrahedron under the formal law with
no external force and no broadcast drive, the unique interacting static
equilibrium has z = 0, r = h, edge (center distance) = 2h = 0.050 m, q = 1.
Because the equilibrium conditions (q=1, deriv=0, z=0, u=0, v=w=0) are
independent of chi, eta and kappa, this same geometric and internal state is an
exact static equilibrium for EVERY material composition among particles
(4S, 3S1D, 2S2D, 1S3D, 4D, and any assignment of materials to vertices).
There are also non-interacting neutral equilibria at q >= 1.2, z = 0, reported
separately and never called a bound mechanical structure. Non-symmetric z
assignments or non-regular geometries are not claimed exhaustive here; they are
not needed for R1-R4 because a verified exact rest tetrahedron exists.

## 3. One-sided analysis at the q = 1 switch

q = 1 is simultaneously (i) the bottom of the cohesive potential, (ii) the
boundary where compression repulsion switches off, and (iii) the switch of
normal compression damping and the friction normal-load factor.

Signed radial force component along n on i: F_n(d) = (1/s) dU_ij/dq (s held
fixed), derivative dF_n/dd = (1/s^2) d^2U_ij/dq^2. At fixed s = 2h = 0.05 m:

Left limit q -> 1^- (compression side):
- d^2U/dq^2 -> k A''(1) where A''(q) = a'(q) = 3 q^-4 - 2 q^-3, so A''(1) = 1.
- One-sided pair radial stiffness k_left = k / s^2 = K h / 4 = 125 N/m.
- Normal damping coefficient on approaching relative motion (w_n < 0 in code
  convention) is c_n = 0.5 h^2 sqrt(rho K) = 0.125 N s/m, active for q < 1.
- Friction load factor N_ij = -k A'(q)/s is positive for q < 1 and 0 at q = 1.

Right limit q -> 1^+ (cohesive transition side):
- d^2U/dq^2 -> -coh B''(1+) = 4 coh / delta^2.
- One-sided pair radial stiffness k_right = 4 coh / (s^2 delta^2)
  = Gamma b^2 / delta^2 = 0.25 * 0.25 / 0.04 = 1.5625 N/m (for b = 0.5).
- Normal damping is identically 0 for q >= 1; friction load factor is 0.

Exact values at q = 1: F_n = 0, kink in second derivative only; stiffness ratio
k_left / k_right = 125 / 1.5625 = 80. Both one-sided stiffnesses are positive
(restoring toward q = 1), so q = 1 is a local minimum of pair potential with a
80:1 stiffness jump. Consequences (DERIVATION / predictions to test):
1. Small inward/radial-compression perturbations (entering q < 1) meet strong
   restoring and active normal damping (and friction under tangential slip):
   expect fast, damped motion.
2. Small outward/stretch perturbations (entering 1 < q < 1.2) meet 80x softer
   restoring and ZERO normal damping and zero friction: expect slower motion
   (oscillation period roughly of order 0.05-0.2 s) that must cross into q < 1
   to dissipate energy through compression damping; pure tensile oscillation
   cannot damp via normal contact damping while q > 1. Note however that in a
   4-particle tetrahedron uniform expansion raises all q above 1, and internal
   response coupling plus mechanical dynamics can still move particles back.
3. Internal z perturbations relax with isolated rate kappa/eta (tau_S = 1.2 s,
   tau_D = 0.3 s) when uncoupled, but are coupled to mechanics because changing
   z changes s and hence q, which both changes pair forces and the pair z-gradient.
4. Rotational tangent stiffness at exact q = 1 is zero (friction load factor N
   = 0 at q = 1 and conservative forces are central), so pure spin modes are not
   restored by elastic torque at the switch; this is a neutral direction unless
   motion takes pairs into compression.
5. Linear tangent operators are one-sided because the second derivative jumps
   at q = 1; therefore we compute separate left (q < 1) and right (q > 1)
   mass-weighted Hessian eigenvalues numerically and do not treat a single
   linearization as exact across the kink.
