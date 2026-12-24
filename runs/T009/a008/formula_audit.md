# T009 a008: audit of manuscript time-step screens (Part 4)

Sources (read-only): manuscript Appendix B `sec:physics` (local dynamics, friction law)
and Appendix I `sec:num` (time grids); frozen a002 exp5 g3-g7 states and substeps;
byte-identical physics3.py (3565b92a...) and common_t008.py (f03314de...).
No friction law term, epsilon, mass, inertia or threshold was modified.

## 1. What the three existing screens control

From the manuscript paragraph "Time grids": before each step estimate a mass-scaled bound
omega_loc^2 on the spectral norm of the conservative mechanical tangent, a bound
lambda_loc on the response relaxation rate, bisect until
  k*omega_loc <= 0.20,  k*lambda_loc <= 0.20,  k*|v_j-v_i| <= 0.1 h (near pairs),
and check again on the accepted step.

(a) k*omega_loc. omega_loc = sqrt(2*max_i(sum_{j!=i} max(|U_dd|,|U_d|/d)) / m).
It bounds the mass-normalized Hessian of the conservative potential U(x,z) in the
translational coordinates x at fixed z. In code analytic_bounds3 it uses pair terms
U_dd and U_d/d and Gershgorin incidence sums. It controls elastic/cohesive contact
oscillation frequency and nonlinear separation/compression curvature. It contains no
velocities, no spin, no friction or damping, no rotational kinetic inertia, and no
cross block between x and z.

(b) k*lambda_loc. lambda_loc = max_i (|Hzz_ii| + sum_{j!=i}|Hzz_ij|)/(v_h*eta_i), where
Hzz is the Hessian of U with respect to the internal variables z at fixed x (internal
spring kappa plus pair radius/affinity terms). It controls how fast z relaxes to the
drive and to elastic loads, and the accuracy of the z update. It contains no velocity,
friction or contact-point kinematics, and no off-diagonal x-z coupling.

(c) predicted relative motion. k*max_ij|v_j-v_i| <= 0.1 h (grid-dependent limit). It is a
geometric guard: center separation changes little per trial step, so q stays near its
stage value and contact topology is not missed. It uses translational center velocities
only. It omits the contact-surface slip w = v_j + omega_j x (c-x_j) - v_i - omega_i x
(c-x_i), whose rotational part is not bounded by the center-velocity difference, and it
omits relative acceleration over the step.

None of the three contains the velocity Jacobian of the dissipative contact force.
Therefore they do not control: velocity-dependent normal damping, regularized tangential
friction stiffness (especially its 1/epsilon low-slip branch), the spin/contact-point
velocity coupling, or the simultaneous sum of several incident pairs acting on one
particle. Those are exactly the velocity-dependent tangent blocks.

## 2. Derived dissipative friction-spin scale

Formal law (Appendix B):
  f_d = -cn[-wn]_+ n + mu*N*w_t / sqrt(|w_t|^2 + eps^2),  eps = 0.005,
  w = v_j + omega_j x (c-x_j) - v_i - omega_i x (c-x_i),  w_t = w - (w.n)n,
  N = K h^3 (1-q)/(q^3 s) for q<1 (zero otherwise),
  cn = 0.5 h^2 sqrt(rho K) = 0.125 kg/s.

Let u = (v_i, omega_i, v_j, omega_j) in 12 dimensions for one pair. Then w = L u with
row blocks L = [-I, [abi]_x, +I, -[abj]_x], abi = c-x_i = (r_i/s)(x_j-x_i), abj = c-x_j.
Power identity: generalized force G = -L^T f_d (this yields forces f_d on i, -f_d on j,
moments abi x f_d and abj x (-f_d) exactly). Fixed-configuration velocity Jacobian:
  J = -L^T (df_d/dw) L,
  df_d/dw = mu*N*(P/r_eff - w_t w_t^T/r_eff^3) + cnd*n n^T,
  r_eff = sqrt(|w_t|^2 + eps^2), P = I - n n^T, cnd = cn if (q<1 and wn<0) else 0.

Properties of D = df_d/dw:
- symmetric positive semidefinite on the tangent plane; zero normal-tangent coupling;
- eigenvalues mu*N*eps^2/r_eff^3 (along w_t) and mu*N/r_eff (transverse to w_t);
  spectral norm mu*N/r_eff, largest at w_t -> 0 where it equals mu*N/eps;
- normal damping adds a rank-one cn*n n^T on the normal direction when approaching.

For the pair, L*M^{-1}*L^T (M = diag(m,m,m,I,I,I) per particle) equals
(1/m_i + 1/m_j) I on the normal line and
kappa_ij = 1/m_i + 1/m_j + |abi|^2/I_i + |abj|^2/I_j
on the tangent plane. Hence the pair mass-scaled operator has spectral norm at most
  R_ij = kf_ij * kappa_ij + cnd_ij*(2/m),  kf_ij = mu*N_ij/r_eff,ij.
For several incident pairs a conservative local bound is
  Lambda_f = max_i sum_{j incident to i} R_ij   [units 1/s].
This is the quantity audited in data/rate_profile_g7.csv and screen_rates_by_grid.csv.

Dimensions and physical entries:
- mu*N/r_eff: (kg m/s^2)/(m/s) = kg/s; kappa: 1/kg; product 1/s.
- translational part 1/m_i+1/m_j = 2/m = 3.8197e3 1/kg (m=5.23599e-4 kg);
- rotational part |abi|^2/I_i + |abj|^2/I_j. With I = 0.4 m h^2 = 1.30900e-7 kg m^2
  and |abi| = r_i q ~ h q, each particle contributes about (2.5/m) q^2 (r_i/h)^2.
  At t=0 the computed rotational row (4.4390e4 1/s) is 2.15 times the translational
  row (2.0637e4 1/s); rotation carries about 68 percent of Lambda_f.
- low-slip branch: for |w_t| << eps, kf -> mu*N/eps, e.g. mu*N/eps = 82.8 kg/s for
  pair 01 at t=0; this is 28 times its actual t=0 kf (2.95 kg/s).

## 3. Numerical evidence

Constants: m=5.2359878e-4 kg, I=1.3089969e-7 kg m^2, cn=0.125 kg/s, mu=0.65, eps=0.005.

Analytic Jacobian vs independent central finite difference (g7 nodes, relative Frobenius
error / max abs error / mass-scaled spectral norm / Lambda_f bound / bound-over-spectral):
- t=0:          3.05e-10 / 5.81e-10 / 3.955e4 / 6.598e4 / 1.668
- t=2.9296875e-5: 1.86e-10 / 1.59e-8 / 1.090e6 / 1.595e6 / 1.464
- t=1.1474609375e-3 (min slip node): 1.92e-9 / 8.05e-8 / 7.168e5 / 8.250e5 / 1.151
The bound is an upper bound in all three cases (15-67 percent conservative).
Df/Dw analytic vs independent finite-difference eigenvalues: max abs difference
7.11e-8 over 9 pair-states; radial/transverse eigenvalues match (e.g. at t=0 pair 01
transverse 2.952 vs 2.952 kg/s; at min slip pair 01 38.16 vs 38.16 kg/s).

Local rate values on g7 nodes:
- t=0: omega_loc=1216.5 1/s, lambda_loc=108.4 1/s, pred_rel=0.3103 m/s,
  Lambda_f=6.598e4 1/s (trans 2.064e4, rot 4.439e4, normal damping 954.9), k7*Lambda_f=0.322,
  k7*omega=0.00594, k7*lambda=5.29e-4.
- t=2.9296875e-5: Lambda_f=1.595e6, k7*Lambda_f=7.787; pair slips are 1.075e-3, 0.1030,
  3.529e-3 m/s; kf values 80.91, 3.223, 51.75 kg/s; k7*omega=0.00594.
- t=7.8125e-5 (node maximum): Lambda_f=1.784e6, k7*Lambda_f=8.713; k7*omega=0.00594.
- t=1.147e-3 (minimum slip 1.29e-5 m/s): Lambda_f=8.250e5, k7*Lambda_f=4.028.
- Over 0-0.3125 ms k*Lambda_f at g7 is always >0.2 (median 8.51); 0.3125-1 ms median 6.98;
  1-2 ms median 1.62 (25 percent of nodes <=0.2); 2-5 ms Lambda_f=0 once contacts have
  separated (q>1).
At the three selected nodes the true mass-scaled Jacobian spectral norm times k7 is
0.193, 5.321, 3.500, while the existing screens report k7*omega = 0.0059 and
k7*lambda = 5.3e-4. The missing scale exceeds the elastic rate by 300-900 times and the
z-response rate by 10^3-10^4 times.

Grid summary (nominal node max, substep stage max, fraction of accepted substeps with
k*Lambda_f > 0.2):
grid  k_cell     max k*Lambda(node)  max k*Lambda(substep)  frac>0.2  max k*omega  max k*lambda
3     7.8125e-5  55.8                35.7                   0.392     0.0950       0.00847
4     3.90625e-5 63.6                19.0                   0.441     0.0475       0.00424
5     1.953125e-5 34.6               9.57                   0.472     0.0238       0.00212
6     9.765625e-6 17.4               4.79                   0.484     0.0119       0.00106
7     4.8828125e-6 8.71              2.40                   0.477     0.00594      0.000529
The omega and lambda columns are k_cell times the node bounds; accepted substeps are
usually bisected below k_cell, and the stored screen values (e.g. g3 max k_omega 0.0475,
g7 0.00297) stay below their limits because the cell is split before acceptance. The
derived velocity scale evaluated on accepted substeps is still violated by up to two
orders of magnitude near low slip (max substep k*Lambda_f 2.4 to 35.7 across g3-g7).

## 4. Contact switching, point checks and interval bounds

- At q -> 1- N ~ K h^3 (1-q)/(q^3 s) -> 0 linearly, so the friction force and its
  velocity Jacobian kf vanish continuously at contact exit/entry. The normal damping term
  turns on/off with the indicator q<1, so it can jump at a contact switch when wn<0; the
  existing engine already splits at detected contact switches and locates the event. A
  new screen must be evaluated on each branch and on the accepted step, not across a
  switch.
- The bound Lambda_f(q, z, w) depends on q, z and w and is evaluated pointwise at the
  stage state. The engine also evaluates bounds at the post state; it is not a rigorous
  supremum over the whole interval. The flat-topped profile near slip crossings can peak
  between checkpoints. Example: max node k7*Lambda_f is 8.713 at t=7.8125e-5 while the
  max over accepted stage states is 2.40, a factor 3.6 difference, showing checkpoint
  sampling sensitivity. A strict interval upper bound could replace 1/r_eff by 1/eps and
  bound N by a conservative maximum over the interval; this is algebraically possible but
  much more pessimistic and is not used here. Rigorous interval extension remains open.
- Stability vs accuracy: the scheme uses implicit midpoint (A-stable, not L-stable). A
  large k*Lambda_f does not by itself imply instability because the fast mode is damped
  by the implicit solve, but it does mean the fast relaxation is not time-resolved: the
  midpoint amplification (1-x/2)/(1+x/2) is -0.5 at x=6 and approaches -1 as x grows,
  producing oscillatory error along the stiff tangential direction. The manuscript
  already separates accuracy screens from stability analysis; Lambda_f is proposed as an
  accuracy screen, not as a stability criterion.

## 5. Evidence classification

Mathematical (verified symbolically and checked numerically):
- Force decomposition G=-L^T f_d; J=-L^T Df/Dw L; Df/Dw formula; eigenvalues; kappa
  identity; dimensions.
- FD test confirms analytic J (relative error 2e-10 to 2e-9) and Df/Dw eigenvalues.
Numerical (observed on frozen exp5 states):
- Lambda_f and its rotational/translational split; grid maxima and substep fractions;
  comparison with omega_loc, lambda_loc, pred_rel.
Reasonable inference:
- The omission of the velocity-dependent dissipative tangent is the missing mathematical
  ingredient behind the early friction-spin dominated error found in Parts 2-3. The exact
  quantitative share of the observed tolerance failure attributable to it is not proven
  by this audit alone.
Unknown / not yet established:
- A rigorous interval-supremum version of Lambda_f and its practical tightness.
- Calibration of a practical threshold: enforcing k*Lambda_f<=0.2 would demand steps
  roughly 8-40 times smaller than g7 in the first millisecond (about 1e-7 s), far finer
  than g5-g7 which already meet the requested tolerances, because the bound ignores the
  small amplitude of the fast slip mode. A candidate controller must choose and justify
  a threshold; this is addressed in Part 5, not assumed here.
- Coupling of z-dependent derivatives of the friction force (dr/dz, dN/dz) with the z
  response; these are not included in Lambda_f.

## 6. Files
data/rate_profile_g7.csv, data/screen_rates_by_grid.csv, data/jacobian_check.csv,
data/dg_eigen_check.csv, data/rate_summary.json, data/figures/fig_rate_scales_g7.svg,
data/figures/fig_substep_k_lambda_g7.svg, logs/audit_stdout.txt, logs/audit_stderr.txt.
