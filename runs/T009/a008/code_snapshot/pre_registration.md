# T009 a008 pre-registration: Part 4 audit of time-step control formulas

Task T009 attempt a008. Analysis-only; reads frozen a002 exp5 g3-g7 nominal states and
substeps and the frozen a002 params (sha 81701d5d...) and physics3.py (3565b92a...),
common_t008.py (f03314de...). No new solver trajectory, no change to the manuscript
friction law or to epsilon=.005.

## Question
Appendix I (sec:num) screens use (i) k*omega_loc <= .20 with omega_loc a mass-scaled
Gershgorin bound on the conservative mechanical tangent, (ii) k*lambda_loc <= .20 with
lambda_loc the z-response relaxation bound, and (iii) predicted relative motion of any
near pair below .1h using k*|v_j-v_i|. Audit what each controls and derive the missing
velocity-dependent dissipative scale from the formal law in Appendix B (sec:physics).

## Derivation to be checked
Formal friction: f_d = -cn[-wn]_+ n + mu*N*w_t/sqrt(|w_t|^2+eps^2), w = L u with
u=(v_i,omega_i,v_j,omega_j), L row blocks [-I, skew(abi), +I, -skew(abj)].
Generalized dissipative force G = -L^T f_d. Fixed-branch velocity Jacobian
J = -L^T Df/Dw L, with Df/Dw = mu*N*(P/r - w_t w_t^T/r^3) + cnd*n n^T,
P = I - n n^T, r = sqrt(|w_t|^2+eps^2), cnd = cn if q<1 and wn<0 else 0.
Pair mass-scaled spectral norm bound: kf_ij * kappa_ij + cnd_ij*(2/m),
kf = mu*N/r, kappa = 2/m + |abi|^2/I + |abj|^2/I.
Local incident-pair bound: Lambda_f = max_i sum_{j incident to i} [kf_ij*kappa_ij
+ cnd_ij*2/m], with N = K h^3 (1-q)/(q^3 s) for q<1, zero otherwise. Low-slip limit
Lambda_0 uses kf = mu*N/eps. Dimensions: kf [kg/s], kappa [1/kg], Lambda [1/s].

## Numeric checks (all read-only)
1. Files rate_profile_g7.csv: t, omega_loc, lambda_loc, pred_rel, Lambda_f and components,
   k_cell*Lambda, low-slip ratio (mu*N/eps)/kf, per-pair N, wt, kf, pair rate.
2. screen_rates_by_grid.csv for g3-g7: node max and accepted-substep stage max of Lambda_f,
   k*Lambda_f, fraction substeps k*Lambda_f > 0.2, and stored k*omega, k*lambda.
   Substep stage scan reconstructs N and kappa from stored q_stage, d_stage, wt, wn and
   uses equal radii split r_i=r_j=s/2 (documented approximation; exact at nominal nodes).
3. jacobian_check.csv: at g7 nodes t=0, t=2.9296875e-5 and the node with minimum slip on
   any pair, compare analytic J with independent central finite differences of the
   generalized force (step 1e-7*max(|u|,1)); report relative Frobenius error, mass-scaled
   spectral norm, Lambda_f bound and current screen values times k(g7).
4. dg_eigen_check.csv: analytic vs independent finite-difference eigenvalues of Df/Dw.
5. Figures: fig_rate_scales_g7.svg, fig_substep_k_lambda_g7.svg.

## Rules
No thresholds changed, no parameter fitted, no manuscript formula modified. Conclusions
separate mathematical identities, numerical evidence, reasonable inference and unknowns.
