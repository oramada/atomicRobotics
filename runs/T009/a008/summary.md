# T009 a008 summary: Part 4 audit of time-step control formulas (COMPLETED)

Status: analysis-only audit exit 0, stderr empty. No new trajectory, no change to the
friction law or epsilon. Full derivation and evidence in formula_audit.md.

Key results:
1. k*omega_loc bounds only the conservative translational tangent at fixed z; k*lambda_loc
   bounds only z relaxation at fixed x; predicted relative motion guards only center
   separation change k|v_j-v_i|. None contains velocity-dependent dissipative terms,
   spin/contact-point coupling, or incident-pair sums of friction stiffness.
2. From the formal friction law, the fixed-branch velocity Jacobian is
   J = -L^T Df/Dw L, Df/Dw = mu*N*(P/r - wt wt^T/r^3) + cnd*n n^T. On the tangent plane
   the pair mass-scaled operator norm is bounded by
   kf*kappa + 2*cnd/m, kappa = 2/m + |abi|^2/I + |abj|^2/I.
   Local bound Lambda_f = max_i sum_{j incident} R_ij [1/s].
   Rotational inertia contributes |abi|^2/I per particle (about 2.5/m at q~1); at t=0 the
   rotational share is 4.439e4 of Lambda_f=6.598e4 1/s (68 percent).
3. Analytic Jacobian agrees with independent central finite differences to relative
   errors 3.05e-10, 1.86e-10, 1.92e-9 at t=0, 2.93e-5 s and the min-slip node.
   The bound Lambda_f exceeds the mass-scaled spectral norm by factors 1.67, 1.46, 1.15.
4. Numerically Lambda_f is far larger than the existing rates: at t=2.93e-5 s
   Lambda_f=1.595e6 1/s (mass-scaled spectral norm 1.090e6) while omega_loc=1216 1/s and
   lambda_loc=108 1/s. k(g7)*Lambda_f reaches 8.71 at t=7.81e-5 s and 4.03 at the min-slip
   node, while k(g7)*omega=0.0059 and k(g7)*lambda=5.3e-4.
5. Across accepted substeps, k*Lambda_f exceeds 0.2 on 39-48 percent of substeps for every
   grid g3-g7; max substep k*Lambda_f = 35.7, 19.0, 9.57, 4.79, 2.40.
6. Low-slip limit: as wt->0, Df/Dw -> mu*N/eps P and Lambda_0 = mu*N*kappa/eps; mu*N/eps
   is 28-58 times the high-slip kf in the sampled nodes. Contact exit is continuous for
   friction (N->0 linearly) but normal damping switches discontinuously; screens are
   pointwise (stage/post), not interval suprema (node max vs substep-stage max differs by
   up to 3.6x), so a rigorous interval bound remains open.
7. Implication: a threshold k*Lambda_f<=0.2 would demand steps about 8-40 times smaller
   than g7 in the first millisecond and is far stricter than the observed tolerance need;
   threshold choice and cost are addressed in Part 5.

Files: formula_audit.md, pre_registration.md, src/*, data/code_hashes.json,
data/rate_profile_g7.csv, data/screen_rates_by_grid.csv, data/jacobian_check.csv,
data/dg_eigen_check.csv, data/rate_summary.json, data/figures/*.svg (2), logs/*, summary.md.
