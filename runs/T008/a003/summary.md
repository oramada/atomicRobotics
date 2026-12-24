# T008 a003 Summary - Layer 1 PASS (static algebra, independent reference, single-step)

## Status

PASS. Layer 1 passed all pre-registered gates A/B/C/D. This attempt supersedes the failed a002 IO
run and uses the identical physics, states, solver settings and thresholds; only numpy-to-native
conversion in the IO helpers was added, and the section D code tolerance was aligned to the
documented 1+1e-10 (strictly tighter than a002 code's 1+1e-9).

## Frozen inputs (data/code_hashes.json sha256 2bdb4da8bad5a96b9c76aa6eb85a805eb311acadce13e1ca28ee15e4ef225ab1)

- pre_registration.md 30a0b5c7..., params/layer1_params.json 045620fa...
- src/common_t008.py 09d341c0..., src/physics3.py 3565b92a... (same core as a002),
  src/ref3.py a8f372e6... (same independent reference as a002),
  src/layer1_checks.py 6415149b..., src/test_layer1.py bdf22a7b...
- byte-identical code_snapshot/
- Three registered states: multi_contact_3d (all q<1), cohesive_3pair (all 1<q<1.2),
  mixed_three_regimes (one compressed, one cohesive, one beyond cutoff).

## Gate results (authoritative: data/layer1_summary.json, all_layer1_pass=true)

Section A - independent pure-Python reference ref3 vs author atomlab.material.internal; also
internal balance checks; all 3 states PASS:
- potential abs error <= 6.78e-21; force rel <= 2.14e-16; torque rel <= 3.47e-18;
  z-gradient rel <= 3.39e-21; rate rel <= 1.83e-16; drive rel <= ~1e-16; loss rel <= 8.33e-17.
- net internal force norm <= 2.48e-16 (scaled); net torque about origin incl. spin <= 3.98e-18;
  dissipative mechanical power + contact loss residual <= 8.33e-17.
- coverage gates: all True (multi_contact_3d all q<1; cohesive_3pair all 1<q<1.2;
  mixed_three_regimes exactly one pair per regime).
- per-pair loss sum equals total loss within 1e-14 relative.

Section B - gradients, one-sided boundaries, discrete gradient:
- central FD of total potential vs analytic conservative force / z-gradient on 2 smooth states:
  boundary margin >= 0.0504; rel_force max 8.48e-10; rel_zgrad max 7.72e-11 (gate 1e-5).
- one-sided limits at q=1 and q=1.2 (q +/- 1e-9) vs expected: max abs error 3.00e-6 (gate 1e-3).
- pairwise discrete gradient endpoint work identity on 6 state-pair cases: |work_err| <= 1.36e-20
  (gate 1e-14 + 1e-12*|dU|).

Section C - single accepted three-particle implicit DG step (multi_contact_3d and
mixed_three_regimes at k=1e-4 and 5e-5, constant u, dissipation on); 4/4 PASS:
- newton_scaled_resid <= 1.92e-13 (gate 1e-12);
- stage net internal force rel <= 3.88e-17; stage net torque incl. spin rel <= 3.33e-17;
- per-pair D_cn>=0, D_ct>=0, D_resp>=0; total D_contact equals sum over 3 pairs;
  author stage loss matches D_contact/k within 1.11e-16 relative;
- pairing residuals max <= 5.65e-18 (gate 1e-16); |R_disc| <= 6.04e-18 (gate 1e-14);
  normalized energy residual <= 6.04e-18 (gate 1e-10);
- dP_norm <= 3.70e-20, dL_norm <= 1.67e-21 (gate 1e-12);
- independent endpoint energy change equals delta_E within 1e-14.

Section D - static local time-step bounds versus full matrices:
- 203 states checked (3 registered + 200 deterministic random legal states, seed 20261224);
  all PASS.
- max ratio ||M^-1/2 H_mech M^-1/2||_2 / omega_sq_bound = 1.0000000000000009;
  max spectral radius(D^-1 Hzz) / lambda_loc = 1.0000000000000002;
  max relative difference analytic_bounds3 vs independent ref_bounds formula = 5.00e-16.
- Note: these bounds are pointwise at evaluated checkpoints (step start, candidate stage midpoint,
  candidate endpoint), not a continuous-time supremum over the step; Layer 2 scheme C will use them
  as screen/post-check rejection criteria with bisection and is not permitted to claim more.

Unit tests: `python -B -m unittest discover -s src -p test_layer1.py -v`: 7 tests OK, exit 0.
Logs in logs/layer1_stdout.txt (792 bytes), logs/layer1_stderr.txt (empty),
logs/unittest_stdout.txt (36 bytes), logs/unittest_stderr.txt (run log, brief).

## Known cosmetic discrepancy (no gate impact)

to_native converts numpy scalars by calling float(...)/item(); however numpy.float64 passes
isinstance(float) before the converter, so two CSV tables (fd_gradient.csv columns
max_force_fd_err/max_zgrad_fd_err/rel_force/rel_zgrad and bounds_matrix_check.csv columns
lambda_loc/ratio_resp/formula_rel) display cells as `np.float64(...)` text. All numeric values are
correct and identical to a002; layer1_summary.json contains plain JSON numbers with zero `np.`
mentions. Downstream readers should parse these two CSV columns by stripping the redundant
`np.float64(...)` wrapper or use layer1_summary.json. The IO converter will be fixed in the Layer 2
engine before writing its tables; no Layer 1 gate or result changes.

## Conclusion

The three-particle 21-unknown implicit midpoint / pairwise discrete-gradient core matches an
independent pure-Python implementation and the author's material kernel to roundoff, conserves
linear/angular momentum and energy to single-step rounding, splits every contact pair's
dissipation once, and the derived multi-neighbor local-rate bounds contain the full 9x9 mechanical
and 3x3 response Hessian matrices on 203 checkpoint states. Only Layer 1 static/single-step
evidence exists; trajectory accuracy and multi-contact behavior still require Layer 2 experiments.
