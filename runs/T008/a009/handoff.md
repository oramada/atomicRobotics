# T008 English Handoff - Three-Particle Coupled Motion and Multi-Contact Verification under Law D

Scope label: minimal three-particle verification of Law D forces, torques, internal response,
energy accounting, multi-contact event handling and symmetry/invariance under scheme C.
NOT production solver acceptance. No extension to larger particle systems, no robot tasks and no
morphology optimization were performed. Manuscript, author code, T006 and T007 sealed files and
verdicts were not modified.

## Question

T008 asked, under the E000232 review decision that scheme C is the formal research baseline and
scheme B is auxiliary only:

1. Record three T007 errata in a fresh T008 appendix: separate contact entry/exit/total crossing
   counts; repair `max_nf_depth_attempted` and add a regression test; replace the claim that no
   self-consistent solution exists at the original step length by the finite-search wording.
2. Verify three-particle force/torque superposition, no double or missing energy accounting,
   simultaneous multi-contact integration, left-right symmetry preservation, particle-number and
   pair-order invariance, reduction to verified two-particle cases, and cost/failure changes.
3. Layer 1 (must pass before formal trajectories): independent reference for potentials, forces,
   torques, internal gradients, per-pair and total dissipation; author `material.internal`
   cross-check; finite-difference conservative forces and discrete-gradient endpoint identity;
   one-sided limits at q=1 and q=1.2; single-step energy/momentum/angular momentum checks.
4. Re-derive and statically verify three-particle local frequency/response bounds including all
   pairs incident on the same particle; state clearly which bounds are checkpoint-only.
5. Layer 2: seven experiment classes across three successively halved grids (degenerate
   two-particle, symmetric squeeze, sequential collision, equilateral contraction, friction and
   spin, broadcast drive, near-simultaneous sensitivity), plus six label permutations, pair-order
   reverse, rigid translation/rotation invariance and event records separating entry/exit.
6. Freeze all parameters, grids, gates and failure rules before formal runs; do not relax gates;
   report failures honestly; preserve failed attempts; answer nine plain-language questions for
   Philip in Chinese.

## Source

- Manuscript (read-only): `Atomic_Robot_Execution_Kit/Atomic_Robot_Execution_Kit/protocol/
  Atomic_Robot_Mechanism_Discovery.tex` (sha256 unchanged `7ecdd8958768189d01b9d7f141e7d6e5
  1910b27ee20eca6d818636aee7c5ca14`): pair potential A(q), cohesion B(q) lines 528-537;
  contact damping/friction lines 546-558; dissipative power lines 566-570; internal response
  flow lines 577-583; pairwise work/energy audit lines 1167-1192; `Time grids` line 1196;
  acceptance tests line 1199.
- Author kernel (read-only): `.../atomlab/material.py`, `internal(x,v,spin,z,c,u,gamma,p)`
  (sha256 unchanged `7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c`).
- Law D parameters used: h=0.025, lambda=0.12, rho=8, K=20000, Gamma=0.25, delta=0.2,
  mu=0.65, epsilon=0.005; v_h=4*pi*h^3/3; m=rho*v_h; I=0.4*m*h^2; r_i=h*exp(lambda*z_i);
  q=d/(r_i+r_j); A(q)=0.5*[1/q-1]_+^2; B(q)=1 for q<=1, smooth quartic decay to 0 at q>=1.2;
  U_ij=K*h^3*A(q)-Gamma*h^2*b_i*b_j*B(q); c_n=0.5*h^2*sqrt(rho*K); friction
  f_t=mu*n_load*wt/sqrt(|wt|^2+epsilon^2); response flow
  v_h*eta_i*dz_i/dt + dU/dz_i + N(z_i) ni p_i with p_i=v_h*chi_i*gamma_i*u(t).
- T006 sealed reference (read-only): `runs/T006/a005/src/dg_solver.py` sha256
  `f0da37883fb7089908ff7533a138d7247751d9bc24adaf88307d1e4e46afd34f`; reference cases
  `enter` and `drive_near` from `runs/T006/a005/params/cases.json`.
- T007 sealed reference (read-only): `runs/T007/a004/data/runs/C_enter_g{1,2,3}_*` and
  `C_drive_near_g{1,2,3}_*`; T007 review E000232.
- T008 attempts (all under `runs/T008/`, manifests listed in `a009/manifest_index.md`):
  a001 errata; a002 failed Layer 1 IO; a003 Layer 1 PASS; a004 Layer 2 engine validation PASS;
  a005 formal 38-run execution (COMPLETED) but acceptance FAILED due analyzer defects plus
  genuine exp5 convergence failure; a006/a007 failed analyzer startups (path bugs); a008
  corrected analysis of a005 frozen raw runs plus post-hoc exp5 grid4 diagnostic.
- Ledger events for T008: E000233 through E000276 before this handoff attempt; a009 freeze,
  seal and READY_FOR_REVIEW follow.

## Method

### Errata (a001)

`a001/errata_t007.md` records: (i) T007 B/C `drive_near` counts are 9 entries, 9 exits and
18 total crossings (not 18 entries); (ii) T007 `max_nf_depth_attempted` was never updated, so
stored 0 means unknown; corrected T007 value is 1; (iii) T007 non-existence wording is replaced
by "within the executed branch solves and finite initial-guess searches no self-consistent
solution was found", with field observations unchanged and no proof of non-existence claimed.
No T006/T007 history was edited.

### Layer 1 (a003, PASS)

Three registered three-particle states (all q<1; cohesive all pairs 1<q<1.2; one pair per
regime) tested with independent pure-Python reference `ref3.py` (no solver core imports) and
author `material.internal` cross-check, state gradients by central finite differences away
from switches, one-sided limits at q=1 and q=1.2, pairwise discrete-gradient endpoint identity,
single accepted 21-unknown implicit midpoint steps (k=1e-4 and 5e-5), and static bound checks.

The 21-unknown core `physics3.py` uses pair order once per unordered pair (forward
(01,02,12) or reverse), accumulates pair forces with equal-and-opposite assignment and torques
about particle centers, sums internal z-gradients over all incident pairs, counts each particle
self-potential once and each pair potential once, assigns drive and response damping per
particle, and counts contact dissipation once per pair. Residual scaling is mass-, inertia-
and response-normalized; Newton uses FD Jacobian with Armijo line search, tolerance 1e-12.
`analytic_bounds3(x,z,c,p)` derives omega_sq_bound=(2/m)*max_i sum_j max(|U_dd|,|U_d|/d) and
lambda_loc=max_i (|Hzz_ii|+sum_j|Hzz_ij|)/(v_h*eta_i) and was checked against explicit
9x9 mass-normalized mechanical Hessian and 3x3 response matrices on 203 checkpoint states.
These bounds are pointwise at the evaluated checkpoint (step start, stage midpoint, endpoint),
not a continuous supremum over an interval.

### Layer 2 engine (a004, PASS)

`engine3_c.py` implements scheme C: fixed control clock 0.01 s, base cell k=0.01/32=3.125e-4
(grid 1), grid 2 and 3 halve k and screen limits (0.2/0.1/0.05 for k*omega and k*lambda;
2.5e-3/1.25e-3/6.25e-4 for predicted/actual relative motion). Interval priority:
pre-screen at interval start; one 21-unknown joint solve; exact command-kink split; Newton
failure rollback and bisection up to 16 extra levels (fault after 16); contact/cutoff switch
bisection up to event depth 10 then accepted minimum bracket; post-check using analytic stage
and endpoint bounds plus row k_omega/k_omega_post and k_lambda/k_lambda_post at the active grid
limit; only accepted leaves enter state and energy ledgers. Screens have a floor k_cell/2^20.
Failures reject candidate intervals; rejected Newton candidates are logged separately and never
enter energy ledgers. `max_nf_depth_attempted` is updated at every candidate interval entry;
max attempted, max accepted, failed-candidate count and bisection splits are stored separately.
Outputs per run: substeps, trajectory, nominal_states, cells, rejected, events (per pair entry,
exit, stage excursion with pair ids, t brackets, pre/stage/post states, concurrent pair status,
depth and retry metadata), newton_failures, splits, summary_core.
Validated by 7 unit/regression tests: ASCII/compile, parameter legality and 30 formal + 8
invariance run plan, u(t) and event classification, one-cell smoke, Newton-depth regression
(recovered depth 1; forced always-fail hits cap 16 with attempted=16, accepted=0, 17 failed
candidates, splits=16), pre-screen floor fault, and guard errors.

### Formal runs and analysis (a005 runs; a008 corrected analysis)

38 frozen runs (30 formal = 10 cases x 3 grids; 8 invariance at grid 1 and T=0.0025) executed
sequentially with locked interpreter. a005 analyzer had three defects (CSV header from first
row for mixed-schema tables; exp4 entry-time spread across two epochs; invariance baseline
events/ledger not truncated at T_inv); a005 was sealed as failed acceptance attempt without
editing it. a006 and a007 froze corrected analyzers but failed at startup on run_index paths;
both are sealed failures. a008 fixed the path (`RAW_ROOT.parent/run_index.csv`) and reran the
corrected analysis read-only on the exact a005 frozen runs with identical gates. a008 also ran
one clearly labeled post-hoc diagnostic: exp5 at grid 4 (k=3.90625e-5, limits halved again),
not part of any gate.

Preregistered gates (a005 params/gates_layer2.json sha 0d3c1ac4...; identical copy in a008):
Newton scaled residual <=1e-12; per-step normalized energy residual <=1e-10; cumulative
normalized energy residual <=1e-10; linear momentum relative drift <=1e-6 (with scale floor);
angular momentum relative drift <=1e-6; k*omega and k*lambda within grid limits (1+1e-12);
pair-work residual <=1e-12; net stage force and torque <=1e-8; |z|<1; minimum pair distance
>=0.035; dissipation nonnegative; burn-in floors for convergence; symmetry, invariance,
coverage and reference thresholds as listed in the table below. Thresholds were never changed.

## Expected vs observed

### Layer 1 (a003; all PASS)

- Section A: potential abs error <=6.78e-21; force rel <=2.14e-16; torque rel <=3.47e-18;
  z-gradient rel <=3.39e-21; internal rate rel <=1.83e-16; loss rel <=8.33e-17; net internal
  force norm <=2.48e-16; net torque incl. spin <=3.98e-18; dissipative power + loss residual
  <=8.33e-17; all coverage flags true.
- Section B: central FD vs analytic force rel <=8.48e-10 and z-gradient rel <=7.72e-11 with
  boundary margin >=0.0504; one-sided q=1 and q=1.2 limits max abs error 3.00e-6 (gate 1e-3);
  pairwise discrete-gradient work error <=1.36e-20 (gate 1e-14).
- Section C: 4/4 single steps PASS; Newton residual <=1.92e-13; stage net force rel <=3.88e-17;
  stage net torque rel <=3.33e-17; per-pair D_cn, D_ct, D_resp nonnegative and total contact
  dissipation equals sum over pairs (no double counting); normalized energy residual
  <=6.04e-18; |R_disc| <=6.04e-18; dP_norm <=3.70e-20; dL_norm <=1.67e-21.
- Section D: 203/203 bound checks PASS; max Hessian ratio 1.0000000000000009; max response
  ratio 1.0000000000000002; formula relative difference <=5.00e-16. Scope remains checkpoint
  bounds only (not an interval supremum). Unit tests 7/7 OK. Note: a003 CSVs contain some
  `np.float64(...)` display strings in two files; JSON summary is clean and values are correct;
  the IO converter was fixed from a004 onward.

### Engine validation (a004)

7/7 tests PASS; one-cell smoke COMPLETED with Newton residual 1.57e-15, k*omega 0.0293,
k*lambda 5.75e-4, ledger gap 3.35e-20; depth-counter regression checks pass as described above.
No formal trajectories in a004.

### Formal run numerical gates (a008 corrected analysis; 38/38 pass)

- max Newton scaled residual 9.990e-13 (limit 1e-12)
- max per-step normalized energy residual 3.642e-15; max cumulative 1.266e-14 (limit 1e-10)
- max pair-work residual 2.910e-17 (limit 1e-12)
- max k_omega 0.18990 (grids 1/2/3 limits 0.2/0.1/0.05); max k_lambda 0.016917
- max linear momentum relative drift 1.017e-15; angular momentum 4.901e-17 (limit 1e-6)
- max |z| 0.15506; minimum pair distance 0.045991 (core fault 0.035)
- max net stage force norm 2.225e-16; torque 4.743e-16 (limit 1e-8)
- zero nonfinite states, zero z-clipping, zero core-separation faults, zero contact or cutoff
  stage excursions, all 38 status COMPLETED.

### Seven experiment classes (grid 3 values unless noted; all grids in a008/data/)

| Class | Observed behavior (OBSERVED) | Coverage | Result |
|---|---|---|---|
| exp1 degenerate two-particle | enter: 1 contact entry + 1 exit, 1 cutoff entry; drive_near: 9 entries + 9 exits (18 crossings), 0 cutoff; far pairs 02/12 min q 8.95-9.02 with zero events; same-step vs T006 solver at k=1e-5 accepted both and state diff 0.0; final state vs T007 C: dx<=2.3e-14, dv<=6.3e-14, dw<=1.7e-12, dz<=4.6e-14, event counts equal | Yes | PASS |
| exp2 symmetric squeeze A->B<-C | max |x_B| 3.22e-15, |v_B| 3.43e-13; mirror errors x<=3.22e-15, v<=3.43e-13, w=0.0, z<=3.49e-13; pairs 01 and 12 each 1 entry + 1 exit with identical entry times (0.0 difference); no symmetry enforcement used | Yes (2 simultaneous pairs, 46/87/163 steps) | PASS |
| exp3 sequential collision A->B, C | pair 01 entry 0.028524 before pair 12 entry 0.07019-0.07021; pair 02 has zero contact events; 2 entries + 2 exits, 2 cutoff entries | Yes | PASS; no Newton's cradle assumed |
| exp4 equilateral triangle contraction | side spread <=9.82e-14, z spread <=2.00e-13, COM pos <=9.16e-17, COM vel <=2.29e-15; two simultaneous entry epochs (t~0.02862 and ~0.06772), each pair 2 entries/2 exits, per-epoch spread 0.0; all-3-contact steps 60/106/192 | Yes | PASS |
| exp5 friction and spin (3D, all pairs initially overlapping) | 3 simultaneous contacting pairs, all 3 friction-active; 0 contact entries, 3 exits, 1 cutoff exit; max spin 9.29-10.28; max Newton residual 7.05e-13; all numerical gates pass | Yes | Coverage PASS; **convergence FAIL at registered grids** (see below) |
| exp6 broadcast drive | 7 entries + 7 exits (pair 01: 3/3; pair 12: 4/4), max 2 simultaneous pairs; final z spread 0.1444; per-particle drive work J [5.3292e-6, 9.086e-8, 7.247e-7], D_resp [4.5585e-6, 9.385e-8, 6.765e-7]; signed work: sum-then-split positive 6.14639e-6, negative part -1.653e-9, stepwise aggregate positive 6.14474e-6, negative 0.0; Newton failure candidates 13/10/6, max attempted depth 8/4/3, accepted depth 8/4/3, all recovered; different local responses reflect different c and gamma | Yes | PASS; driven response only, not autonomous motion or propulsion |
| exp7 near-simultaneous sensitivity (eps=1e-8) | a_in, c_in_mirror, a_out each 2 entries + 2 exits; mirror relation a_in vs c_in_mirror max errors x<=3.65e-15, v<=3.30e-13, w=0.0, z<=3.24e-14; max |v_B| ~4.37e-7, final v_Bx has opposite sign for a_in (+2.786e-8) vs a_out (-2.786e-8); no chattering or extra contact-stage excursions | Yes | PASS; resolved physical sensitivity, not numerical blow-up |

### Invariance (grid 1, T_inv=0.0025, baseline truncated)

All 6 permutations, pair-order reverse and rigid transform PASS: state differences
dx<=6.38e-16, dv<=1.83e-13, dw<=1.39e-12, dz<=6.18e-15; ledger max relative 1.05e-12 and
max absolute 3.22e-16 (limits 1e-6 / 1e-14); events in window 3 per run with equal keys and
zero time difference. Exact identity permutation difference 0.0. No label or pair-order effect
above machine roundoff.

### Same-step and two-particle reference

Same-step consistency at k=1e-5 PASS for enter and drive_near (both accepted; x/v/w/z
differences 0.0; Newton residuals <=1.86e-14). Two-particle reference vs T007 scheme C PASS
for both cases and all three grids (6/6 rows; final differences and event counts above).

### Cost (a008/data/cost_comparison.csv; T007 scheme C vs T008 scheme C)

| Case | Grid | 3-particle wall s | 2-particle wall s | wall ratio | substeps 3 vs 2 | solves 3 vs 2 | Newton iters ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| enter | 1 | 3.656 | 0.881 | 4.152 | 235 vs 235 | 265 vs 265 | 1.000 |
| enter | 2 | 7.988 | 1.998 | 3.998 | 440 vs 440 | 470 vs 470 | 0.997 |
| enter | 3 | 13.941 | 3.790 | 3.678 | 850 vs 850 | 880 vs 880 | 0.989 |
| drive_near | 1 | 31.892 | 8.569 | 3.722 | 1581 vs 1581 | 1762 vs 1762 | 1.000 |
| drive_near | 2 | 54.822 | 12.967 | 4.228 | 2981 vs 2981 | 3162 vs 3162 | 1.000 |
| drive_near | 3 | 86.898 | 25.977 | 3.345 | 5784 vs 5784 | 5967 vs 5967 | 0.999 |

Three-particle wall time is 3.3-4.2 times the two-particle scheme-C cost with identical
substep/solve counts; extra cost is in larger joint solves (21 vs 14 unknowns), Jacobian work
and scheme-C post-checks. exp6 was the most expensive three-particle case (55.1 s at grid 3)
because of 7 contact transitions and up to depth-8 Newton retries. Post-hoc exp5 grid4 cost
4.34 s for 128 cells.

### Formal gate summary (a008)

all_runs_numeric_pass=True (38/38), symmetry_all_pass=True, coverage_all_pass=True,
same_step_all_pass=True, two_particle_reference_all_pass=True, invariance_all_pass=True,
convergence_all_pass=False (only exp5_friction_spin), all_layer2_pass=False.
No threshold was changed or relaxed.

### Genuine failure: exp5_friction_spin convergence

Registered convergence rule uses RMS differences at exact grid-1 times:
D12 (grid1 vs grid2) and D23 (grid2 vs grid3), requiring D23 <= finest tolerance
(x 1e-5, v 1e-3, w 1e-2, z 1e-5) and D23 < D12 or D12 <= floor. Observed:
x 4.029e-6 -> 2.884e-6 (pass); v 5.104e-3 -> 4.006e-3 (rule true, finest 1e-3 FAIL);
w 0.4881 -> 0.3685 (FAIL, ratio 0.755, tolerance 1e-2); z 6.616e-5 -> 6.944e-6 (pass).
The discrepancy is concentrated in the initial t<~1.8e-3 s strong-overlap spin/friction
transient: max |dw| between grids 2 and 3 is 1.873 rad/s at t=3.125e-4, 1.435 at 6.25e-4,
0.727 at 1.25e-3, 0.0442 at 1.875e-3 and 0.0442 at final t=0.005; final w differs by 0.041
rad/s. All runs respected the registered local screens (grid 3 max k_omega 0.04752 vs 0.05,
max k_lambda 0.004234 vs 0.05) and had no Newton failure. Note `analytic_bounds3` depends
only on x and z (conservative potential Hessian and z-response Hessian), so it does not bound
the velocity-dependent damping or regularized friction Jacobian.

Post-hoc grid4 diagnostic (not a gate): COMPLETED, 128/128 cells, 213 substeps, 85 splits,
4.34 s, max Newton residual 9.967e-13, max k_omega 0.02376 (<0.025), max k_lambda 0.002117,
same event counts. D34 rms: x 1.40e-7, v 6.331e-4, w 0.06629, z 1.31e-6. Ratios D34/D23 are
0.158 (v) and 0.180 (w), versus 0.755 for D23/D12 on w. At grid4 the v error is below 1e-3;
w is still above 1e-2 and would need roughly 2-3 more halvings under the observed ratio.
Interpretation: this is an under-resolved high-slip friction/spin transient, not an energy or
solver-convergence defect; the preregistered gate remains FAIL and exp5 trajectory accuracy is
not established by these grids.

## First discrepancy

1. The first discrepancy was in the a005 analysis artifact, not in the raw trajectories:
   mixed-schema CSV headers blanked exp4 symmetry and coverage detail columns; the exp4 check
   took max-min over two distinct simultaneous-contact epochs; invariance compared baseline
   events and full-T ledger beyond T_inv=0.0025. These were fixed only in a008 (a006/a007
   failed on path mistakes and are preserved as failed attempts). After correction, symmetry,
   coverage and invariance pass; raw runs and gates were unchanged.
2. The only genuine scientific gate failure is exp5 convergence at the registered three grids
   (v and w at grid 3). The post-hoc grid4 run reduces v below tolerance but leaves w at
   0.066, consistent with slow decay (~0.18 per halving) of a short spin/friction transient.
   This is a limitation of grid resolution relative to the friction Jacobian not included in
   the conservative screen bounds, not evidence of a wrong D-law formula. It remains
   unresolved at the preregistered grid set.
3. Separately, the T007 reporting defects (entry/exit counts, max_nf_depth_attempted, wording
   on root existence) are corrected in a001 and verified live in T008: `max_nf_depth_attempted`
   now reports 1 on exp1_drive_near and 8/4/3 on exp6, while the regression stub reaches the
   cap of 16 and faults correctly.
4. No other failures: all 38 runs completed; all numerical, symmetry (except the fixed analyzer
   bug), coverage, same-step, reference and invariance checks pass; no core distance, z-bound,
   nonfinite, or Newton-cap faults; no contact/cutoff stage excursions.

## Reproduce

Use the locked interpreter with bytecode disabled, and run each script from its attempt
directory (`E:/.../runs/T008/aNNN`) so `attempt_root()` resolves there:

    set PYTHONDONTWRITEBYTECODE=1
    set PY=C:/.../runs/T002/a003/.venv/Scripts/python.exe
    cd runs/T008/a003 && %PY% -B src/layer1_checks.py > logs/layer1_stdout.txt 2> logs/layer1_stderr.txt
    cd runs/T008/a003 && %PY% -B -m unittest discover -s src -p test_layer1.py -v
    cd runs/T008/a004 && %PY% -B -m unittest discover -s src -p test_a004.py -v
    cd runs/T008/a005 && %PY% -B src/run_layer2.py > logs/run_layer2_stdout.txt 2> logs/run_layer2_stderr.txt
    cd runs/T008/a008 && %PY% -B src/analyze_layer2.py > logs/analyze_stdout.txt 2> logs/analyze_stderr.txt
    cd runs/T008/a008 && %PY% -B src/diag_exp5_grid4.py > logs/diag_stdout.txt 2> logs/diag_stderr.txt
    cd runs/T008/aNNN && sha256sum -c SHA256SUMS.txt

a008 analysis reads a005 raw runs read-only; it does not write into a005. The frozen hashes for
each attempt are in `data/code_hashes.json`. Expected outputs: a003 `all_layer1_pass=True`;
a004 7/7 tests and smoke COMPLETED; a005 `ALL RUNS EXECUTED: 38 completed, 0 failed`; a008
flags all True except `convergence_all_pass=False` (exit 1 for that flag); a008 diag
`DIAG_STATUS COMPLETED`. `a005/summary.md` and `a008/summary.md` give the full gate tables.

## Evidence

- a001 (`runs/T008/a001/SHA256SUMS.txt` sha256 `9b4e6c35a4e4d22bd9b5ba9d2876d4f46209cf294
  da61d4ec5bdd42e510cb8a1`): `errata_t007.md`, `summary.md`.
- a002 failed attempt (manifest `ddd4dc4e0d4c7e2a1ee811dcc49f955a975c44d5ff9b98a8bb93b4524d
  5f28d2`): Layer 1 first run crashed on JSON serialization; preserved; superseded by a003.
- a003 Layer 1 PASS (manifest `da199c7aba80504201181c91925f1d5b4b895646b228f0c7c652de31418
  c33c2`): `data/layer1_summary.json`, `logs/`, 7 unit tests.
- a004 engine PASS (manifest `37cc77fed23f3ba9806f51a8ef04ecfa425f3eacee7679748a689fcc26116
  740`): `params/experiment_params.json`, `src/engine3_c.py`, 7 tests, smoke raw outputs.
- a005 formal 38 runs, acceptance FAILED (manifest `9b5800546a20dadfc03d5d950626fa29c23fb11b
  17bf1a1f2e7344c27d129f73`, 377 files; 342 raw files under `data/runs/`): all raw trajectories,
  events with pre/stage/post states, cells, rejected, newton_failures, splits, summaries and
  frozen analyzer outputs; `summary.md` documents the analyzer defects and exp5 failure.
- a006/a007 failed analyzer startups (manifests `4fad4cf5f4d2d4e80835fb3c3f3ff2b48ff283cf84
  14bbe7d55e8e15677f5a55` and `76d7585ece2cf8bd040a36a9438aed33ea712a56b17cfbb1052b0410e95ff
  e0b`): preserved with logs, no outputs.
- a008 corrected analysis + diagnostic (manifest `a16e0e084c28bcea8fcf7cfaa544fa035f7cc12f6
  5dfa175a13309e3c1623bfa`, 44 files): `data/analysis_summary.json`,
  `data/gates_by_run.csv`, `data/convergence.csv`, `data/symmetry.csv`, `data/coverage.csv`,
  `data/same_step_consistency.csv`, `data/two_particle_reference_compare.csv`,
  `data/invariance.csv`, `data/cost_comparison.csv`, `data/events_by_run.csv`,
  `data/diag_exp5_grid4_summary.json`, diagnostic raw files under `data/diag_root/`.
- a009 (this handoff): `handoff.md`, `manifest_index.md`, `SHA256SUMS.txt` generated and
  verified at seal; manifest sha256 and file count recorded in ledger OBS after sealing.

All old attempts (T006, T007, T008 a001-a008) are read-only; manuscript and author code were
never modified; all failed attempts remain in place for independent review.

## Question for Omar

1. Do you agree that exp5_friction_spin must be reported as an unresolved convergence failure
   at the preregistered three grids, with grid4 showing v resolved but w still above tolerance,
   and that this failure cannot be waived by energy/momentum/symmetry successes?
2. Should a future, separately preregistered task add a friction/damping-aware local rate bound
   (for the velocity-dependent Jacobian, complementing the current x/z-only conservative
   bounds), or should high-overlap high-spin friction states be explicitly excluded from the
   validated regime pending such work? We did not modify the current method or gates.
3. Is the T008 evidence sufficient to proceed to more-particle experiments? Our current
   recommendation is no blanket approval: only well-resolved low-spin/non-overlapping regimes
   are supported by T008; the general exp5-class regime and all N>3 cost/bound derivations
   remain open. Please advise the priority and scope for a future task.
4. Do you accept the invariant interpretation that exp6 shows driven, material-parameter-
   dependent local responses and mutual contact influence, not autonomous motion and not
   center-of-mass propulsion; and that near-simultaneous sensitivity in exp7 is resolved
   physical sensitivity (opposite-sign final v_Bx) rather than numerical instability?
