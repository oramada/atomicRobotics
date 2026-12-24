# T009 a009 Part 5 pre-registration: three time-stepping strategies

Task: T009 three-particle multi-contact friction and spin accuracy diagnosis and
time-step control verification, Part 5 (three time-stepping strategies) and
Part 9 (accuracy and cost comparison). Part 1 reference (a002, grid 7,
k = 4.8828125e-6 s, provisional) is already sealed and read-only. Part 4
derivation (a008) found that the three original scheme-C screens
(k*omega_loc <= 0.2, k*lambda_loc <= 0.2, predicted relative motion < 0.1 h)
do not contain a velocity-dependent dissipative friction rate, derived the local
dissipative bound Lambda_f, and verified it by finite differences. This attempt
pre-registers three strategies and compares them on the unchanged exp5 case.

## Frozen inputs (read-only)

- a002 Part 1 params: runs/T009/a002/params/p1_params.json
  sha256 81701d5de414ad5dd946388e1772bfa65b64fb436b40dca5bc906bded6e95e7b
  (identical physics, solver and exp5 case to T008 a005).
- a002 runs p1_exp5_g3..g7 (data/runs/*, summary_core) are used as the
  T009-A uniform-refinement baseline and cost curve; they are not modified.
- a008 formula audit (runs/T009/a008) supplies the Lambda_f definition and its
  numerical values; no new physical formula is introduced here.
- T008 a005 T009-a008 review directories are never modified.

## Engine used

All new runs use the frozen scheme-C engine src/engine3_c.py for T009-B
(byte-identical to the T008/a002 engine, sha256 50196235...) and
src/engine3_fric.py for T009-C. engine3_fric.py is a copy of engine3_c.py with
exactly these additions:

1. function friction_rate_bound3(x, z, v, w, c, p) computing
   Lambda_f = max_i sum_{j incident i} [ kf_ij * kappa_ij + cnd_ij * (2/m) ]
   with kf_ij = mu * N_ij / sqrt(|w_t_ij|^2 + eps^2),
   kappa_ij = 2/m + |a_bi|^2/I + |a_bj|^2/I,
   cnd_ij = cn if (q_ij < 1 and wn_ij < 0) else 0,
   using the unchanged formal contact law and the unchanged stage quantities
   from physics3.stage_contact_pair (N, w_t, wn, q); no physical formula,
   tolerance, material parameter or contact-switch rule is changed;
2. an additional optional local limit lim_friction (default 0.0 disables it)
   checked at the existing pre-screen (state at interval start) and at the
   existing post-screen (midpoint state and state_p); the candidate is
   subdivided by the existing halving mechanism if duration * Lambda_f exceeds
   the limit; rejected candidates never update state, energy or ledgers;
3. counters n_friction_pre_rejects, n_friction_post_rejects,
   n_friction_splits and stored diagnostic columns fr_rate_stage, k_fr_stage,
   k_fr_post_max, max_fr_rate_stage, max_k_friction.

Newton tolerance stays 1e-12, extra bisection and event logic are untouched.

## Strategies

### T009-A: uniform refinement (reliability and cost baseline)

Existing a002 scheme-C runs g3..g7 (k_max = 7.8125e-5 down to 4.8828125e-6
with all local limits halved at each level) on unchanged exp5. No new runs.

### T009-B: early-window local refinement (diagnostic only)

Pre-registered window: t in [0, t_win), t_win = 9.375e-4 s (= 0.0009375 s),
equal to 12 grid-3 nominal cells, 24 grid-4 nominal cells and 192 grid-7
nominal cells. Inside the window the run uses grid-7 step size and grid-7
limits, i.e. the same controller as T009-A grid 7, so the window trajectory is
expected to coincide with the grid-7 trajectory to machine precision. From
t_win the run restarts scheme C at base grid 3 or base grid 4 with that grid's
step and limits, using the exact final state of the window segment as initial
state. The two pieces are concatenated into combined nominal-state and
trajectory CSV files (boundary state at t_win kept once). T009-B is a
diagnostic probe of how much accuracy comes from the early window alone; it
must not be described as a general final method.

### T009-C: friction and rotation aware adaptive scheme-C candidate

Base grid 3 or 4 (unchanged k_max and unchanged omega/lambda/rel-motion
limits) plus the additional local limit k * Lambda_f <= 1.0 evaluated at the
pre-screen and post-screen. Threshold pre-registered from the implicit
midpoint amplification factor R = (1 - x/2)/(1 + x/2) with x = k * Lambda:
for x <= 1, |R| in [1/3, 1] with no sign oscillation and a local fast-mode
amplitude error of about 3.5 percent; x = 0.2 would force steps 5x smaller
than needed by this criterion. The threshold is a mathematical stability and
accuracy criterion, not fitted to the exp5 trajectory; no time, particle index
or known event is hard-coded. Only currently available state variables are
used. T009-C succeeds as a candidate only if the pre-registered acceptance
below is met; otherwise the failure evidence is reported without claiming a
low-cost method.

## Acceptance and comparison (pre-registered)

Tolerances (unchanged from T009): x 1e-5, v 1e-3, w 1e-2, z 1e-5.

Primary acceptance for a strategy: relative to the grid-7 reference on the
same exp5 case, both the dense natural-common-time RMS difference and the
early-window S1 (t <= 3.125e-4 s) RMS difference are within tolerance for all
four fields x, v, w, z. The dense table samples common physical times of the
reference and the strategy (natural alignment of shared times, no
interpolation; comparison floors x 1e-13, v 1e-12, w 1e-10, z 1e-12).

Secondary metrics reported for every strategy and run: max absolute
difference and its time, energy/linear-momentum/angular-momentum residuals
from summary_core, contact and cutoff event counts, accepted substeps, pre-
screen and post-screen rejects, friction-specific rejects and splits, Newton
solve calls, total Newton iterations, max Newton scaled residual, max depths
(nf/ev/scr), min accepted k, wall and process times and time per simulated
second. Efficiency comparisons are only made between methods that meet the
same primary accuracy requirement; a fast low-accuracy run is not evidence of
a better method. For T009-C the observed max_k_friction must also stay at or
below 1.0 for accepted steps; violations are reported.

## Outputs

data/part5_run_index.csv (all runs with cost and screen counters),
data/runs/* (engine outputs per run id), logs/run_stdout.txt,
logs/run_stderr.txt. Analysis tables and figures are produced by a separate
frozen analyzer after the harness run.

## Revision note (a010)

This pre-registration is copied from a009 (frozen manifest 74d9b422...).
a009 run 1 failed before any trajectory with KeyError b because the parameter
file uses uppercase keys B and C. a010 corrects only those key lookups in
src/run_part5.py. No method, threshold, window, limit, tolerance or acceptance
criterion is changed; params/part5_params.json is byte-identical to a009.
