# T010 a005 pre-registration: friction-limit refinement runs F-A..F-D (Stage 1B, section 4.2)

Frozen before any run. Uses T009 a010 engine3_fric.py unchanged (scheme C plus
pre/post-screen k*Lambda_f <= lim_friction, original limits and tolerances
unchanged, Newton 1e-12, rejected candidates never committed). Physics,
material parameters, exp5_friction_spin initial condition, T=0.005 s full
duration and contact rules are inherited byte-identically from T009 a002
p1_params.json (sha 81701d5d...).

## Groups

| label | base grid | lim_friction | T |
|---|---|---|---|
| F-A | g3 (k_cell 7.8125e-5) | 1.0 | 0.005 (reuse sealed T009 a010 c_g3) |
| F-B | g3 | 0.5 | 0.005 |
| F-C | g3 | 0.25 | 0.005 |
| F-D | g4 (k_cell 3.90625e-5) | 0.5 | 0.005 |

Short diagnostic window: T_short = 0.0003125 s (4 g3 cells / 8 g4 cells) for
all four groups: runs f_a_s, f_b_s, f_c_s, f_d_s. f_a_s is a fresh short run
of F-A used to verify that the sealed T009 a010 c_g3 accepted substeps are an
exact prefix (all shared substep columns byte-equal in the CSV text, and
numeric agreement on t_start/t_end/k/q_pre_min/newton_scaled_resid).

## Phase-2 gate (must all hold before full 5 ms runs F-B/F-C/F-D)

1. All four short runs COMPLETED.
2. Actual accepted step shrinks: short mean k satisfies mean(F-B) < mean(F-A),
   mean(F-C) < mean(F-B), mean(F-D) < mean(F-A); short median k satisfies
   median(F-B) < median(F-A) and median(F-C) < median(F-B).
3. Accepted steps respect the friction limit (max_k_friction <= 1.0) and
   friction splits > 0 in each short run.
4. f_a_s is an exact prefix of sealed c_g3.
5. Budget: projected full wall = short wall * (2836/890) <= 600 s per run for
   F-B, F-C, F-D and total <= 1500 s.

If the gate fails, stop after Phase 1 and report short-window results only;
no full-trajectory convergence claim is made from a truncated window.

## Outputs

data/runs/<rid>_* (full engine outputs), data/f_runs_index.csv,
data/phase_decision.json, logs/run_stdout.txt, logs/run_stderr.txt.
Downstream analysis (separate attempt) compares against the T009 a002 g7
provisional reference (not an exact solution), F-A sealed c_g3, and between
F-A/F-B/F-C/F-D, reporting plain RMS, corrected time-weighted RMS, early S1
RMS, max instantaneous deviation, spin/speed/position/internal state, early
peaks and times, contact event times, per-pair dissipation, near-zero-slip
cost, Newton counts, accepted substeps and wall/CPU time.
