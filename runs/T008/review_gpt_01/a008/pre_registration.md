# T008 a008 pre-registration: corrected Layer 2 analysis of frozen a005 runs (path fix of a007)

## Scope and inputs

- Task: T008, attempt a008 (analysis-only attempt; no new formal trajectory runs). Derived from frozen a007 code with one path fix: run_index.csv is read from the a005 data directory (RAW_ROOT.parent; a007 failed at startup because RAW_ROOT points to a005/data/runs).
- Raw trajectory inputs: all 38 completed runs of attempt a005, read-only from
  `runs/T008/a005/data/runs/` (a005 sealed manifest SHA256SUMS.txt sha256
  `9b5800546a20dadfc03d5d950626fa29c23fb11b17bf1a1f2e7344c27d129f73`, 377 files).
- Parameters: exact copies of a005 `params/experiment_params.json`
  (sha256 `0d4f6c2d1d1957906b216f5734573902da1ffaa6db086f84db37abb7edda337d`)
  and `params/gates_layer2.json`
  (sha256 `0d3c1ac4a57c51447f50248699b88c5c92bfe9990c1ee076ccc6e895557ce909`).
- Solver physics modules: exact copies of a005 frozen `common_t008.py`,
  `physics3.py`, `ref3.py`, `engine3_c.py`.

## Gate thresholds

All numerical, convergence, symmetry, coverage, invariance, same-step and
two-particle reference thresholds are unchanged from a005 gates_layer2.json.
No threshold is relaxed or modified.

## Corrections to the a005 analyzer (sha256 cae6e68b...)

1. `write_table` uses the union of row keys for CSV header and columns, so no
   fields are blanked when rows within one table have different key sets
   (symmetry exp4, coverage per-check fields, invariance rigid/pair rows).
2. exp4 symmetry entry-time check now compares the three pair entry times
   within each simultaneous contact epoch (counts equal, every epoch spread
   <= event_time_match_abs); a005 mixed two separate epochs (~0.0286 and ~0.0677 s)
   into one max-min and produced a spurious failure.
3. invariance analysis now restricts baseline events and baseline ledger to
   t <= T_inv = 0.0025 s (baseline nominal states were already truncated).
   Baseline ledger is separately summed from baseline `substeps.csv` rows with
   `t_end <= T_inv + 1e-12`. a005 compared against full T=0.005 events and
   ledger, including a cutoff_exit at 0.004955 s and later work.

## Acceptance flags and failure rules

`all_layer2_pass` is true only if every run passes numerical gates and all of
convergence, symmetry, coverage, same-step, two-particle reference and
invariance pass. Any failing gate is reported as a failure, not waived. From
a005 raw results, exp5_friction_spin convergence failure is expected to persist
(v and w finest-grid differences exceed registered tolerances); all other
flags are expected true if the analyzer corrections are complete.

## Post-hoc diagnostic (not part of formal gates)

One additional exp5_friction_spin trajectory at grid4 (k = 3.90625e-5, half of
grid3 k, screen limits lim_omega=0.025, lim_lambda=0.025, lim_rel_motion=3.125e-4,
same physics and initial state, T=0.005) will be run only to characterize the
degree and rate of the exp5 nonconvergence. It is explicitly labeled a post-hoc
diagnostic, does not change any preregistered gate, and its outputs are stored
under `data/diag_root/` and summarized in `data/diag_exp5_grid4_summary.json`.

## Outputs written by a006

`data/gates_by_run.csv`, `data/convergence.csv`, `data/symmetry.csv`,
`data/coverage.csv`, `data/same_step_consistency.csv`,
`data/two_particle_reference_compare.csv`, `data/invariance.csv`,
`data/cost_comparison.csv`, `data/events_by_run.csv`,
`data/analysis_summary.json`, and diagnostic outputs above. Logs under `logs/`.
