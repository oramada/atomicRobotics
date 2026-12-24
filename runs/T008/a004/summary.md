# T008 a004 Summary - Layer 2 Engine Validation (PASS, no formal trajectories)

## Status

PASS. All 7 unit/regression tests passed (exit 0, 0.136 s). This attempt validated the
three-particle scheme-C engine and froze the Layer 2 experiment parameter set. No formal
trajectories were run here; formal Layer 2 runs will occur in a fresh attempt using the same
frozen engine and experiment_params.json.

## Frozen inputs (data/code_hashes.json sha256 62edfc6d48317d4e74b64d4cd705cf50fe5ffe9b6dc4d29dd0e218ff01f0dcb5)

- pre_registration.md ec3589410e46fdbf50a30826f4ecdfe9afe00ab49228b1758beac8978569a6be
- params/experiment_params.json 0d4f6c2d1d1957906b216f5734573902da1ffaa6db086f84db37abb7edda337d
  (18 cases; 30 formal runs = 10 cases x 3 grids; 8 invariance runs; 38 total)
- src/common_t008.py f03314de0fa34606430a14f4ca215ddb6cbbaa3b7d2fe6369d682f29de3a110a
- src/physics3.py 3565b92a2b5009dd7b97152c5f3ccfb82d64ba1a75a3c9b9c502855ed9e80a34 (same as Layer 1)
- src/ref3.py a8f372e696ad8282e343df0a4c9094fbb6e6324dbfab06c87646f2a431a1259c (same)
- src/engine3_c.py 50196235c12dd002b09eb54fec35bb15af4a71e246eb3c37bf99620c09054a0d
- src/experiment_defs.py 291b6d871fe6d84987b8d16dacd3be2b7cfcc92d75710d70302e0f312038ca6b
- src/test_a004.py d091b510a9184a2a31dd5cac2c43ff027750a8d0f250268890eee54b3661d41a
- code_snapshot/ byte-identical (6 files)

## What was validated

1. ASCII/compile checks for all sources and params; experiment legality:
   - all initial pair separations > 1.4h; material coefficients inside manuscript ranges;
   - |z|<1 initially; u_spec constants within |u|<=1; ramp_hold u_max<=1 and slew<=8;
   - every formal and invariance T is an integer multiple of every grid k_max;
   - 18 cases, 30 formal + 8 invariance runs.
2. ramp_hold u(t) values (0, 0.3, 0.6, 0.6 at t=0, 0.05, 0.1, 0.3 for u_max=0.6 slew=6 kink=0.1);
   event classifier directions for contact/cutoff entry, exit, stage excursion.
3. One-cell smoke on exp2 copy (grid 1, k=3.125e-4): COMPLETED, 1 substep; Newton scaled residual
   1.57e-15; k*omega 0.0293 (<=0.2), k*lambda 5.75e-4 (<=0.2); ledger identity gap 3.35e-20 with
   total_abs_work 3.46e-9; all 9 raw output files written; CSV contains no numpy scalar repr.
4. Regression test for the corrected depth statistic (the T007 max_nf_depth_attempted bug):
   - stub failing first candidate then delegating: status COMPLETED, n_newton_fail_candidates=1,
     n_newton_bisect_splits=1, max_nf_depth_attempted=1, max_nf_depth_accepted=1,
     max_nf_depth_failed_candidate=0, substeps >=2.
   - always-failing stub: status FAILED with
     numerical_fault_newton_after_16_extra_bisections; max_nf_depth_attempted=16,
     max_nf_depth_accepted=0, n_newton_bisect_splits=16, n_newton_fail_candidates=17,
     n_terminal_newton_faults=1.
   This confirms attempted depth is updated at every candidate interval entry and differs from
   accepted depth when failures occur.
5. Pre-screen bisection floor test: tiny limits fault with local_screen_fault_at_min_substep,
   max_scr_depth_attempted=20, zero solve calls, >20 pre-screen rejects.
6. Guards: changing newton_tol from 1e-12 raises RuntimeError; non-integer T/k raises ValueError.

## Notes

- Engine raw outputs per run: _substeps.csv, _trajectory.csv, _nominal_states.csv, _cells.csv,
  _rejected.csv, _events.json (per-pair transition events with pre/stage/post states, concurrent
  pair status, depth/split/Newton/screen context), _newton_failures.json, _splits.json,
  _summary_core.json.
- The a004 smoke test artifacts remain under data/test_smoke_tko_qw96/ and are included in the
  manifest. No frozen file was edited.
