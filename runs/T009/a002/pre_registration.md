# T009 a002 pre-registration: Part 1 high-precision reference trajectory for T008 exp5_friction_spin

Task T009, attempt a002. Written and frozen before any a002 trajectory is run.

## Scope

Part 1 only: inherit the T008 `exp5_friction_spin` initial condition, material
parameters, drive, duration T=0.005 s, contact rules and scheme-C solver exactly; extend
the registered grid sequence from grid 3 to grids 3,4,5,6,7 by halving k_max and all
three corresponding local limits at each grid; reproduce T008 g3 and g4; compute
adjacent-grid convergence D12..D67; decide whether grid 7 is accepted as the provisional
numerical reference. No physics, threshold, material parameter, initial spin, friction
or initial compression is changed. No T008 or earlier directory is modified.

## Frozen inputs

- T008 exp5 case, physics, solver and common_solver copied verbatim from read-only
  `runs/T008/a005/params/experiment_params.json`
  (sha256 0d4f6c2d1d1957906b216f5734573902da1ffaa6db086f84db37abb7edda337d) into
  `params/p1_params.json` (sha256 81701d5de414ad5dd946388e1772bfa65b64fb436b40dca5bc906bded6e95e7b).
- T008 numeric gate thresholds read read-only from
  `runs/T008/a005/params/gates_layer2.json`
  (sha256 0d3c1ac4a57c51447f50248699b88c5c92bfe9990c1ee076ccc6e895557ce909),
  `run_numeric` block, unchanged.
- T008 reference outputs (read-only): `runs/T008/a005/data/runs/exp5_friction_spin_g1_*`,
  `..._g2_*`, `..._g3_*`; `runs/T008/a008/data/diag_root/data/runs/diag_exp5_g4_*`;
  `runs/T008/a008/data/convergence.csv`.
- Frozen scheme-C engine copied byte-identical from T008 a005:
  `src/engine3_c.py` sha256 50196235c12dd002b09eb54fec35bb15af4a71e246eb3c37bf99620c09054a0d,
  `src/physics3.py` sha256 3565b92a2b5009dd7b97152c5f3ccfb82d64ba1a75a3c9b9c502855ed9e80a34,
  `src/common_t008.py` sha256 f03314de0fa34606430a14f4ca215ddb6cbbaa3b7d2fe6369d682f29de3a110a.

## Frozen grids (scheme C, everything halved together)

| grid | k_max (s) | lim_omega | lim_lambda | lim_rel_motion | nominal cells |
|---|---|---|---|---|---|
| 3 | 7.8125e-5 | 0.05 | 0.05 | 6.25e-4 | 64 |
| 4 | 3.90625e-5 | 0.025 | 0.025 | 3.125e-4 | 128 |
| 5 | 1.953125e-5 | 0.0125 | 0.0125 | 1.5625e-4 | 256 |
| 6 | 9.765625e-6 | 0.00625 | 0.00625 | 7.8125e-5 | 512 |
| 7 | 4.8828125e-6 | 0.003125 | 0.003125 | 3.90625e-5 | 1024 |

Grids 3 and 4 must match the T008 registered values exactly. Newton scaled residual
limit stays 1e-12 (engine raises if changed); extra Newton-failure bisection cap stays
16; event max depth stays 10; screen floor stays k_cell/2^20; no z clipping; rejected
candidates never enter state or energy ledgers. No contact or cutoff rule changes.

## Runs and stopping rule

Run sequentially in one process, labelled `p1_exp5_g3` ... `p1_exp5_g7`, each with
`case_id = exp5_friction_spin` and the case JSON verbatim. All raw outputs are written
under `data/runs/`. If any run status is not COMPLETED, stop the remaining grids and
report the failure; do not change settings. Expected total wall time is of order 1-2
minutes from T008 timings.

## Reproduction checks (must pass)

1. Our g3 nominal states must match T008 a005 g3 nominal states (max abs difference
   <=1e-12 for x,v,w,z) and the same n_substeps, n_splits and event counts.
2. Our g4 nominal states must match T008 a008 diagnostic g4 nominal states (same
   tolerance and count equality).
3. Historical 17-point D12 and D23 RMS for x,v,w,z computed here must match the values
   in T008 a008 `convergence.csv` for `exp5_friction_spin` (abs diff <= 1e-15 + 1e-12*ref).

## Convergence definitions

Two tables are produced with identical formulas:

1. Historical 17-point table (completely inherits T008 sampling and statistics): for every
   adjacent pair (1,2),(2,3),(3,4),(4,5),(5,6),(6,7), both grids are restricted to the
   17 grid-1 nominal times (t=0, 0.0003125, ..., 0.005) and differences are evaluated by
   `diff_series`-equivalent plain RMS over all matched times and state components.
2. Dense natural-common-time table: for adjacent pair (g,g+1), all nominal states of the
   coarser grid g are used (all are exact nominal times of grid g+1 too; no
   interpolation, no change to integration step sequence). Counts: 17, 33, 65, 129, 257,
   513 samples for pairs 12,23,34,45,56,67.

For each pair and each field x,v,w,z report: plain RMS over times and components; time
weighted RMS (trapezoidal time weights, spatial mean square, endpoints half weight);
maximum absolute component difference with its time and particle and component; maximum
vector-norm difference over particles with its time and particle; ratio to previous
adjacent difference and observed order log2(D_prev/D_curr); all per-table. Per-time
series of spatial RMS, max abs and max vector norm are also saved.

## Acceptance rule (frozen)

For each field f with T008 tolerance tol (x 1e-5, v 1e-3, w 1e-2, z 1e-5) and floor
(x 1e-13, v 1e-12, w 1e-10, z 1e-12), define D45, D56, D67 from the table. The field
passes in a table iff:

- D56 <= tol and D67 <= tol (two consecutive refinements within original tolerance), and
- (D56 < D45 or D45 <= floor) and (D67 < D56 or D56 <= floor) (original trend rule).

Grid 7 is accepted as the provisional numerical reference iff:

- reproduction checks 1-3 pass;
- all five runs are COMPLETED and pass every unchanged T008 run_numeric gate;
- all four fields pass the rule in BOTH the historical 17-point table and the dense
  natural-common-time table.

If grid 7 is not accepted, no threshold is changed and no further grid is added in this
attempt; all results are reported as unresolved. The provisional reference is a numerical
reference for T009 only and does not alter the T008 verdict all_layer2_pass=False.

## Outputs

`data/runs/p1_exp5_g{3..7}_*`, `data/run_index_p1.csv`, `data/p1_harness_summary.json`,
`data/reproduction_check.csv`, `data/convergence_historical.csv`,
`data/convergence_dense.csv`, `data/series_diffs.csv`,
`data/historical_d12_d23_reproduction.csv`, `data/run_checks_p1.csv`,
`data/p1_summary.json`, `logs/run_p1_stdout.txt`, `logs/run_p1_stderr.txt`,
`logs/analyze_stdout.txt`, `logs/analyze_stderr.txt`.
