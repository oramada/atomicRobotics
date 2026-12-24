# T010 a011 pre-registration: Layer-2 production run matrix

Frozen before any Layer-2 simulation is executed. The design is the Stage-2
pre-registration frozen in a010 (sha256 e022da75..., copy in
stage2_design_ref.md, identical in solver/physics/cases/grids/gates to a009
sha256 57803704...). This file only fixes the run matrix, run ids and output
index of the production runs. No parameter, case, grid, limit, gate or
tolerance is changed. Layer 1 passed in a010 (300/300 checks, E000407).

Solver: physicsN.py sha f25932a68862306cb9800efb68960cd797510736da700b4cd37121d128ace6cc,
engineN.py sha 51a020ecac00359af307d18a3ef0460ba58ecb579e4fc24cdfd455ad2bff5903,
params4p.json sha 01e5733864de663b0cdb9810ecd7837195721275abdd48a596535e499f3ca6b9.
Original scheme C only; no friction-rate limiter; fixed common clock.

## Run matrix (31 runs)

Grids: G1 k=3.125e-4 (lim 0.2/0.2/2.5e-3), G2 k=1.5625e-4 (0.1/0.1/1.25e-3),
G3 k=7.8125e-5 (0.05/0.05/6.25e-4). T=0.005, t0=0, dissipation on, 65/33/17
nominal nodes.

Main experiments at G1, G2 and G3 (24 runs, run id l2_<case>_g<g>):
Q1, Q2, Q3, Q4_S0, Q4_S1, Q4_D0, Q4_D1, Q5.

Continuous invariance runs at G2 (5 runs, run id l2_<case>_g2):
Q1_translate, Q1_rotate, Q1_mirror, Q1_perm_fwd, Q1_perm_rev.

Cost baseline at G2 (2 runs): l2_COST_N2_g2 (N=2), l2_COST_N3_g2 (N=3);
N=4 cost from l2_Q1_g2.

## Pre-run state check

Q5 initial state: tangential slip |wt| of particle 0 against particles 1, 2, 3
computed with physicsN.stage_contact_pair must all exceed 1e-3 m/s; if not the
design is invalid and the attempt stops without any silent adjustment.
Recorded in data/l2_prechecks.csv.

## Outputs

Engine outputs data/runs/<run_id>_{substeps,trajectory,nominal_states,cells,
rejected}.csv and _{events,newton_failures,splits,summary_core}.json.
Harness index data/l2_runs_index.csv with status, t_reached, n_substeps,
n_splits, n_solve_calls, newton counters, wall/process time, max Newton
residual, ledger identity gap, momentum/angular-momentum drift, min d, |z|
max, contact pair statistics and event counts. Budget: max 3600 s wall for
this attempt; a run that fails records status != COMPLETED in the index and
is never deleted or shortened. Analysis of gates, geometry metrics, figures
and animation is done in a separate attempt reading these outputs read-only.
