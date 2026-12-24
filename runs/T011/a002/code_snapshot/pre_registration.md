# T011 a001 pre-registration: T010 errata, isolated response timescale, paired-reanalysis of T010 Q4 controls

Status: frozen before execution. Analysis only; all inputs read-only.
Ledger: T011 START E000436; inspection E000437. Reference review E000430,
E000433, E000434, E000435.

## Scope

1. English errata attachment (errata.md) referencing E000433: core separation
   threshold is 1.4h = 0.035 m (not 3.5h); distinguish d_ij = |x_j - x_i|,
   s_ij = r_i + r_j, q_ij = d_ij / s_ij; center distance equals radius sum only
   at q=1; tetrahedron edge lengths are taken from particle centers; radius
   change is not by itself geometric expansion. All historical T010 failures
   are preserved: A2 COST_N2 normalized energy overshoot; A3 original static
   and positive drive-work expectations; A5 early spin insufficiency; A7
   original sign prediction; friction method NOT_CONVERGED.
2. Paired reanalysis of sealed T010 Q4 controls S0 (4S, u=0), S1 (4S, u=0.15),
   D0 (2S+2D, u=0), D1 (2S+2D, u=0.15) at G1, G2, G3 (a011) and G4 (a014).
   No physics, parameters, grids, initial states or trajectories are changed.
3. Isolated-particle response timescale analysis using the formal material
   law: tau_i = eta_i / kappa_i, z_iso(t) = (chi_i gamma_i u / kappa_i)
   (1 - exp(-kappa_i t / eta_i)); compute fractions at 5 ms, steady values at
   u=0.15, and the short-time ordering/crossing of MAT_S and MAT_D.

## Definitions

Inputs:
- a011 raw runs data/runs/l2_Q4_<S0|S1|D0|D1>_g<1|2|3>_{nominal_states,substeps,summary_core}.csv/json
- a014 raw runs data/runs/l2x_Q4_<case>_g4_... (grid 4).
Each grid has uniform nominal times t_n = n*k_grid, n=0..N_nom, T=0.005 s.

State quantities at each nominal time from x, v, w, z:
- six center edges e01,e02,e03,e12,e13,e23, mean edge, e01_minus_e23 = e01-e23,
  edge_spread = max-min, edge_rel_spread = spread/mean, normalized edges
  d_hat = e/mean (six), tetra volume V = det(x1-x0, x2-x0, x3-x0)/6,
  base area A_base = |(x2-x1) x (x3-x1)|/2, height H = 3V/A_base,
  scale = mean_edge / 0.048, mean_z, mean radius change mean(r)-h,
  particle z_i and r_i, COM components, P components and |P|, L components
  and |L|, total energy E_tot.
- Cumulative work and dissipation at each nominal time from substeps: sum
  W_drive, D_resp, D_contact_n, D_contact_t over all accepted substeps with
  t_end <= nominal time (tolerance 1e-15*k_grid); final sums must equal
  summary_core ledger_totals to <1e-12 absolute or 1e-10 relative.

Contrasts at each grid and each nominal time (all on that grid's exact
common nominal times):
- drive_same = S1 - S0
- drive_diff = D1 - D0
- material_no_drive = D0 - S0
- interaction = (D1 - D0) - (S1 - S0)

Reported per contrast/grid for every metric:
- endpoint value at t=0.005 s;
- time-weighted average (1/T)*integral_0^T value dt by trapezoid over the
  grid's nominal times;
- peak absolute value and its time;
- number and times of sign changes over nominal samples where |value| >
  1e-18;
- early-window [0,0.0003125] average and endpoint where relevant.

Independent reproduction of E000430: compare computed G1-G4 endpoint values
for drive_same mean edge, drive_diff mean edge, drive_diff e01_minus_e23,
interaction e01_minus_e23 against review output values (converted to um).
Acceptance: absolute difference <= 1e-9 um for all reported review values.

Convergence assessment (exploratory, no acceptance threshold beyond
reproduction):
- For each contrast and metric, evaluate at the 17 common G1 times
  (t = n*3.125e-4 s, n=0..16) for G1..G4; report d12=G1-G2, d23=G2-G3,
  d34=G3-G4 and ratios |d34|/|d23|.
- Sign consistency of endpoint and TW mean across G1..G4 for nonzero
  directional claims.
- Ratio |net drive contrast| / |natural material or relaxation contrast| at
  endpoint and TW mean.

Output files (data/):
- errata placed at attempt root errata.md;
- pair_metrics_long.csv (all four cases per grid)
- contrasts_long.csv (all contrasts/metrics/times)
- contrast_summary.csv (per grid, contrast, metric: endpoint, TW mean, peak,
  peak time, sign changes)
- convergence_pairs.csv (common G1 time axis values per grid, differences)
- review_e000430_check.json
- isolated_response.csv, isolated_crossing.json, duration_notes.md
- summary_a001.json

## Commands and acceptance

Run from a001 with locked interpreter:
  python -B src/analyze_pairs.py
Acceptance: exit 0, stderr empty, expected row counts (metrics 4 grids x 4
cases x (17+33+65+129)=975? exact nominal counts 17,33,65,129 for g1..g4;
rows = 4 cases*(17+33+65+129)=976), all review checks pass, ledger identity
of cumulative sums holds. No simulation.

## Revision note (a002, supersedes a001 execution only)

a001 exited 1 after writing pair_metrics_long.csv, contrasts_long.csv,
contrast_summary.csv, convergence_pairs.csv, convergence_summary.csv,
review_e000430_check.csv/json because key_contrasts/sign_consistency referred
to metric alias D_ct while the stored metric key is D_contact_t. a001 is
preserved as FAIL. a002 changes only those two list entries to D_contact_t
and copies the same frozen inputs and definitions; no acceptance change.
