# T011 a002 summary: T010 errata, duration timescales, paired Q4 contrast reanalysis

Status: COMPLETED exit 0, stderr empty. a001 run failed on a metric alias and is
preserved; a002 changes only the summary-table alias D_ct -> D_contact_t.
Inputs read-only: T010 a011 G1-G3 and a014 G4 raw nominal states and substeps.
No simulation, no physics or parameter change.

## Reproduction of review E000430

16/16 endpoint checks pass; maximum absolute difference from the review output
is 2.183e-11 um. Final cumulative ledger columns from substeps match
summary_core ledger_totals to 0.0 absolute at the final nominal time.

G4 drive net effects (5 ms endpoint):
- 4S (S1-S0): mean edge +2.2117666 um (review 2.2117666); e01-e23 ~ -1.4e-14 m
  (round-off, symmetry preserved).
- 2S+2D (D1-D0): mean edge +2.3914213 um (review 2.3914213);
  e01-e23 -0.1159287 um (review -0.1159287).
- Interaction (D1-D0)-(S1-S0): mean edge +0.179655 um (7.6 percent of 4S drive
  mean edge); e01-e23 -0.1159287 um.

## Four-grid convergence and sign consistency

At the G1 common 17-time axis the maximum difference between adjacent grids
(G3-G4 / G2-G3) is:
- drive_diff mean_edge: d12 5.43e-10 m, d23 1.31e-10, d34 3.67e-11 (ratio 0.28);
- drive_diff e01_minus_e23: d12 3.25e-9, d23 1.32e-9, d34 3.46e-10 (ratio 0.26);
- drive_diff V: d34 3.21e-14 m^3 (ratio 0.29);
- drive_same mean_edge: d12 4.16e-10, d23 1.01e-10, d34 2.48e-11 (ratio 0.25);
- interaction mean_edge: d34 1.19e-11 m.
Endpoint signs across G1..G4: drive_same mean_edge positive all grids;
drive_diff mean_edge positive all grids; drive_diff e01-e23 negative all grids;
interaction e01-e23 negative all grids; drive_diff edge_rel_spread negative all
grids; drive_diff W_drive and D_resp negative all grids; drive_diff D_contact_t
negative all grids. 25 of 27 sign-table rows are sign-consistent; the two
excluded rows are drive_same e01-e23 (zero by symmetry) and drive_same
D_contact_t (round-off noise ~1e-31..1e-32 J).

No sign reversal over time was found for the drive contrasts at the sampled
nominal nodes: e.g. drive_diff mean_edge rises monotonically in magnitude toward
t=5 ms; drive_diff e01-e23 keeps negative sign; drive_same mean_edge keeps
positive sign. The peak of the drive contrasts is at the final time 5 ms, so
endpoint and whole-window TW mean have the same signs; TW means at 5 ms are
about 41-42 percent of endpoint (drive_diff mean_edge TW 9.77e-7 m, endpoint
2.391e-6 m; drive_diff e01-e23 TW -4.80e-8 m, endpoint -1.16e-7 m).

## Scale relative to natural relaxation

Natural material contrast D0-S0 at G4 is 244.9 um in mean edge (negative),
174.86 um in e01-e23 (positive), 3.114e-3 in relative edge spread, and
-0.01113 in mean z. The driven incremental mean edge is 2.212 um (4S) and
2.391 um (2S+2D), i.e. about 0.9 percent of the natural material-contrast edge
scale. For e01-e23 the driven incremental change is -0.1159 um against a
natural 174.86 um asymmetry, i.e. about 0.066 percent. Thus at 5 ms the observed
shape asymmetry is overwhelmingly natural relaxation of the initially
compressed state, not a drive-created shape; the incremental drive effect is
small but grid-consistent in sign and magnitude.

## Duration timescales (isolated particle, formal law)

tau = eta/kappa: MAT_S 1.2 s, MAT_D 0.3 s. At u=0.15, gamma=1, z_ss is 0.12
(MAT_S) and 0.0375 (MAT_D); dz/dt(0)=chi*u/eta is 0.100 /s (S) and 0.125 /s (D).
At 5 ms, z is 4.9896e-4 (S, 0.416 percent of steady) and 6.1982e-4 (D, 1.653
percent of steady); 5 ms is 0.42 percent of tau_S and 1.67 percent of tau_D.
The isolated responses cross at t=0.191157 s (z=0.0176709), after which MAT_S
exceeds MAT_D. Therefore 5 ms cannot establish long-time order, recovery or
periodic steady state; T011 uses staged windows.

## Files

data/pair_metrics_long.csv (976 rows, 55 metrics), contrasts_long.csv (53680
rows), contrast_summary.csv, key_contrasts.csv, convergence_pairs.csv,
convergence_summary.csv, sign_consistency.csv, review_e000430_check.csv/json,
isolated_response.csv, isolated_crossing.json, summary_a001.json;
duration_notes.md; errata.md.
