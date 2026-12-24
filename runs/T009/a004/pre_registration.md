# T009 a004 pre-registration: Part 3 separation-of-factors diagnostic controls

Task T009, attempt a004. Purpose: diagnostic controls to probe how friction, initial spin,
initial geometric compression and multi-contact influence the early discrepancy found in
exp5_friction_spin. These are diagnostic controls, not a new method and not evidence that
any single disabled factor is the unique root cause.

## Frozen inputs
- a002 params/p1_params.json sha256 81701d5de414ad5dd946388e1772bfa65b64fb436b40dca5bc906bded6e95e7b
  (source exp5 case/physics/solver unchanged; T008 a005 experiment params sha 0d4f6c2d...).
- Byte-identical engine files from a002: common_t008.py f03314de..., physics3.py 3565b92a...,
  engine3_c.py 50196235..., svgplot.py f3872ef1... (copied read-only).
- F0 original exp5 at g3-g7 is taken read-only from a002 (no rerun).

## Controls (case_id p3_<name>)
F0  original exp5_friction_spin (baseline reference only).
F1  diagnostic control: mu = 0, all other parameters unchanged.
F2  diagnostic control: mu = 0.5*0.65 = 0.325, all other parameters unchanged.
S1  diagnostic control: initial spin w = 0 for all three particles, other state unchanged.
S2  diagnostic control: initial spin w = 0.5*w0, other state unchanged.
C1  diagnostic control: initial geometric compression reduced by factor 0.5 on all three
    pairs. Definition: for each pair compression c_ij = 1 - q_ij where q_ij = d_ij/s_ij and
    s_ij = h*(exp(lambda*z_i)+exp(lambda*z_j)). Target q'_ij = 1 - 0.5*(1-q_ij), target
    d'_ij = s_ij*q'_ij. h, lambda, z, K, Gamma, delta, mu, rho and all material parameters
    are unchanged (no stiffness change). A triangle with these three target distances is
    constructed in a canonical frame and rigidly mapped (proper Kabsch rotation plus
    translation, determinant +1) to the original centroid/frame. Construction validates
    max |q_achieved - q_target| <= 1e-12 and max distance error <= 1e-11; recorded values:
    01: q 0.920548023164 -> 0.960274011582; 02: 0.933223225412 -> 0.966611612706;
    12: 0.936019517031 -> 0.968009758515. All pairs remain in initial contact.
P1  diagnostic control: keep pair 01 unchanged; move particle 2 to (0,0,0.5) (pair distances
    0.5005 m, 20x h) and set its v=w=0, z=0 as an inert spectator (c, gamma unchanged).
    Rationale for pair 01: it has the largest initial friction magnitude (0.414 N) and the
    smallest initial overlap (q=0.9205), and is the last pair to exit contact (1.805 ms);
    with particle 2 far, pairs 02 and 12 never reach the interaction cutoff.
F1S1 cross: mu = 0 and initial w = 0 (tests friction-spin combination).

## Runs
Every diagnostic control runs grids g3, g4, g5, g6, g7 (5 grids, 35 runs total) with the
unchanged scheme C controller, unchanged grids and local limits from a002, Newton tol 1e-12,
16 extra bisections, event location, energy/momentum/angular-momentum/state gates. If a run
for a control fails or is not COMPLETED, stop finer grids for that control and record it.
No parameter is tuned after seeing results.

## Coverage checks
For each control and grid: per-pair initial/min/max/final q, contact duration fraction,
max speed, max spin, max z, max displacement, friction work sum D_contact_t, normal damping
work sum D_contact_n, motion flag. A control is interpreted only if its target contact and
motion actually occur (F1 must have friction work exactly 0; P1 must have zero contact
fraction and q > 1.2 for pairs 02 and 12; C1 must keep all pairs in contact initially).

## Error analysis
For each control, adjacent grid pairs 34,45,56,67 and fields x,v,w,z:
- dense natural-common-time RMS, exact piecewise-linear-in-time weighted RMS, max abs.
- early S1 RMS restricted to t <= 0.0003125 s (spatial mean squared difference over particles
  and components, RMS over samples), and historical 17-point sample RMS at t=0,0.0003125,...,
  0.005 s.
- ratio of early S1 RMS and dense RMS to F0 at the same grid pair.
- same acceptance rule as Part 1 evaluated on both dense and historical tables using
  tolerances x 1e-5, v 1e-3, w 1e-2, z 1e-5 and floors 1e-13,1e-12,1e-10,1e-12.
- for P1 also pair-01-restricted (particles 0,1) metrics compared with F0 pair-01 subset.
Figures: spatial RMS of w and of v difference g5-g6 vs time 0-0.5 ms (log y), all controls.

## Outputs
data/p3_run_checks.csv, p3_coverage.csv, p3_coverage_meta.csv, p3_convergence_long.csv,
p3_convergence_summary.csv, p3_early_compare.csv, p3_p1_pair01_subset.csv,
figures/fig_p3_w_diff_g5g6_early.svg, fig_p3_v_diff_g5g6_early.svg, p3_summary.json,
run_index_p3.csv, p3_harness_summary.json, summary.md.

## Rules
No tolerance, gate, contact rule, material law or solver parameter changes. Rejected
candidates never enter the energy ledger. Disabling a factor and seeing error shrink is
diagnostic evidence only, not proof of unique causation; residual error in F1, S1, C1 or P1
is reported as observed.
