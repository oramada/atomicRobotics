# T009 a005 pre-registration: cross control S1F2 (mu=0.325, initial w=0)

Task T009, attempt a005. Motivation from a004: F1 (mu=0) gave machine-zero w grid
difference, F2 (mu half) reduced early error to 0.18-0.33 of F0, S1 (w0=0) reduced it to
0.48-0.83 of F0, and F1S1 coincided with F1 because normal damping exerts no torque.
This cross tests whether the friction and initial-spin effects on the early discrepancy
combine multiplicatively or interact.

## Frozen inputs
- a004 params/p3_params.json sha256 a91b19eeccde35e9081d6f536654131f3acfe65e861c7ce835d5ea4f3f31dfff
  (read-only; F0 case copied verbatim; S1F2 built from F2 case with initial w set to 0).
- src copied byte-identical from a004: common_t008 f03314de, physics3 3565b92a,
  engine3_c 50196235, svgplot f3872ef1, run_p3 ebcb2c1e, analyze_p3 b7e5e794.
- F0 baseline grids 3-7 read-only from a002.

## Case S1F2
mu = 0.325 (0.5*0.65), initial w = 0 for all three particles, all other state and
material/solver parameters identical to exp5. This is a diagnostic control.

## Runs and analysis
Grids g3-g7, scheme C unchanged, Newton 1e-12, all gates unchanged. Same analysis code as
a004: numeric gates per run, coverage (contact, motion, friction work), dense and 17-point
convergence metrics, early S1 RMS ratio vs F0 at pairs 45,56,67.

## Pre-declared comparison
For each field and grid pair, compare ratio(S1F2/F0) with product ratio(F2/F0)*ratio(S1/F0)
computed from a004 tables (early S1 RMS). Report deviation; deviation is evidence of
interaction, agreement is consistent with approximate factorization. No threshold is used
to declare proof. Outputs standard a004 analysis set under data/ plus summary.md.
