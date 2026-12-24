# T011 errata for T010 reporting

Ledger reference: E000433 (CORRECTION E000423). This attachment is issued in a
new attempt directory; no sealed T010 file is modified. The errata change
wording and interpretation only; all T010 numbers, seals and verdicts remain
valid and are preserved unchanged.

## E1. Core separation threshold

The actual resolution-fault threshold in the solver and author material law is

  core_d = 1.4 h = 1.4 * 0.025 m = 0.035 m.

The T010 handoff a015 incorrectly wrote "0.04699 > 3.5 h" in its Stage 2
summary. The observed minimum distance 0.04699 m exceeds 1.4 h = 0.035 m by a
factor 1.343, not 3.5 h. No simulation or gate used 3.5 h.

## E2. Center distance, radius sum and normalized separation

For each pair define separately

  d_ij = |x_j - x_i|            center-to-center distance,
  s_ij = r_i + r_j              sum of instantaneous particle radii,
         with r_i = h exp(lambda z_i),
  q_ij = d_ij / s_ij            normalized separation.

Only at q_ij = 1 does the center distance equal the sum of radii. The contact
regime is q < 1 (compression), 1 < q < 1 + delta is the cohesive transition
and q >= 1 + delta has no pair force. Tetrahedron edge lengths are center
distances d_ij, never radius sums and never radii alone. A change of r_i is a
change of the material interaction radius; it must not be reported as a
geometric expansion of the tetrahedron unless the center positions also move.
Overall size changes and shape changes are therefore reported separately:
center edges, height and volume on one hand; radii and internal state z_i on
the other; normalized edge ratios after removing the mean scale.

## E3. Historical T010 failures retained

The following T010 outcomes are not changed or converted to passes:
- A2: COST_N2 normalized energy-ledger gap 1.317e-10 > 1e-10 (absolute gap
  2.66e-15); all four-particle runs pass at <= 4.90e-11.
- A3: 22 FAIL rows from the original pre-registered expectations that u=0 is
  static and u=+0.15 gives positive drive work at q=0.96.
- A5: 8 rows (14 gate entries) INSUFFICIENT, mainly early-window spin; G3-G4
  supplementary A5' 30/32 SUFFICIENT with Q2 early w 2.293e-2 and Q5 early w
  2.487e-2 still above 1e-2.
- A7: 6 FAIL rows from the original signed prediction z_S > z_D for Q4F D1F;
  the exact isolated ODE gives z_D > z_S at 5 ms. Kept as FAIL, reported
  two-sided.
- Stage 1 friction-limit candidate T009-C: pre-registered verdict NOT_CONVERGED
  (R_trend False), preserved.

T008 all_layer2_pass remains False; original scheme C remains the formal
method. No tolerance is relaxed, no case deleted, no registered duration
shortened.
