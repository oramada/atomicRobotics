# T010 a013 summary: Layer-2 gate evaluation v2 (completed; 264 PASS, 22 FAIL, 14 INSUFFICIENT, 3 INFO)

Pre-registration sha256 5b95098287747404120a105807bc685772353f31ef4cd12de1707888be1d6b8c.
Script src/analyze_gates.py sha256 b69da073cd1b27c067a2f0b4092d583a945fc7f33b348cdaf0a7909473d9c7f5.
Read-only on sealed a011. EXIT 0; 303 gate rows in data/gates.csv.

## Global

A1 solver state: 31/31 runs pass (all COMPLETED; max Newton scaled residual
9.68e-13; min d 0.04699 > 0.035; max |z| 0.05265 < 1; final states finite).
A2 conservation: 30/31 pass. All four-particle runs pass (max normalized ledger
gap 4.90e-11; max absolute gap 1.05e-14; P and L drift at round-off vs their
scales). The N=2 cost run l2_COST_N2_g2 gives normalized gap 1.317e-10 > 1e-10
with absolute gap 2.66e-15 (Delta E 2.02e-5): tiny two-particle relaxation where
the 1e-10 normalized threshold is exceeded by a round-off-sized gap. Literal
FAIL, no relaxation; no four-particle claim depends on it.
A3 symmetry:
 Q1 all grid checks pass: edge rel spread <= 3.53e-14, |COM| <= 1.38e-17 m,
 |P|/P_scale <= 2.94e-14, |L|/L_scale <= 2.81e-19, max |w| <= 2.23e-12,
 z spread <= 1.22e-14, six contact exits have identical t_est (spread 0 or
 2.2e-19, limit 1.5*max bracket), max simultaneous contacts 6.
 Literal max |z_i| = 0.0302 (uniform across particles, physically driven by the
 contact gradient); recorded INFO; symmetry reading passes.
 Q2 all grid checks pass: base edge rel spread <= 1.06e-13, lateral <= 3.14e-14,
 |COM_xy| <= 2.60e-18 m, apex |x|,|y| <= 1.51e-16 m.
 Q3 / Q4_S1: z spread, edge rel spread, P/L, per-particle drive-work equality
 all pass; W_drive > 0 FAILS at all grids: W_drive = -7.94e-7 (uniform, equal
 to 1e-15). Reason: u=+0.15 is weaker than the contact gradient at q=0.96, so
 z decreases and the drive field absorbs work (negative drive work). Q3 and
 Q4_S1 are identical case definitions; nominal states differ by exactly 0.0.
 Q4_S0: max displacement 5.13e-3 m and max |z| 0.0276 FAIL the static gate
 (|w| <= 5.5e-13 passes). Q4_D0: displacement 5.02e-3 m, |w| 0.368, |z| 0.0526
 FAIL. Root cause: TET(0.048) has q=0.96 < 1, so contact forces and the contact
 z-gradient act from t=0 even with u=0; the pre-registered premise "no drive
 subcases stay exactly static" is physically false. Not a solver error.
 Q5: 6 of 6 pairs have D_ct > 0 at every grid (gate >= 3 passes); initial slip
 precheck 0.275 / 0.088 / 0.262 > 1e-3 (a011).
A4 invariance: static + single-step on SQ, 72/72 pass (24 permutations plus
translate/rotate/mirror for both static and one step; max relative deviation
8.5e-14). Continuous G2 invariance 20/20 pass: plain/TW RMS max ratios to
tolerance: w 1.6e-12/1e-2, z 7.7e-14/1e-5, v 5.8e-13/1e-3, x 1.5e-15/1e-5;
permutation fwd/rev, translation, rotation, mirror all at round-off.
A5 grid convergence: 56/64 rows pass, 8 rows INSUFFICIENT (14 gate entries):
 Q2 w (both pairs, full and early; G1-G2 0.121/0.295, G2-G3 0.0185/0.0610),
 Q2 v (G1-G2 full 1.86e-3 and early 4.50e-3 vs 1e-3),
 Q5 w (G1-G2 0.104/0.201, G2-G3 0.0285/0.0909 vs 1e-2),
 Q5 v (G1-G2 full 1.01e-3 and early 1.93e-3),
 Q4_D0 and Q4_D1 z (G1-G2 full 1.06e-5 vs 1e-5; early passes; G2-G3 passes).
 All other case/field/pair rows pass. No tolerance was relaxed.
A6 Q4 qualitative passes at every grid: D1 zS - zD = +0.02312 > 0; six-edge
relative spread 3.10e-3 > 1e-6; e01 vs P-Q mean 1.57e-3; e23 vs P-Q mean
1.53e-3; S1 edge spread <= 6.8e-14.
Q3 vs Q4_S1 duplicate: exactly 0.0 at G1, G2, G3.

## Interpretation of the 22 FAIL rows

10 rows: Q3/Q4_S1 W_drive > 0 (design premise wrong: drive weaker than contact
gradient at q=0.96; negative drive work is the correct author-model result).
12 rows: Q4_S0/Q4_D0 static gate (design premise wrong: q=0.96 is not an
equilibrium; contact relaxation and material-dependent z response act without
drive).
Neither group indicates a solver, conservation or symmetry defect. Correct
static controls require a non-interacting configuration (q >= 1.2), deferred to
a pre-registered corrective attempt. A5 insufficiencies are reported, not
relaxed; a fourth grid (G4, k=0.01/256, same 640/8 scaling family = T009 g4
limits) is a candidate extension to test whether the legacy tolerance is met
by the finest pair.
