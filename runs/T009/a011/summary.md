# T009 a011 Part 5/9 summary: strategy accuracy and cost vs grid-7 reference

All numbers below are OBSERVED from the frozen analysis of read-only a002 and
a010 outputs. Reference is a002 p1_exp5_g7 (k = 4.8828125e-6 s, provisional).
Tolerances: x 1e-5, v 1e-3, w 1e-2, z 1e-5.

## Accuracy vs reference (RMS dense / RMS early S1) and acceptance

| run | dense x | dense v | dense w | dense z | early x | early v | early w | early z | pass dense/early |
|---|---|---|---|---|---|---|---|---|---|
| A g3 | 2.04e-7 | 8.64e-4 | 9.36e-2 | 2.12e-6 | 9.05e-8 | 2.71e-3 | 2.95e-1 | 9.75e-7 | F / F |
| A g4 | 6.52e-8 | 2.75e-4 | 2.76e-2 | 8.46e-7 | 2.49e-8 | 1.04e-3 | 1.04e-1 | 2.45e-7 | F / F |
| A g5 | 1.17e-8 | 3.96e-5 | 3.91e-3 | 1.51e-7 | 2.29e-9 | 1.54e-4 | 1.52e-2 | 5.54e-8 | T / F |
| A g6 | 3.50e-9 | 9.48e-6 | 9.65e-4 | 6.72e-8 | 4.09e-10 | 3.72e-5 | 3.80e-3 | 1.03e-8 | T / T |
| A g7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | reference |
| B g3 combined | 3.48e-8 | 5.25e-6 | 4.50e-4 | 2.33e-7 | 0 | 0 | 0 | 0 | T / T |
| B g4 combined | 1.15e-8 | 2.10e-6 | 1.82e-4 | 7.39e-8 | 0 | 0 | 0 | 0 | T / T |
| C g3 | 3.09e-9 | 6.19e-7 | 7.07e-5 | 1.15e-7 | 7.84e-11 | 1.44e-7 | 1.24e-4 | 2.77e-9 | T / T |
| C g4 | 1.47e-9 | 6.59e-7 | 7.00e-5 | 3.31e-8 | 8.03e-11 | 9.10e-7 | 1.25e-4 | 2.67e-9 | T / T |

Adjacent self-convergence (dense w, early w): A 34 9.78e-2/3.12e-1,
45 2.94e-2/1.11e-1, 56 4.15e-3/1.61e-2, 67 9.65e-4/3.80e-3 (only 67 passes);
B b_g3 vs b_g4 3.08e-4/0 (pass); C c_g3 vs c_g4 2.34e-13/0 (w), v 2.23e-8,
x 2.11e-9, z 8.19e-8 (pass).

## Cost (same exp5, T = 0.005 s)

| run | substeps | solve calls | Newton iters | wall s | wall per sim s | max k*Lambda_f | max Newton resid | dE endpoints | ledger gap |
|---|---|---|---|---|---|---|---|---|---|
| A g3 | 125 | 162 | 421 | 2.28 | 455 | 0 | 7.05e-13 | -3.07e-4 | 1.27e-14 |
| A g4 | 213 | 251 | 513 | 4.16 | 833 | 0 | 9.97e-13 | -3.07e-4 | 1.44e-13 |
| A g5 | 388 | 427 | 772 | 7.88 | 1576 | 0 | 9.94e-13 | -3.07e-4 | 5.85e-14 |
| A g6 | 737 | 777 | 1197 | 10.09 | 2019 | 0 | 7.67e-13 | -3.07e-4 | 1.69e-14 |
| A g7 | 1434 | 1474 | 2271 | 19.48 | 3895 | 0 | 7.68e-13 | -3.07e-4 | 4.64e-15 |
| B g3 | 485 | 522 | 588 | 11.74 | 2348 | 0 | 9.80e-13 | -3.07e-4 | 1.56e-14 |
| B g4 | 549 | 587 | 676 | 12.42 | 2483 | 0 | 9.93e-13 | -3.07e-4 | 1.18e-13 |
| C g3 | 2836 | 2881 | 5772 | 73.12 | 14624 | 0.9997 | 9.65e-13 | -3.07e-4 | 1.70e-14 |
| C g4 | 2877 | 2922 | 5796 | 70.99 | 14197 | 0.9997 | 9.97e-13 | -3.07e-4 | 1.37e-13 |

C details: friction pre-rejects 2726 (g3) / 2703 (g4), post 6 / 6, friction
splits 2732 / 2709, pre-screen total 2727 / 2704, post 6 / 6, max screen depth
8 / 7, min accepted k 9.54e-9 both, contact exits 3 and cutoff exit 1 (same as
g7), rounded max k*Lambda_f 0.99970 on accepted steps. B boundary energy jump
0.0 for both combined runs.

## Reading

1. Uniform refinement becomes acceptable only at g6 (early w 3.80e-3 within
   1e-2; g5 early w 1.52e-2 still fails). g6 is the cheapest uniform strategy
   that passes both pre-registered accuracy criteria (10.09 s, 737 substeps).
2. T009-B (diagnostic early-window refinement only) passes both criteria with
   485/549 substeps because the window is literally the g7 trajectory; it is
   not a general method and its wall time (11.74/12.42 s) is slightly above
   g6 because the window runs at g7 step size.
3. T009-C meets the primary accuracy criterion with a wide margin (dense w
   7.1e-5, early w 1.2e-4) and its g3/g4 difference is essentially zero in w
   (2.3e-13), i.e. the adaptive trajectory is grid-converged. Its difference
   from the g7 reference (~1.2e-4 early w, 7e-5 dense w) is therefore the
   remaining error of g7 itself rather than an error of C.
4. However C is not a cost saver at these tolerances: 2836-2877 substeps and
   ~71-73 s wall, i.e. 3.6-3.8x g7 and 7x g6 wall. For the 1e-2 spin
   tolerance, uniform g6 already suffices at 10 s. C's value is diagnostic:
   it confirms the Part 4 derivation that the missing velocity-dependent
   dissipative rate controls the early-time grid sensitivity, and it removes
   that sensitivity (g3 and g4 agree to 1e-13 in w).
5. Equal-accuracy efficiency order (passing runs only): A g6 < B g3 < B g4
   < A g7 << C g4 < C g3. Efficiency advantage is claimed only among runs that
   pass the same accuracy gate; g3-g5 of A are faster but fail early S1.

Figures: fig_p5_early_v_diff_vs_g7.svg, fig_p5_early_w_diff_vs_g7.svg,
fig_p5_full_x_diff_vs_g7.svg, fig_p5_full_z_diff_vs_g7.svg.
Tables: data/p5_accuracy_long.csv, p5_accuracy_summary.csv, p5_cost.csv,
p5_energy_terms.csv, p5_event_times.csv, p5_summary.json.
