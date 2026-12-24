# T009 Errata Appendix: T008 Experiment 6 Grid 3 Signed Driving Work

Task: T009. Reference correction events: E000283 (T008 first evidence review) and
E000292 (T008 independent replay review). All T008 attempts, including runs/T008/a005,
runs/T008/a008 and runs/T008/a009, are read-only and were not modified.

## Scope

This appendix corrects only the reporting label of the signed driving-work statistics
for T008 experiment 6 (`exp6_broadcast_drive`) at grid 3. It does not change any T008
trajectory, threshold, gate flag or verdict. In particular the T008 verdict
`all_layer2_pass = False` remains unchanged.

## Correct statistics at grid 3

From the sealed T008 summary file
`runs/T008/a005/data/runs/exp6_broadcast_drive_g3_summary_core.json`
(read-only; identical values were independently recomputed in E000289 and E000292):

Per-particle signed driving work totals (discrete substep sum, per particle, J):

- particle 0: W_drive_total = +5.329206652765839e-06
- particle 1: W_drive_total = +9.085462904840811e-08
- particle 2: W_drive_total = +7.246753979517480e-07

Per-particle separately accumulated negative driving work (J):

- particle 0: W_drive_neg[0] = -5.844907494756667e-11
- particle 1: W_drive_neg[1] = -9.846255460647705e-10
- particle 2: W_drive_neg[2] = -6.098245875591862e-10

Therefore the sum of the three separately accumulated particle negative terms is

    sum_i W_drive_neg[i] = -1.6528992085715233e-9 J.

By contrast, if each accepted substep first sums the three particle driving works
(W_drive = W_drive_0 + W_drive_1 + W_drive_2) and then its negative part is accumulated,
the result is

    W_drive_neg_steps = 0.0 J,

and the corresponding positive part is W_drive_pos_steps = 6.144736679766005e-06 J.
The aggregate total is W_drive = 6.144736679766005e-06 J.

## Wording requirement

The value -1.6528992085715233e-9 J is the sum of three separately accumulated discrete
per-particle negative driving-work terms. The value 0 J is the discrete per-step
aggregate negative part after summing the three particle terms first. These are
different discrete statistics, both computed on accepted substeps.

Neither number may be described as an already proven continuous-time integral of the
negative part of the driving power. Any continuous-time statement would require its own
definition (for example, an integral of a negative-part power along a time-resolved path)
and its own convergence check. No such continuous-time proof is made here.

## Numerical provenance

- T008 frozen raw runs: runs/T008/a005/data/runs/exp6_broadcast_drive_g3_*.
- T008 corrected analysis: runs/T008/a008/data/.
- Independent replay and signed-work recomputation: runs/T008/review_gpt_01/
  (E000289, E000292).
- Ledger: E000283, E000292.
