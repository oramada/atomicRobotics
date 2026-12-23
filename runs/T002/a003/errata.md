# T002 errata for T001 handoff and replicate metadata

Status: corrections prepared from read-only recomputation; original T001 files were not altered.
Actor: WB. Task: T002. Attempt: `runs/T002/a001`.
Corrected handoff: `runs/T001/a001/handoff.md` (ledger E000023).
Recomputation source: `runs/T002/a001/src/verify_t001_evidence.py` (Python standard library only).
Recomputation outputs: `data/t001_evidence_check.json`, `data/q12_left_recomputed.csv`, `logs/evidence_check_stdout.txt`.

## Evidence-chain verification before corrections

- `runs/T001/a001/SHA256SUMS.txt` SHA256 is
  `eaa4c6f6922f04eacc870006842a2a82e266823ab6ec3949ef603834620586ad`,
  matching the manifest summary recorded in ledger E000023.
- All 23 files listed in the manifest exist and match their listed SHA256; no bad entries.
- The nine data/summary files in `runs/T001/a002/data/` have SHA256 identical to the nine in
  `runs/T001/a001/data/` (recomputed; all identical).
- Conclusion: the T001 evidence chain is intact. The defects below are in narrative handoff values
  and one replicate metadata label, not in the stored raw CSVs or gate results.

## Erratum 1: handoff q=1.2 left-side energy samples (E000023; handoff line 85)

Original text (handoff.md line 85):
`At q0=1.2: U(1.2-1e-2)=-8.4375e-7, U(1.2-1e-7)=-8.4375e-13, U(1.2+)=0, limit 0.`

Independent Appendix B.1 recomputation at q0=1.2 with `b_i=b_j=1`, `z=0`:
`U(q) = K h^3 A(q) - Gamma h^2 B(q)`, `K h^3 = 0.3125`, `Gamma h^2 = 1.5625e-4`,
`B(q) = (1-((q-1)/delta)^2)^2` for `1<q<1+delta`, `A=0` for `q>=1`.

| quantity | original handoff value | correct B.1 value | abs difference | relative to correct |
|---|---:|---:|---:|---:|
| U at q=1.2-1e-2 (q=1.19) | -8.4375e-7 | -1.4853515625000148e-6 | 6.416015625000149e-7 | 0.43195 |
| U at q=1.2-1e-7 (q=1.1999999) | -8.4375e-13 | -1.562499221893007e-16 | 8.435937500778107e-13 | factor 5400.0 too large in magnitude |

The correct values equal the stored raw rows in `runs/T001/a001/data/boundary_samples.csv`
(b1_1, q0=1.2, left, offsets 1e-2 and 1e-7) and the independent recomputation exactly
(absolute difference 0.0). All eight q=1.2 left-side rows (two b cases x four offsets) in the CSV
match B.1 recomputation: U and radial force difference 0.0; secant differences <= 3.5e-17.
The handoff statement `U(1.2+)=0, limit 0` is correct.

Impact scope: narrative sample values in handoff only. No gate, pass/fail flag, manifest hash or
summary metric depends on these two numbers; `boundary_limits.csv` and
`derived_boundary_summary.csv` were computed from the raw CSV and remain correct. The qualitative
conclusion (U and first derivative join continuously at q=1.2 at value 0) is unchanged.

## Erratum 2: b-group attribution of the finest-offset secant residual (E000023; handoff line 82)

Original text (handoff.md lines 81-82):
`Finest-offset (q offset 1e-7) one-sided secant vs slope limit: max 3.125000628149653e-7 at b=1, q0=1, left side`.

Recomputed from `boundary_samples.csv` at offset_q=1e-7:
- maximum over all b groups is `3.125000628149653e-7` at `b_case=b0_1` (`b_i=0, b_j=1`), `q0=1.0`, left side.
- the `b1_1` (`b_i=b_j=1`), `q0=1.0`, left-side value is `3.1249959217549694e-7`.
`derived_boundary_summary.csv` already lists the maximum under `b0_1`; only the handoff sentence
misattributes it to `b=1`.

Impact scope: attribution/group label only. Maximum value, pass flag (`<=1e-6`) and conclusions are
unchanged.

## Erratum 3: replicate summary attempt label (a002 data metadata)

File `runs/T001/a002/data/summary.json` field `"attempt"` is `"a001"`; correct identifier is `"a002"`.
Cause: copied `src/run_t001.py` line 242 hardcodes `"attempt": "a001"`; the a002 source is byte-identical
to a001 source, so the replicate wrote the wrong label.
Impact scope: metadata label only. All nine data/summary files in a002 have SHA256 identical to a001
(recomputed), and counts/metrics are identical. No numerical conclusion changes. The a001 summary label
`"a001"` is correct.

## Erratum 4: cited ledger range in handoff header (minor, handoff line 4)

Handoff line 4 says `Ledger events for this handoff: E000007-E000022`. The handoff's own final
READY_FOR_REVIEW event is E000023; E000022 is a curvature observation. Correct range for this handoff
is E000007-E000023 (E000024 is the Reviewer's static review; E000025 assigns T002).
Impact scope: bibliographic pointer only; no data or gate effect.
