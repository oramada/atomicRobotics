# T011 a004 pre-registration: Q2/Q5 refinement analysis-only retry (supersedes a003 execution only)

This is an analysis-only attempt. It changes NO physical condition, NO grid,
NO tolerance, NO simulation input and NO acceptance rule from T011 a003
`pre_registration.md` (sha256 da6bd709cd373fd0ea22489fe42599ce251a49d4a0c68f6aa637d4c9f8d402be).

- Raw simulation outputs in `data/runs/l3_*` and `data/l3_runs_index.csv`,
  `data/g4_prefix_check.csv` are byte-identical copies of sealed T011 a003
  (manifest sha256 4feb002cb0cc8ecb2618a9e07a67f13e5d6c5f9f97164a5a718712367f94de8a;
  source hashes verified after copying). No simulation is run in a004.
- Frozen grids G4-G7 and tolerances x 1e-5, v 1e-3, w 1e-2, z 1e-5; windows full
  [0, 0.005] and early [0, 3.125e-4]; primary pass = 16 RMS checks (plain and
  corrected TW RMS for x, v, w, z, full and early); trend and reference rules
  are exactly those of a003 section 4.

Harness-only fixes relative to a003 `analyze_refinement.py`:
1. Review G4 short-window cross-check: substeps CSV is compared only on columns
   present in SUB_FIELDS (`t_start, t_end, k, W_drive, D_contact_n, D_contact_t`);
   spin columns `w0_0..w3_2` are compared on `trajectory.csv` rows within
   [0, 3.125e-4]. Both comparisons must match to 0.0 for exact_match=True.
2. Common-node count between coarse grid (length La) and fine grid (length Lb,
   stride step=2): fixed from `min(La, Lb//step)` (which dropped the final node)
   to `min(La, (Lb - 1)//step + 1)` so both endpoints t=0 and t=window end are
   included and common times match to <= 1e-15. a003 never reached this line.

Exit code 0 and `summary.md` written if script completes; outputs per a003
section 5. Read-only on sealed T010 a011, a014 and review_gpt_02.
