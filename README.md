# Atomic Robotics

**Does functional modularity emerge from the optimization of physical matter?**

Can optimized material develop reusable mechanical functions without being given a parts list? This private research repository contains the protocol, reference code and initial checks of a two-particle interaction. **No whole-robot experiment or claim of emergence yet.**

## Start here

**Decision for review — [E000074](LEDGER.md):** Can an existing simulator implement the specified pair law and support the two independent solvers? Which checks must we build ourselves? The fixed-step Verlet experiments below are preliminary diagnostics, not the manuscript's solver acceptance tests.

| Question | Saved evidence | What it supports |
| --- | --- | --- |
| [T001](research/tasks/T001.md) · Do force and potential agree? | [Report](runs/T001/a001/handoff.md) · [Corrections](runs/T002/a003/errata.md) | 72 finite-difference comparisons at fixed internal state. |
| [T002](research/tasks/T002.md) · Does the reference code agree, and what happens on release? | [Report](runs/T002/a003/handoff.md) · [Corrections](runs/T003/a002/errata.md) | 230 scalar comparisons. At one time step, energy rose over seven successive outer turns. |
| [T003](research/tasks/T003.md) · Does the rise continue? | [Report](runs/T003/a002/handoff.md) · [Turns](runs/T003/a002/data/turning_sequence_summary.csv) | Only one of five grids showed that early pattern. The first reversal was at turn 12. Long-term stability and cause remain open. |

## Check the recorded results

From the repository root, use Python 3.12 or later. No packages, network, API key or GPU needed for this step.

```sh
python -B scripts/review.py
```

The script verifies the [review snapshot](SHA256SUMS.txt), recomputes the two comparison tables' errors and locates outer turns directly in the five raw T003 trajectories. Expect 72 and 230 comparisons within tolerance, and a first-seven rise only at `N=12800`. Here `N` is the number of equal time steps over two simulation time units. This is **reanalysis of saved data**, not a new simulation or independent physical validation.

## Check the reference implementation

Start in a clean virtual environment (`python -m venv .venv`; activate with `.venv\Scripts\Activate.ps1` in PowerShell or `source .venv/bin/activate` on Unix). The original kit specifies Python 3.12; the recorded T002/T003 runs used Python 3.13.14 on Windows.

```sh
python -m pip install -r requirements.txt
python -B -m unittest discover -s tests -v
python -B -m atomlab preflight
```

These commands check software contracts; `official_mission_runner: false` is expected. See the [manuscript snapshot](protocol/Atomic_Robot_Mechanism_Discovery.tex), [versioned parameters](protocol.json), [original kit instructions](PROTOCOL.md) and [missing components](BACKENDS.md). Overleaf remains the writing workspace. Protocol changes require author review.

## How to review a run

1. Open the linked report, then the `pre_registration.md`, `params/`, `src/` and `data/` beside it. Compare predictions with the saved tables.
2. Look up the event IDs in the [research log](LEDGER.md). Check failed attempts too: T002 [shape error](runs/T002/a001/src/stage1_compare.py) and [swapped labels](runs/T002/a002/stage1_scalar_compare.csv); T003 [original aggregation](runs/T003/a001/src/summarize_t003.py) and [correction](runs/T003/a002/src/summarize_t003.py).
3. Open an issue with the observation, expected result, evidence path, and decision needed. One research question per branch and pull request. Cite the commit and event IDs. Append corrections and new attempts; never replace evidence to make a check pass.

## Scope of this copy

This is a **private collaboration snapshot**, not a public release or anonymized submission. The reference kit is at the root. `research/` preserves historical task instructions; `runs/` preserves selected original scripts and CSVs, not complete execution directories. Historical commands assume the original nested kit layout and may overwrite data. Do not run them here. The full logs, original manifests, duplicate attempts and machine-specific metadata remain in the original archive. A personal path in the T001 handoff was removed. The T003 configuration retains the original a001 registration; a002 is the corrected reporting attempt.

`LEDGER.md` is a read-only snapshot through E000075. Only the original recorder appends events. For a later export, check the prior log is an exact prefix, review newly selected artifacts, and add their checksums. No automatic sync. Keep private configuration, credentials, local environments and unrelated manuscripts out of Git. Agree on authorship, licensing and release scope before distribution.
