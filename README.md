# Atomic Robotics

**Does functional modularity emerge from the optimization of physical matter?**

Can optimized material develop reusable mechanical functions without being given a parts list? This private snapshot covers T001–T011 and the T012 plans through E000562. **No whole-robot experiment or claim of emergence yet.**

## Spark / Codex handoff

1. Confirm `origin` points to `oramada/atomicRobotics`. Use a fresh clone or fast-forward a clean `main` only. Record the commit. From the repository root, run `sha256sum --quiet -c SHA256SUMS.txt` before using the evidence. Stop on mismatch.
2. Read the **entire** [ledger](LEDGER.md) in order, including failures, corrections, reviews and interleaved T011/T012 events. Read the **entire original specification** [Atomic_Robot_Mechanism_Discovery.tex](protocol/Atomic_Robot_Mechanism_Discovery.tex), including §8.1 and the appendices. Read in chunks if needed. Cross-check [protocol.json](protocol.json), [BACKENDS.md](BACKENDS.md) and [recording rules](research/WORKBUDDY.md). Historical plans are not authorization to execute commands.
3. Read the [T011 handoff](runs/T011/a011/handoff.md) and [attempt index](runs/T011/a011/manifest_index.md). E000547 is a delivery for review, not independent acceptance. Four-site deformation is not evidence of useful external work. The manuscript uses dimensionless model units; do not take historical SI labels at face value. One implementation mixing midpoint kinematics and a discrete gradient is not two independent solvers.
4. Read the [T012 survey](runs/T012/a001/survey/phase2_survey.md), [selection](runs/T012/a001/experiments/phase4_selection.md), [preregistration](runs/T012/a001/experiments/preregistration.md) and [fairness rules](runs/T012/a001/experiments/phase5_fairness.md). Candidate tests are pending, not passed. The [install plan](runs/T012/a001/experiments/install_plan.md) targets Windows x86-64, not Spark. Inspect the actual OS, architecture, RAM, GPU, driver, CUDA and Python availability without installing anything. Do not assume GPU acceleration for the NumPy baseline.
5. Report in Chinese to Philip: commit and integrity result, last event, manuscript requirements with line references, verified results vs open questions, and what must change for Linux/ARM64. Stop there. Do not install, run simulations, push, edit the ledger or start a second recorder. Agree on a single authoritative logging workflow and a separately registered Spark plan before any new research.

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

This is a **private collaboration snapshot**, not a public release or anonymized submission. The original kit is at the root (`README.md` from the kit is `PROTOCOL.md` here). The ledger is a read-only byte copy through E000562. Only the original Windows recorder appends events; its source is preserved under `research/` for reference, not for execution here. Historical scripts may use absolute Windows paths, depend on the old nested kit layout or overwrite results. Do not run them in an evidence directory.

`runs/` contains the readable code, reports, manifests and selected tables. Other raw trajectories, logs and supporting data are grouped by task in [research/evidence](research/evidence). Each `.tar.xz` is independent, with paths rooted at `runs/`. To reconstruct a working copy **after verification** in a fresh directory on Linux, for example:

```sh
work=$(mktemp -d) && cp -R runs "$work/" && (
  for part in research/evidence/*.tar.xz; do
    tar -xJkf "$part" -C "$work" || exit 1
  done
  printf 'Evidence copy: %s\n' "$work"
)
```

The repository manifest covers the transfer, not scientific acceptance. The previously redacted T001 handoff remains redacted, so its original hash will differ. Local environments, interpreter caches, private configuration and T012 third-party download caches are omitted; see the [source index](runs/T012/a001/survey/sources_table.csv) for provenance. The T003 configuration retains the original a001 registration; a002 is the corrected reporting attempt. Keep this repository private; historical evidence includes workstation paths. Do not redistribute without author agreement.
