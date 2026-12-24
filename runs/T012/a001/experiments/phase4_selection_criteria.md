# T012 Phase 4 — Candidate Selection Criteria (Frozen BEFORE Selecting Candidates)

- **Task**: T012 independent technical-route review.
- **Version**: `T012-phase4-selection-v1`.
- **Status at freeze**: Phase 1 requirements (`requirements_frozen.md`), Phase 2 survey (`survey/phase2_survey.md`), Phase 3 strict matrix (`survey/phase3_matrix.json`), and local toolchain/network feasibility probes are complete. **Zero external simulator packages have been installed and zero simulator runs have been executed.** All Phase 3 external simulator run-verification flags are `NOT TESTED`.
- **Binding rule (prompt Section VI & Section VII.8)**: These criteria are published and their SHA256 hashes recorded in the scientific ledger via `PROPOSAL` **before** applying them to choose the 2–3 Phase 4 candidate frameworks. Criteria, gates, rows and ranking keys may not be altered after seeing rankings or experimental results.
- **Machine-readable twin**: `experiments/phase4_selection_criteria.json` (hashed in the same ledger `PROPOSAL`). Deterministic application script: `scripts/select_phase4_candidates.py` -> `experiments/phase4_selection.md` + `experiments/phase4_selection.json`.

## 1. Scope and purpose of Phase 4 selection

Prompt Section VI asks for **2–3 most promising candidate frameworks** to undergo minimal reproducible experiments 1–7 on the actual physics of the manuscript, on **this local machine** (Windows 11, Intel Core Ultra 5 225H 14C/14T CPU, Intel Arc 130T integrated GPU with **no NVIDIA CUDA and no RT cores**, 31.5 GiB RAM, Python 3.12.10 / 3.14.3 installed, MSVC 2022 BuildTools 17.14 + CMake + Ninja installed but not on `PATH`).

Selection serves two distinct questions that must not be conflated:
1. **Can an existing engine host the custom D-law (Route C / Route B+C)?** — tested by hosting engines in Track I and particle/DEM engines in Track II.
2. **Can an existing programmable computing framework accelerate an independently written solver (Route D / Route E)?** — tested by kernel/MD programming frameworks in Track III.

We explicitly **do not** select `SelfDev` as an external candidate. Our existing self-developed solver is not ground truth (prompt VII.4) and is never embedded inside another simulator or used to feed trajectories, contact modes or neighbor lists into candidates (prompt VII.1–VII.2). Its sealed T010/T011 outcomes are cited only as historical context alongside analytic solutions, conservation laws, and fresh clean-room reference integrators.

## 2. Why track-based selection instead of a global total score

Prompt Section V forbids using a single total score to mask failure of critical physical requirements. Phase 3 assigned letter grades `A–E/U` (plus independent `run_verified` columns); summing or averaging letters across 32 heterogeneous rows would allow excellent engineering scores (e.g., `R23` Python API or `R22` batch reset) to hide an `E` or `D` on the custom force law (`R04`) or friction (`R13`).

We therefore partition all **18 external matrix tools** into **3 disjoint architectural tracks** and apply:
- **Hard eligibility gates H1–H5** (pass/fail, non-compensatory); followed by
- **Track-local lexicographic ordering** on a small sequence of explicitly ordered criteria (never a weighted sum), so higher-priority physics criteria cannot be compensated by lower-priority convenience criteria.

At most **one winner per track** is selected, giving at most **3 selected external candidates** (inside the prompt's 2–3 range). If a track has zero survivors, we select zero from it and explain why rather than filling a quota with a physically unsuitable tool.

### Track membership (disjoint, exhaustive over the 18 external matrix tools)

| Track | Architectural meaning | Member matrix columns |
|---|---|---|
| **Track I** — scene / multibody / mechanics host | Rigid/deformable-body or scene-graph hosts where custom forces must coexist with scene contacts and an engine stepping loop | `MuJoCo`, `Chrono`, `SOFA`, `PhysX`, `IsaacSim`, `Genesis`, `SICONOS` |
| **Track II** — particle / DEM / MD plugin engine | Particle engines with pair-force / fix extension interfaces, domain decomposition and built-in neighbor lists | `LAMMPS`, `HOOMD`, `YADE`, `LIGGGHTS`, `MercuryDPM`, `hoomd-rs` |
| **Track III** — programmable kernel / MD code framework | Compiler / kernel / array-transformation frameworks where the researcher writes forces AND integrators as custom code | `Taichi`, `Quadrants`, `JAX-MD`, `Warp`, `Newton` |

`Newton` is assigned to Track III as a Warp-kernel solver collection; placing it in Track I would give the exact same outcome because it fails both H3 (`R24=E` locally) and H5 (`R04=D, R12=D, R13=D`) independently of track.

## 3. Target Python environment (fixed in advance)

All Python-based Phase 4 isolated environments will be created with **CPython 3.12.10** at `C:\Users\MY PC\AppData\Local\Programs\Python\Python312\python.exe` into new venv directories under `runs/T012/a001/envs/` only:
- Python 3.12.10 is built with `MSC v.1943` (VS2022 v143 ABI family, matching local MSVC 14.44).
- `taichi 1.7.4` publishes `cp312` Windows wheels but **no `cp314` wheel** (verified `https://pypi.org/pypi/taichi/1.7.4/json`).
- `quadrants 1.6.0` (`cp312`), `jaxlib 0.12.2` (`cp312`), `mujoco-core 4.2.0` (`py3`), and `lammps 2025.7.22.4.0` (`py2.py3-none-win_amd64`) all have compatible Python 3.12 wheels.
- Nothing is installed into global/system Python, existing project venvs, or any T011 environment. Only package installation is targeted for authorization; `pip` installs from PyPI over HTTPS, with exact package versions and wheel hashes logged.

## 4. Hard eligibility gates H1–H5 (non-compensatory)

Evidence values for tool-specific booleans are recorded in `experiments/phase4_local_facts.json` with citations to Phase 2 upstream files, `verified_citations.json`, `phase4_download_candidates.json` and `local_toolchains.json`.

### H1 — Native Windows execution in an isolated user-space directory (no WSL/VM/Docker)
`local_facts.native_windows_isolated == true`.
Must run the custom-force physics natively on Windows 11 x86_64 **without** WSL2, a Linux VM, or Docker, and install/extract solely under `runs/T012/a001/envs/` without administrator rights or system configuration changes.

### H2 — Reachable standard distribution and available local toolchain
`local_facts.reachable_dist_and_toolchain == true`.
- Distribution must come from an official channel reachable from this machine: PyPI wheels via `files.pythonhosted.org` (HTTP Range `206` verified in E000509) or GitHub release-assets (HTTP Range `206` verified for SOFA Win64 zip in E000509).
- Conda-only distribution fails H2 because `conda.anaconda.org` returned HTTP `403` from this host and no conda/micromamba/mamba is installed (`local_toolchains.json`).
- PyPI name collisions/placeholders fail H2 (`pychrono` 1.1.0 is an unrelated timer library; `projectchrono` 0.0.0 is a 0-byte-placeholder package; `pychrono` official releases have **zero binary assets** on GitHub for `v11.0.0-beta.3`, forcing a full C++ source build).
- Full engine source rebuilds and missing toolchains fail H2 (Rust `cargo`/`rustc` absent for `hoomd-rs`; full C++ engine source builds for `LIGGGHTS` / `MercuryDPM` without verified official prebuilt native Windows archives).
- **Exception that passes H2**: building a small single-file C++ plugin (not the engine) with the already-installed MSVC 2022 BuildTools against a prebuilt `lammps.lib` bundled inside the official PyPI `lammps` wheel (verified central directory in E000510) — subject to runtime `PLUGIN`-package and ABI preflight checks after install.

### H3 — Local hardware compatibility and non-serial local parallel path (no NVIDIA CUDA/RTX required)
`local_facts.runs_without_cuda_for_custom_model == true` **AND** frozen Phase 3 `matrix[tool]["R24"] != "E"`.
- The custom D-law loop must execute on local CPU or local Intel Arc without an NVIDIA GPU. This eliminates `IsaacSim` for local execution (Isaac Sim requirements specify 32 GB RAM, RTX 4080 / 16 GB VRAM class GPU, and explicitly state unsupported without RT cores — survey §4.4 citing official docs L548, L556, L560, L580).
- `matrix R24 == E` on local hardware also eliminates `Warp` (local CPU runtime is documented serial in `runtime.rst` L48 while GPU backend needs CUDA) and `Newton` (GPU solvers need CUDA; without CUDA Newton degrades to MuJoCo CPU wrapper), plus any other locally serial/non-parallel entry already excluded elsewhere.
- **Fairness note**: H3 only judges suitability for on-machine Phase 4 tests on this specific Intel-Arc host. It is **not** a claim that Warp or Newton are unsuitable on an NVIDIA GPU cluster.

### H4 — Isolated size budget
`local_facts.size_within_budget == true`.
Interface download must be `<= 1000 MB` and unpacked footprint `<= 3.0 GB` (no multi-GB Isaac Sim platform package set), fitting comfortably inside `runs/T012/a001/envs/` alongside T011 memory/disk usage without touching other drives or system directories.

### H5 — Core custom-physics and integrator interface floor (from frozen Phase 3 matrix)
For every row in **`H5_rows = ["R04", "R06", "R12", "R13", "R14", "R20"]`**, the frozen Phase 3 matrix grade must be in `{A, B, C}` (never `D`, `E`, or `U`):
- `R04` custom interparticle potential and forces;
- `R06` dynamically varying interaction radius driven by internal state `z`;
- `R12` normal damping (active only for `q<1`, exact cutoff);
- `R13` smooth regularized tangential friction (`mu N_ij w_t / sqrt(|w_t|^2 + eps^2)`). `SICONOS` has native Coulomb friction-cone LCP (`R13=E`), a different physical approximation that cannot silently substitute for R13;
- `R14` off-center contact friction torques and spin (centre-applied tangential forces violate L575);
- `R20` ability to drive custom/adaptive time stepping (including step bisection on hard kinks) rather than being locked into a non-replaceable internal `simulate()` stepper (`PhysX` is `D` on `R20`; `HOOMD` is `D` on `R20`). Grade `C` is admitted so Track II/III frameworks that expose raw state arrays and external step loops (e.g., LAMMPS custom `Fix` loop, Quadrants custom loop) are tested fairly.

`U` fails H5 because minimal scarce test budget should not be spent reverse-engineering unverified fork interfaces (`LIGGGHTS`, `MercuryDPM` have `U` on `R04`/`R13`) when verified `B` interfaces exist.

## 5. Track-local lexicographic ranking (applied ONLY among H1–H5 survivors)

`grade_order = {A:0, B:1, C:2, D:3, E:4, U:5}`. `core_physics_rows = ["R04","R06","R07","R08","R12","R13","R14"]`.

### Track I order
1. **I1 — Core physics custom-development count**: ascending count of grade `C` on `core_physics_rows`. On a scene/multibody host, `C` means writing a large amount of surrounding custom machinery around an engine abstraction, whereas `A/B` means configuration or an official local extension hook. Lower `C` count ranks first; higher `A` count does **not** compensate a `C` (pure `C`-count first).
2. **I2 — Integrator grades**: ascending tuple `(grade_order[R20], grade_order[R21])`.
3. **I3 — Official download size**: ascending install download MB (official dependency closure `total_download_mb` for `mujoco-core==4.2.0` from `official_dep_closures_py312.json`; verified `219.43` MB archive size for SOFA Win64 zip).

### Track II order
1. **II1 — Integrator grade**: ascending `grade_order[R20]`.
2. **II2 — Core physics custom-development count**: ascending count of `C` on `core_physics_rows`.
3. **II3 — Official download size**: ascending `total_download_mb` from official dependency closure (`lammps==2025.7.22.4.0`).

### Track III order
1. **T31 — Local parallel matrix grade**: ascending `grade_order[R24]` on local hardware. Prefers frameworks with documented local CPU multithreading / non-CUDA GPU backends (`B`) over weaker local parallel grades (`C`).
2. **T32 — Official dependency-closure installation cost**: ascending tuple
   `(n_sdist_only_packages, total_official_download_mb, n_distributions)`
   from `evidence/official_dep_closures_py312.json`, computed by resolving **plain `pip install <pkg>==<version>`** metadata on Python 3.12 / `win_amd64` **without `--no-deps` pruning**, choosing only binary wheels when available and recording any package with no compatible binary wheel in `n_sdist_only_packages`.
   - *Why no `--no-deps` pruning*: bypassing a framework's declared dependencies changes the official tested environment and must not be mixed silently into a standard-install comparison. (If we later propose a minimal `--no-deps` subset for any tool, it will be recorded explicitly as a separately labeled deviation with its own risk note.)
   - *Why neighbor-list convenience does not rescue heavy dependency closures here*: Experiments 1–7 use `N <= 4` sites (`<= 6` unordered pairs), where exact all-pairs enumeration is trivial and eliminates neighbor-list cutoff/skimming errors (R26). A larger MD convenience feature set that drags in heavy unrelated scientific/ML packages therefore does not outweigh a smaller official runtime for these tests.
3. **T33 — Integrator and physics tie-break**: ascending tuple `(grade_order[R20], count_C_core, -count_A_core)` where counts are on `core_physics_rows`.

### Deterministic tie-break and immutability
If two candidates tie on **every** tuple element in their track rule, break ties by **alphabetical order of matrix tool name** and flag `alphabetical_tiebreak_used = true` in the selection report.

## 6. How eliminated tools are reported and what is NOT claimed

`scripts/select_phase4_candidates.py` evaluates H1–H5 in fixed order `H1 -> H2 -> H3 -> H4 -> H5` for every non-surviving aspect of **every** one of the 18 external tools (reporting **all** failed gates, not just the first), lists matrix grades used, gives track rankings for survivors, and writes explicit elimination reasons for every non-selected tool (both gate-eliminated and track-ranking non-winners such as runner-up `SOFA` or `Taichi`).

Non-selection for local Phase 4 on-machine experiments is **not** a claim that an eliminated simulator is scientifically worthless in general or on other hardware. Phase 7 route analysis still uses Phase 2/3 evidence for routes that depend on non-locally-tested tools (e.g., Warp/CUDA on external GPUs, Chrono C++ multibody physics on a Linux/conda host).

## 7. Subsequent steps after candidate selection (separate authorization gate)

Before **any** package download/installation, C++ plugin compilation, or venv creation:
1. Write and hash-freeze `experiments/preregistration.md` + `prereg_config.json` (experiments 1–7 exact equations, analytic references, initial states, acceptance thresholds, 16-extra-bisection rule, hard child-process wall-clock caps and process-tree kill commands, total compute budget and coexistence protections for T011) and `experiments/phase5_fairness.md`.
2. Write `experiments/install_plan.md` with exact packages, versions, sizes, isolated paths, MSVC environment invocation, LAMMPS preflight checks, and rollback/cleanup plan.
3. Present candidate list, install requirements, test design, acceptance criteria and compute budget to Philip via `AskUserQuestion` and **wait for explicit authorization**. Only authorized packages are installed, only in the authorized isolated directories.
