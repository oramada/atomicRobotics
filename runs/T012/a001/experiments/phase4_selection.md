# T012 Phase 4 — Candidate Selection Result (Mechanical Application of Frozen Criteria)

- Frozen criteria: `experiments/phase4_selection_criteria.json` (sha256 `9af0b67f7b54469690070c1caebf6ece9728f9a7380a742393ffeb2288770191`) and `.md` (sha256 `a5c510361f223f6be9ab7993f0376ca31f72275ddd75b43bcbe04effc4bc5b4d`).
- Ledger freeze: `CORRECTION E000532` recording exact hashes (explicitly superseding placeholder-token `PROPOSAL E000530`; criteria bytes unchanged). Both hashes re-verified by `scripts/select_phase4_candidates.py` immediately before selection; script aborts on any mismatch.
- No simulator package has been installed and no simulator has been run. Every external tool remains `run_verified = NOT TESTED` below.

## 1. Selected external candidates (one winner per architecture track, max 3)

| Track | Selected candidate | Why it won (frozen rule) | Proposed install target (isolated Python 3.12.10 venv) |
|---|---|---|---|
| Track_III_programmable_kernel_MD | **Quadrants** | Track III winner: T31 local R24=B ties with Taichi and beats JAX-MD (R24=C). T32 tuple (n_sdist, download_MB, n_dist) = (0, 47.32, 16) beats Taichi (0, 97.72, 8) on total official download MB (which frozen T32 checks before package count). | `quadrants==1.6.0` exact official closure pins (16 dists, 47.32 MB download, 0 source builds). Custom D-law forces and custom integrators written in Quadrants `@kernel` loops (CPU LLVM backend; optional Vulkan Intel Arc probe only as labeled bonus). |
| Track_II_particle_DEM_MD_plugin | **LAMMPS** | Track II winner and sole Track II survivor of H1-H5 (B on R04/R06/R07/R08/R12/R13/R14 via official Pair/Fix plugin interface, C on R20 custom loop). | `lammps==2025.7.22.4.0` wheel (67.6 MB) + single-file C++ `Pair`/`Fix` plugin `.dll` compiled locally with existing MSVC 2022 BuildTools + CMake against wheel-bundled `lammps.lib` and tag-matched `lammpsplugin.h` (already downloaded). Preflight checks `PLUGIN` package and ABI. |
| Track_I_scene_multibody_host | **MuJoCo** | Track I winner: I1 core-physics C-count = 0 (all core rows A/B, R07=A) vs runner-up SOFA C-count = 2 (R08/R14=C). Wins on first lexicographic criterion I1 without needing tie-breaks. | `pip install` exact pins from `mujoco-core==4.2.0` official closure (21.12 MB total: `mujoco-core==4.2.0` 9.03 MB + `numpy` 12.58 MB -> exact pins in JSON). Custom forces via official `mjcb_passive` callback or external force + controlled stepping; plugin/API fit verified at runtime. |

## 2. Every external tool: hard-gate outcomes and explicit elimination / non-selection reasons

| Tool | Track | H1 | H2 | H3 | H4 | H5 | Status | Reason(s) |
|---|---|---|---|---|---|---|---|---|
| `Chrono` | Track I | PASS | **FAIL** | PASS | PASS | PASS | ELIMINATED_BY_HARD_GATES | **H2**: FAIL: PyPI pychrono 1.1.0 is an unrelated timing library; projectchrono is 0.0.0 placeholder; conda.anaconda.org HTTP 403 with no conda installed; official GitHub release v11.0.0-beta.3 has ZERO binary assets (E000509), forcing full C++ engine source build. |
| `Genesis` | Track I | PASS | PASS | PASS | PASS | **FAIL** | ELIMINATED_BY_HARD_GATES | **H5**: FAIL H5 (core custom physics / smooth friction / spin / integrator grades must be A, B or C, got D/E/U): R04=D, R12=D, R13=D, R14=D, R20=D. |
| `HOOMD` | Track II | **FAIL** | **FAIL** | **FAIL** | PASS | **FAIL** | ELIMINATED_BY_HARD_GATES | **H1**: FAIL: official install doc L505-508 provides conda binaries only for linux-64, osx-64, osx-arm64; Windows requires WSL2 (survey 4.10). **H2**: FAIL: PyPI hoomd and hoomd-blue both HTTP 404 (CORRECTION E000511); conda-forge package name 'hoomd' unreachable because conda.anaconda.org returned 403 and no conda is installed. **H3**: FAIL via local parallel gate matrix R24=E (no native Windows binary for this host). FAILED H3. **H5**: FAIL H5 (core custom physics / smooth friction / spin / integrator grades must be A, B or C, got D/E/U): R20=D. |
| `IsaacSim` | Track I | PASS | PASS | **FAIL** | **FAIL** | **FAIL** | ELIMINATED_BY_HARD_GATES | **H3**: FAIL: official Isaac Sim requirements (survey section 4.4 citing docs L548, L556, L560, L580) demand RTX-class GPU with RT cores and 32 GB RAM; host Intel Arc 130T has no CUDA and no RT cores. FAILED H3. Matrix R24=E (H3 requires != E and non-CUDA custom-model execution). **H4**: FAIL: full Isaac Sim platform package set is multi-GB, exceeding the 1 GB interface-download budget. **H5**: FAIL H5 (core custom physics / smooth friction / spin / integrator grades must be A, B or C, got D/E/U): R04=E, R06=E, R12=E, R13=E, R14=E, R20=E. |
| `JAX-MD` | Track III | PASS | PASS | PASS | PASS | PASS | SURVIVED_GATES_BUT_RANKED_BELOW_TRACK_WINNER | Survived H1–H5, but ranked below track winner **Quadrants**. Own rank tuple `[2, [0, 203.56, 71], [2, 4, 0]]` vs winner `[1, [0, 47.32, 16], [2, 7, 0]]` under frozen track lexicographic order. Still valuable for other routes/hosts (see Phase 7); not run locally in Phase 4. |
| `LAMMPS` | Track II | PASS | PASS | PASS | PASS | PASS | SELECTED | Track II winner and sole Track II survivor of H1-H5 (B on R04/R06/R07/R08/R12/R13/R14 via official Pair/Fix plugin interface, C on R20 custom loop). |
| `LIGGGHTS` | Track II | PASS | **FAIL** | PASS | PASS | **FAIL** | ELIMINATED_BY_HARD_GATES | **H2**: FAIL: LIGGGHTS-PUBLIC public source fork without verified official prebuilt Windows wheel/archive; full C++ fork source build needed; project README points to commercial successor Aspherix (survey 5.6). Upstream LAMMPS strictly dominates for Phase 4. **H5**: FAIL H5 (core custom physics / smooth friction / spin / integrator grades must be A, B or C, got D/E/U): R04=U, R06=U, R12=U, R13=U, R14=U, R20=U. |
| `MercuryDPM` | Track II | PASS | **FAIL** | PASS | PASS | **FAIL** | ELIMINATED_BY_HARD_GATES | **H2**: FAIL: authoritative GitLab path returned 404 and no authoritative official tagged release or repo mirror was verified; PyPI 'mercury' is unrelated (survey 5.7). Also fails H5 with U on R04/R13. **H5**: FAIL H5 (core custom physics / smooth friction / spin / integrator grades must be A, B or C, got D/E/U): R04=U, R06=U, R12=U, R13=U, R14=U, R20=U. |
| `MuJoCo` | Track I | PASS | PASS | PASS | PASS | PASS | SELECTED | Track I winner: I1 core-physics C-count = 0 (all core rows A/B, R07=A) vs runner-up SOFA C-count = 2 (R08/R14=C). Wins on first lexicographic criterion I1 without needing tie-breaks. |
| `Newton` | Track III | PASS | PASS | **FAIL** | PASS | **FAIL** | ELIMINATED_BY_HARD_GATES | **H3**: FAIL via matrix R24=E on local machine: Warp-based GPU solvers require CUDA; without CUDA it falls back to a MuJoCo CPU wrapper rather than its own high-performance solver path. FAILED H3. **H5**: FAIL H5 (core custom physics / smooth friction / spin / integrator grades must be A, B or C, got D/E/U): R04=D, R12=D, R13=D, R14=D, R20=D. |
| `PhysX` | Track I | PASS | PASS | PASS | PASS | **FAIL** | ELIMINATED_BY_HARD_GATES | **H5**: FAIL H5 (core custom physics / smooth friction / spin / integrator grades must be A, B or C, got D/E/U): R20=D. |
| `Quadrants` | Track III | PASS | PASS | PASS | PASS | PASS | SELECTED | Track III winner: T31 local R24=B ties with Taichi and beats JAX-MD (R24=C). T32 tuple (n_sdist, download_MB, n_dist) = (0, 47.32, 16) beats Taichi (0, 97.72, 8) on total official download MB (which frozen T32 checks before package count). |
| `SICONOS` | Track I | PASS | **FAIL** | PASS | PASS | **FAIL** | ELIMINATED_BY_HARD_GATES | **H2**: FAIL: no verified official native Windows prebuilt binary or PyPI wheel; source build with external LCP/QP solver dependencies. Eliminated independently by H5 on R13=E (native Coulomb friction LCP conflicts with smooth regularized friction). **H5**: FAIL H5 (core custom physics / smooth friction / spin / integrator grades must be A, B or C, got D/E/U): R12=D, R13=E. |
| `SOFA` | Track I | PASS | PASS | PASS | PASS | PASS | SURVIVED_GATES_BUT_RANKED_BELOW_TRACK_WINNER | Survived H1–H5, but ranked below track winner **MuJoCo**. Own rank tuple `[2, [1, 2], 219.43]` vs winner `[0, [2, 2], 21.12]` under frozen track lexicographic order. Still valuable for other routes/hosts (see Phase 7); not run locally in Phase 4. |
| `Taichi` | Track III | PASS | PASS | PASS | PASS | PASS | SURVIVED_GATES_BUT_RANKED_BELOW_TRACK_WINNER | Survived H1–H5, but ranked below track winner **Quadrants**. Own rank tuple `[1, [0, 97.72, 8], [2, 7, 0]]` vs winner `[1, [0, 47.32, 16], [2, 7, 0]]` under frozen track lexicographic order. Still valuable for other routes/hosts (see Phase 7); not run locally in Phase 4. |
| `Warp` | Track III | PASS | PASS | **FAIL** | PASS | PASS | ELIMINATED_BY_HARD_GATES | **H3**: FAIL via local parallel gate matrix R24=E: Warp GPU backend requires NVIDIA CUDA (absent on Intel Arc host), and official runtime.rst L48 documents local CPU backend execution as serial. Custom N<=4 kernel could run on CPU, but framework's documented local parallel capability on this machine is E. This gate judges local machine fit, not Warp on NVIDIA GPUs. FAILED H3. |
| `YADE` | Track II | **FAIL** | **FAIL** | **FAIL** | PASS | PASS | ELIMINATED_BY_HARD_GATES | **H1**: FAIL: official install targets Debian/Ubuntu Linux; Windows requires WSL2 (survey 4.9). **H2**: FAIL: Linux apt/distribution packages only; no official native Windows wheel or conda binary. **H3**: FAIL via local parallel gate matrix R24=E on this host. FAILED H3. |
| `hoomd-rs` | Track II | PASS | **FAIL** | PASS | PASS | PASS | ELIMINATED_BY_HARD_GATES | **H2**: FAIL: cargo/rustc NOT installed on host (local_toolchains.json); only source build of a Rust MD engine would be available, requiring a new toolchain install and full engine compilation (survey 5.4). |

## 3. Survivor rankings per track (all rank tuples explicit)

### Track_I_scene_multibody_host
1. `MuJoCo` — rank tuple `[0, [2, 2], 21.12]`
2. `SOFA` — rank tuple `[2, [1, 2], 219.43]`
- Alphabetical tie-break used: `False`

### Track_II_particle_DEM_MD_plugin
1. `LAMMPS` — rank tuple `[2, 0, 67.6]`
- Alphabetical tie-break used: `False`

### Track_III_programmable_kernel_MD
1. `Quadrants` — rank tuple `[1, [0, 47.32, 16], [2, 7, 0]]`
2. `Taichi` — rank tuple `[1, [0, 97.72, 8], [2, 7, 0]]`
3. `JAX-MD` — rank tuple `[2, [0, 203.56, 71], [2, 4, 0]]`
- Alphabetical tie-break used: `False`

## 4. Notes on close runner-ups (important trade-offs, not hidden by rules)

- **SOFA** (Track I runner-up) actually holds `R20=B` vs MuJoCo `R20=C` (so SOFA would have won criterion I2 if reached). Frozen criterion I1 (core custom-physics C-count on R04–R14, where SOFA has R08/R14 = `C` -> 2 C's vs MuJoCo 0 C's) was placed first and decided the track before I2 was consulted. We preserve this predeclared outcome without post-hoc reordering, and note in Phase 7 route analysis that SOFA remains a plausible alternative host if I1 priority were changed in a future independent protocol revision.
- **Taichi** (Track III runner-up) has fewer distributions (8 vs 16) than Quadrants, but frozen T32 compares `(n_sdist, total_download_mb, n_dist)` in that exact order: Quadrants 47.32 MB beats Taichi 97.72 MB on download MB before package count is consulted.
- **JAX-MD** survived all hard gates with official full closure `203.56 MB` / `71` distributions (0 sdist-only under greedy resolution). It placed third in Track III on T31 local parallel grade (`R24=C` vs Quadrants/Taichi `B`). Its official closure pulls `pymatgen`, `flax`, `optax`, `e3nn-jax` etc. for small pair tests. A hypothetical `--no-deps` minimal subset (jax, jaxlib, absl, jraph) was deliberately NOT used as the standard-install comparison basis, as frozen in T32.
- **PhysX** passed H1–H4 and was eliminated ONLY by H5 (`R20=D`, engine `simulate()` stepper not replaceable for custom midpoint/DG integrators).
- **Warp** and **Newton** failed H3 on local `R24=E` (no local CUDA GPU; Warp CPU documented serial, Newton CPU degrades to MuJoCo wrapper). This is strictly a statement about local testing on this Intel Arc host, not about CUDA GPU clusters.
- **SelfDev** was not an external candidate and is never used inside candidate step loops, as ground truth, or to supply trajectories/neighbor lists/contact modes (Phase 5 fairness rules).
