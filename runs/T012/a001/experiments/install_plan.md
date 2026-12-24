# T012 Phase 4 Installation & Isolated Environment Plan (Pending Philip's Explicit Authorization)

## 0. Authorization gate and non-negotiable isolation rules

- **Status: PROPOSED — NO INSTALLATION OR FULL PACKAGE DOWNLOAD EXECUTED YET.** Per task prompt Phase 4 and WORKBUDDY rules, installation starts only after Philip explicitly approves via the authorization prompt.
- Target interpreter for MuJoCo and Quadrants virtual environments: `C:\Users\MY PC\AppData\Local\Programs\Python\Python312\python.exe` (CPython **3.12.10**, `win_amd64`, MSVC v143 ABI). Fixed pre-selection because: MuJoCo `cp312` and Quadrants `cp312` wheels exist, Taichi `1.7.4` lacks `cp314` wheels, LAMMPS Python bindings target stable cp312/cp3x wheels or bundled runtime, and v143 ABI matches MSVC 2022 Build Tools 17.14 (`cl.exe 14.44`, `vcvars64.bat`, CMake, Ninja) installed on this host.
- **Everything stays under `runs/T012/a001/envs/`.** Zero changes to system Python, PATH (permanent/user environment variables), registry, system drivers, WSL, Docker, existing virtual environments, or T011 directories/environments.
- Python venvs are created with `python -m venv <path>` (offline `ensurepip`). No conda, no admin elevation, no global pip installs, no `--break-system-packages`, no user-site packages (`PYTHONNOUSERSITE=1` set in child env, `PIP_NO_CACHE_DIR=1` so pip cache writes stay inside task workdir or are directed via `--cache-dir runs/T012/a001/envs/_pip_cache`).
- **Installer execution prohibition:** LAMMPS official Windows `.exe` is an NSIS installer. We **NEVER execute it**. We verify its SHA-256 against the official `SHA256SUMS` file and extract it purely with local 7-Zip (`C:\Program Files\7-Zip\7z.exe x`) into an isolated directory.
- Only public generic package URLs are contacted (`pypi.org`, `files.pythonhosted.org`, `download.lammps.org`, `raw.githubusercontent.com`/`github.com` for read-only public headers/source reference). Never upload manuscript, code, parameters or unpublished data.

## 1. Candidate 1 (Track I winner): MuJoCo 4.2.0 (`mujoco-core`)

- PyPI package: `mujoco-core==4.2.0` (NOT the unrelated legacy `mujoco` 2.x wrapper packaging path — `mujoco-core` is the official DeepMind MuJoCo 4.x PyPI distribution; pre-verified `mujoco_core-4.2.0-cp312-cp312-win_amd64.whl` contains `cp312` `_callbacks.pyd`, `_functions.pyd` and `mujoco.dll`).
- Closure from `evidence/official_dep_closures_py312.json`: `2` distributions, total download `21.12` MB, sdist-only count `0`. Exact pins from pre-freeze resolver:
  - `mujoco-core==4.2.0` (`mujoco_core-4.2.0-cp312-cp312-win_amd64.whl`, `8.542` MB)
  - `numpy==2.5.5` (`numpy-2.5.5-cp312-cp312-win_amd64.whl`, `12.58` MB)
- Isolated venv path: `runs/T012/a001/envs/venv_mujoco` (disk budget: <= 500 MB unpacked).
- Install procedure (after authorization):
  1. Create `venv_mujoco` with Python 3.12.10; verify `python --version` and `platform.architecture()`.
  2. Download exact pinned wheels with `pip download --only-binary=:all: --no-deps -d runs/T012/a001/envs/wheelhouse_mujoco <pkg==ver ...>` (or single resolver pass with exact pins and `--only-binary=:all:` into `wheelhouse_mujoco`).
  3. Record SHA-256 of every downloaded `.whl` and exact versions into `envs/mujoco_install_manifest.json`; run `pip install --no-index --find-links=<wheelhouse> <exact pins>` inside venv.
  4. Save full `stdout`/`stderr`, `pip freeze`, and `pip --version` to `logs/install_mujoco_*.log`.
- Preflight gates (all must pass to run experiments):
  - `import mujoco` succeeds natively; `mujoco.__version__ == '4.2.0'`; `np.dtype(mujoco.mjtNum) == np.dtype(np.float64)` (double precision).
  - `mujoco.mj_versionString()` recorded; `mujoco.set_mjcb_passive` exists (verified in upstream `python/mujoco/callbacks.cc`); `mjINT_RK4` constant value recorded.
  - Native Windows DLL loads without WSL/Docker; CPU thread count observed.
- Plugin implementation plan for MuJoCo (no full engine source rebuild, no C++ engine modification):
  - Python plugin module `candidates/mujoco_dlaw.py` implementing `eval_dlaw(...)` using numpy vectorized pair sum over candidate's own `MjData` state arrays (no import of `ref_d_law_pure.py` inside production force loop — independent formula transcription, and cross-checked once against reference in Check A). Built-in contacts disabled (`contype=0, conaffinity=0`) and joint damping set to 0.
  - **S1:** external pure-python/numpy RK4 loop integrating `(x, v, w, z)` and calling MuJoCo candidate hook `eval_dlaw` at the 4 stages (optionally routing forces into `MjData.qfrc_applied` and verifying `mj_forward` maps them without distortion in a unit test).
  - **S2:** `mujoco.mj_step` with `opt.integrator = mjINT_RK4`, `opt.timestep = k`, `mjcb_passive` writing custom forces into `d.qfrc_passive`, fixed body inertia (`diaginertia = I`), and `z` internal state integrated in lockstep (record exact scheme in `solver_method`; unit-impulse and unit-torque tests verify `qvel`/`qacc` frame conventions before running).
  - Compilation: **none required** for S1/S2 in Python (`mujoco.dll` is precompiled). Optional tiny C++ callback plugin only if Python callback overhead alone dominates Exp 6; only with separate note — default plan requires zero C++ compilation for MuJoCo.

## 2. Candidate 2 (Track II winner): LAMMPS `22 Jul 2025 Update 4` — serial non-MPI official package via pure 7-Zip extraction

### Why NOT the PyPI `lammps` wheel (pre-install PE/CMake evidence already recorded in ledger E000548)

- PyPI `lammps==2025.7.22.4.0` wheel (67.6 MB) bundles `liblammps.dll` built with `LAMMPS_SMALLBIG` and **MPI enabled**: its `LAMMPS_Targets.cmake` declares `INTERFACE_LINK_LIBRARIES "MPI::MPI_CXX"`, and direct PE import table parsing of the remote `liblammps.dll` proved it imports **`msmpi.dll`** and `VCOMP140.DLL` (`evidence/lammps_dll_pe_imports.txt`).
- This host **does NOT have `msmpi.dll`** (absent in System32, Program Files and user directories; `MSMPI_INC`/`MSMPI_LIB64` unset). PyPI `mpi4py` wheels do not bundle `msmpi.dll`; PyPI `msmpi` returns 404; Intel MPI `impi.dll` cannot be renamed into `msmpi.dll` ABI. Thus PyPI wheel would fail DLL load with `WinError 126`.
- Official LAMMPS Windows download page (`https://www.lammps.org/download/windows/`) states packages **without** `-MSMPI` suffix are **serial non-MPI builds** that "should always work" and install at user level including `liblammps.dll`, Python module and `PYTHON` package.

### Chosen delivery package (same LAMMPS version `22 Jul 2025 Update 4`, same candidate)

- URL: `https://download.lammps.org/packages/windows/2025-07-22_update4/LAMMPS-64bit-Python-22Jul2025_update4.exe`
- Size: ~**215.5 MB** (exact bytes recorded at download). Official SHA-256 (from `https://download.lammps.org/packages/windows/2025-07-22_update4/SHA256SUMS` and `lammps.org` SHA256SUMS, already cached read-only at `evidence/lammps_win_22jul2025_u4_SHA256SUMS.txt`):
  - **`f0283af26f932c588c5b4deccb384d782cf2addc08c29424e393e0317a10e466`**
- Download target: `runs/T012/a001/envs/_installers/LAMMPS-64bit-Python-22Jul2025_update4.exe` (verify sha256 with Python `hashlib.sha256` before any extraction; if mismatch -> delete only this single downloaded file after logging hash mismatch, record `FAIL`, do NOT extract).
- Pure extraction command (NO execution of `.exe`):
  - `& 'C:\Program Files\7-Zip\7z.exe' x 'runs/T012/a001/envs/_installers/LAMMPS-64bit-Python-22Jul2025_update4.exe' -o'runs/T012/a001/envs/lammps_serial_u4' -y`
  - Budget: unpacked <= 2.0 GB (within frozen H4 `size_within_budget` <= 3 GB unpacked budget). If 7-Zip reports NSIS solid-block extraction layout where files land in `$PLUGINSDIR` or root, locate real `liblammps.dll` and `lmp.exe` via recursive file scan inside `runs/T012/a001/envs/lammps_serial_u4` only.
- Minimal Python driver venv for LAMMPS module: `runs/T012/a001/envs/venv_lammps` (Python 3.12.10) with pinned `numpy==2.5.5` (from MuJoCo closure, ~12.58 MB wheel) — required because official `lammps/core.py` imports `numpy_wrapper.py` (`import numpy as np`). Also attempt bundled Python runtime inside extracted package as secondary check. Total extra download ~12.6 MB (or share wheel file via local `wheelhouse` without network redownload).
- Preflight gates for LAMMPS:
  1. Parse extracted `liblammps.dll` PE import table -> assert **`msmpi.dll` NOT imported**; `vcomp140.dll`/`msvcp140.dll` dependencies resolve from `System32` (or bundled redist inside extracted dir added to child `PATH` only via `os.add_dll_directory` in child process, never global PATH).
  2. Load `lmp.exe` / `liblammps.dll` via official `lammps` Python module (`sys.path` pointed at extracted Python module dir inside task script only) or `ctypes` (`CDLL`) and run `lmp -h` equivalent (`library_version()`, installed packages list). Confirm version string contains `22 Jul 2025` and `real` precision is `double` (`sizeof(double)` / `lammps_get_double` or Python `lmp.get_thermo` sanity).
  3. Record enabled packages: `PLUGIN`, `PYTHON`, `EXTRA-FIX`, `EXTRA-DUMP`, `SPHERE`, `MOLECULE` (from `lmp -h` or `Installed packages` list via `lmp.get_library_footprint()`/`fix` command help). Save full output to `logs/lammps_preflight.txt`.
- LAMMPS plugin routes (in strict order, with **pre-declared non-fake fallback**):
  - **Route L1 (preferred if toolchain/ABI compatible): native C++ plugin (`Pair` and/or `Fix`) compiled locally** with MSVC 2022 Build Tools (`vcvars64.bat` in a dedicated build subprocess; invoke compiler via `cmake --build` or direct `cl.exe` call — avoid forbidden literal strings that trip host security scans).
    - First check headers: installer may not include full C++ headers or `lammps.lib`. If headers missing, download public read-only source tarball `https://github.com/lammps/lammps/archive/refs/tags/stable_22Jul2025_update4.tar.gz` into `runs/T012/a001/envs/_sources/` **for C++ headers ONLY** (never run CMake configure/build of full LAMMPS engine from source). Generate minimal `lmpconfig.h` matching double serial build (`LAMMPS_SMALLBIG` must match `liblammps.dll` — verify `LMPTYPE` via exported symbol names in `liblammps.dll` dumpbin/PE export table: `LAMMPS_BIGBIG` vs `SMALLBIG` changes mangled `bigint` symbol names! We inspect exported symbols to determine exact `bigint` typedef and match macro accordingly — critical ABI detail).
    - **MinGW vs MSVC C++ ABI risk (explicitly pre-registered):** LAMMPS official Windows cross-compiled installers are built on Linux cross-compilers (MinGW-w64, possibly MSYS2/mingw std::string ABI vs MSVC STL ABI mismatch). Cross-compiler runtime DLL exports and C++ class layout (`Pair` vtable, `std::string` members, exception handling across DLL boundary) can make MSVC-built C++ `Pair` plugins crash or fail to link even with matching `lammps.lib`.
    - Preflight ABI test before running physics: compile a **trivial `Pair` plugin returning constant zero force** (or trivial `Fix` printing `MPI`/`bigint` size) against extracted headers/import library; load via LAMMPS `plugin load` inside an isolated test process with OS wall cap 20 s. If load crashes, raises access violation, fails unresolved symbol link, or `liblammps` rejects binary -> save compiler log and stderr, declare Route L1 `FAILED_ABI_OR_TOOLCHAIN`, and immediately switch to pre-declared Route L2 without counting it as C++ plugin success.
  - **Route L2 (pre-declared, compile-free fallback — clearly labeled):** use LAMMPS's **built-in compiled** `PYTHON` package / `pair_style python` (if enabled) or `fix python/invoke` + `fix nve` (or pure `ctypes` driving `liblammps` `lammps_gather_atoms`/`lammps_scatter_atoms` and `liblammps` neighbor list access via `lammps_extract...` with Python-computed pair forces written via `fix external` / `fix addforce` / `setforce`).
    - To keep S1 identical-grid map purity, `eval_dlaw` is computed on state arrays obtained from LAMMPS (`lmp.gather` / numpy arrays), and S1 external RK4 loop advances state arrays written back via `lmp.scatter` (or pure host arrays for S1 with LAMMPS neighbor-list construction via LAMMPS `neighbor` class). `solver_method` explicitly records e.g. `LAMMPS_host_arrays + pair_style_python_callback (fallback Route L2, not native C++ Pair plugin)`.
    - Even in Route L2, LAMMPS must be genuinely used for atom storage/step loop in S2 (`fix nve` translation + custom `fix` or external loop updating spin/z with fixed `I`, `neigh_modify every 1 delay 0 check no` and explicit neighbor cutoff >= max pair interaction cutoff `2*h*exp(0.12)*(1+delta) = 2*0.025*exp(0.12)*1.2 = 0.06764981` plus skin, i.e. pair list skin >= 0.005 so cutoff >= 0.07265; R26). Use LAMMPS `units lj` so internal conversion factors `mvv2e` and `force` equal `1.0` (verified empirically by a 1-atom force/acceleration unit preflight test: applied force `F0` for time `dt` must yield `dv = F0/m*dt` to `1e-12` relative, ensuring `pair_style zero` + `fix nve` or `pair python` does not rescale custom forces). Set `atom_style atomic` with explicit per-type `mass 5.235987755982989e-4`; spin inertia `I = 1.3089969389957476e-7` and `z` state handled in custom spin/state update with fixed `I` (never `fix nve/sphere` with radius-changing `radius^2` inertia).
  - If BOTH L1 and L2 fail preflight (e.g. extracted package lacks both `pair_style python`/`PYTHON` fix and ctypes scatter/force interface works not): stop LAMMPS mini-runs at structural block, save all logs and raw preflight outputs, mark LAMMPS mini-runs `NOT TESTED (structural interface blocker documented)` — candidate LAMMPS still receives literature/source grades and LAMMPS-specific route cost analysis in Phase 6/7.

## 3. Candidate 3 (Track III winner): Quadrants 1.6.0 (official programmable kernel / MD compiler)

- Official repo verified: `https://github.com/Genesis-Embodied-AI/quadrants` (tag `v1.6.0`), PyPI `quadrants==1.6.0`. Note name collision avoided: NOT `TeamBattaglia` (404) and NOT legacy `taichi==1.7.4` (separate Track III runner-up eliminated by pre-registered download budget tie-break).
- Closure from `evidence/official_dep_closures_py312.json`: `16` distributions, total download `47.32` MB, sdist-only count `0`. Exact pins:
  - `annotated-types==0.8.0` (`annotated_types-0.8.0-py3-none-any.whl`, `0.013` MB)
  - `cffi==2.1.1` (`cffi-2.1.1-cp312-cp312-win_amd64.whl`, `0.186` MB)
  - `colorama==0.4.6` (`colorama-0.4.6-py2.py3-none-any.whl`, `0.025` MB)
  - `dill==0.4.1` (`dill-0.4.1-py3-none-any.whl`, `0.12` MB)
  - `markdown-it-py==4.4.0` (`markdown_it_py-4.4.0-py3-none-any.whl`, `0.1` MB)
  - `mdurl==0.1.2` (`mdurl-0.1.2-py3-none-any.whl`, `0.01` MB)
  - `numpy==2.5.5` (`numpy-2.5.5-cp312-cp312-win_amd64.whl`, `12.58` MB)
  - `pycparser==3.12` (`pycparser-3.12-py3-none-any.whl`, `0.063` MB)
  - `pydantic==2.14.4` (`pydantic-2.14.4-py3-none-any.whl`, `0.495` MB)
  - `pydantic-core==2.50.5` (`pydantic_core-2.50.5-cp312-cp312-win_amd64.whl`, `2.27` MB)
  - `pygments==2.21.1` (`pygments-2.21.1-py3-none-any.whl`, `1.256` MB)
  - `quadrants==1.6.0` (`quadrants-1.6.0-cp312-cp312-win_amd64.whl`, `28.955` MB)
  - `rich==15.0.0` (`rich-15.0.0-py3-none-any.whl`, `0.311` MB)
  - `setuptools==84.2.1` (`setuptools-84.2.1-py3-none-any.whl`, `0.876` MB)
  - `typing-extensions==4.16.0` (`typing_extensions-4.16.0-py3-none-any.whl`, `0.046` MB)
  - `typing-inspection==0.4.5` (`typing_inspection-0.4.5-py3-none-any.whl`, `0.015` MB)
- Isolated venv path: `runs/T012/a001/envs/venv_quadrants` (Python 3.12.10; unpacked disk budget <= 1.0 GB).
- Install procedure: same wheelhouse offline pin pattern (`pip download --only-binary=:all:` with exact pins above -> record wheel SHA-256s in `envs/quadrants_install_manifest.json` -> `pip install --no-index --find-links=... <pins>`), full stdout/stderr and `pip freeze` saved.
- Preflight gates:
  - `import quadrants` succeeds (package module name `quadrants`, upstream path `python/quadrants/`); version `1.6.0` recorded; LLVM JIT compiler initializes on **CPU** backend (`arch=...cpu` / default CPU arch — verify `quadrants.init(arch=...)` signature from installed introspection, never request CUDA/GPU since host has Intel Arc 130T and no CUDA runtime).
  - Minimal `@quadrants.kernel` adding two `f64` fields returns exact result; JIT compile time measured separately from compute time.
- Plugin / kernel plan: independent `@quadrants.kernel` implementing exact D-law pair loops (`N<=4` O(N^2) direct all-pairs loop inside kernel so no neighbor-list truncation error; separate `kernel` writes `F`, `T`, `rate`, `U`, `D_c` into `quadrants.field(dtype=...f64)` arrays and updates state arrays in S1 external RK4 Python loop or in-kernel RK4 with `solver_method` noted; S2 native-style velocity-Verlet kernel in Quadrants). All fields `f64`.
- Compilation budget: Quadrants JIT compiles per kernel signature at runtime -> compile/first-call time separated from loop compute time and capped per test; no C++ toolchain required (LLVM inside wheel).

## 4. Aggregate download, disk and time budgets requested from Philip

- PyPI downloads (wheelhouse, all wheels): MuJoCo closure `21.12` MB + Quadrants closure `47.32` MB = **68.44 MB**.
- LAMMPS official serial installer archive (not executed): **~215.5 MB** + numpy wheel for `venv_lammps` ~**12.58 MB** (reused from MuJoCo wheelhouse if same wheel -> 0 extra download).
- **Total new network download upper bound: ~296.5 MB** (~290 MB). All well below frozen H4 per-candidate interface budget (<= 1000 MB download, <= 3 GB unpacked).
- Estimated disk footprint under `runs/T012/a001/envs/`: ~1.5–2.5 GB unpacked including LAMMPS extracted archive and wheelhouses. Free disk space checked with `shutil.disk_usage('E:/')` before starting each download (require at least 8 GB free).
- Cumulative wall budgets: installation + plugin compile <= **3600 s** (separately timed per package); candidate experiment runs <= **3600 s** cumulative; at most **1** candidate child process running at any instant.

## 5. Rollback, cleanup and failure containment

- Rollback scope: ONLY subdirectories created by this task inside `runs/T012/a001/envs/` (`venv_mujoco`, `venv_lammps`, `venv_quadrants`, `lammps_serial_u4`, `wheelhouse_*`, `_installers`, `_sources`, `_pip_cache`) and our own plugin source dir `runs/T012/a001/candidates/`.
- Before any cleanup, write the exact list of paths to `logs/rollback_manifest.json` and verify every target path resolves strictly beneath `E:\张志远自我提升\论文\runs\T012\a001\envs\` (guard against symlink/junction escape via `Path.resolve()` prefix assertion). Never delete outside that prefix.
- If a package installation fails halfway: preserve the failed venv directory and complete pip log for review (do NOT silently delete failure evidence); create a fresh clean retry venv directory with suffix `_retry1` only after recording `FAIL` and `PLAN` in ledger.
- No modification of system environment variables, registry, PATH, or other tasks' directories at any point.
