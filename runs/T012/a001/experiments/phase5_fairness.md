# T012 Phase 5 Fairness Protocol (Frozen Pre-Test)

This protocol binds all Phase 4 mini-runs and all downstream comparisons and grades. It implements prompt section V item by item.

## 1. Identical equations, parameters, units, initial states, inputs, durations and observation times

- Every candidate receives the **exact same JSON case definitions** from `prereg_config.json` (`cases`, `exp2_static_snapshots`, `exp7_wall_snapshots`).
- Physical constants (`h=0.025`, `rho=8`, `lambda=0.12`, `K=2e4`, `Gamma=0.25`, `delta=0.20`, `mu=0.65`, `epsilon=0.005`) are hard-locked in one shared candidate input loader and checked against `prereg_config.json` before every run; a run that mutates constants is rejected.
- Units: manuscript dimensionless coordinates directly. For LAMMPS we use `units lj` (`mvv2e = 1`, `force` factor = 1) with `pair_style zero` (for external force injection) or `pair_style python` and explicit numeric per-type mass `m = 5.235987755982989e-4`, verified at preflight by a 1-body unit force test (`dv = F0/m*dt` to `1e-12` relative). No `units real`/`metal` conversion factors are applied.
- Initial states, material arrays `c` and `gamma` come from frozen JSONs (T010/T011 files read only for frozen initial conditions and signals, SHA-256 recorded). Observation times are exact multiples of `k0` (`t_obs` lists in JSON); no interpolation between solver steps is used for S1/ADAPT (integrators split/land exactly on `t_obs`); for S2 native `mj_step` fixed `timestep = k` lands on `t_obs` because every `t_obs` is an integer multiple of `k` (`k0` and `k0/2` both divide all `t_obs` in our case table — asserted programmatically in harness before starting S2; if an S2 case `t_obs` were not divisible by `k`, `mj_step` count would be exact integer multiple only when divisible).
- Input drive `u(t)` evaluated at stage time `t` using the exact same piecewise-linear function `u_at(t, u_spec)`; kinks are never smoothed.

## 2. Different solution methods allowed ONLY with explicit separate recording

- Every result row contains: `candidate`, `solver_method` (exact free-text + enum tag: `S1_EXT_RK4_HOST_PLUGIN`, `S2_NATIVE_MJ_RK4`, `S2_LAMMPS_NVE_CUSTOM_FIX`, `S2_QUAD_VERLET_KERNEL`, `ADAPT_RK4_STEP_DOUBLING_PLUGIN`, `TYPE2_NATIVE_DEFAULT_CONTACT`), `host_integrator`, `custom_integrator`, `timestep_k`, `integrator_order_note`.
- S1, ADAPT and S2 results are NEVER merged into one column or averaged. S1 tests plugin vector-field fidelity on identical discrete steps; ADAPT tests plugin under adaptive explicit RK4 against continuous reference; S2 tests native host stepping loop behavior with custom forces.
- Exactness of fixed-grid S1 comparison: candidate S1 and clean-room `clean_rk4` reference use the SAME classical RK4 stage coefficients and step endpoints so discretization bias cancels identically; only force implementation differs.

## 3. Strict separation of Type-1 and Type-2 comparisons

- **Type-1 (same physical model / same equations, different implementation):** Check A, S1, ADAPT and S2-with-D-law-plugin are ALL Type-1 comparisons. They judge whether a tool CAN implement and integrate the paper's exact D-law.
- **Type-2 (different approximate physical model):** default built-in contacts (MuJoCo Hertz/impedance solver contacts, LAMMPS standard Hertzian/LJ pair styles) vs paper D-law. Run at most one small clearly flagged exploratory demonstration per host (wall cap 30 s) tagged `TYPE2_EXPLORATORY_DOES_NOT_VERIFY_PAPER_PHYSICS`. Type-2 never contributes a PASS to any R-requirement.

## 4. Absolute ban on embedding self-developed solver or sharing trajectories/contact modes/neighbor lists

- Forbidden imports inside any candidate run: `physicsN.py`, `engineN.py`, `atomlab` solver modules, any self-developed integrator from `runs/T010`/`T011`. Candidate code must not read `runs/` output trajectory CSVs from T010/T011.
- Only static parameter files `runs/T010/a014/params/params4p.json` (initial `x,v,w,z,c,gamma,u_spec`) and `runs/T011/a008/params/a008_params.json` (`X0`, `comps['4S']`, `signals['neg_const']`) are read by the case-prep script BEFORE candidate runs, with SHA-256 recorded; the candidate run itself receives only its self-contained case JSON.
- Neighbor pairs in candidate O(N^2) small-N loops are computed by the candidate itself from its current positions (or by the host's own native neighbor list inside LAMMPS). Clean reference neighbor pairs/positions are never passed to a candidate.

## 5. Self-developed program is NOT an absolute ground truth

- Ground-truth hierarchy used in this review: (a) **closed-form analytic solution** (Exp 1 `z(t)`, `t_sat`); (b) **mathematical invariants and exact identities** (Newton's 3rd law, angular momentum balance of internal forces, L593 power balance); (c) **clean-room continuous ODE reference** implemented independently from manuscript LaTeX lines L526–L595 (`ref_d_law_pure.py`, pure stdlib DOPRI5 `rtol=1e-11`, event-split, verified against analytic solution to `<2e-12` on E1a and `<2e-9` on E1b and against `k0/128` fixed RK4 to `~1e-7`); (d) literature/source specifications.
- We do **not** call `physicsN.py` or `engineN.py` to judge candidates, and we do not assume the self-developed solver's trajectories are the truth. Discrepancies between self-developed solver behavior (e.g. T011 numerical behavior) and continuous D-law reference are treated as findings to investigate, not proof against candidates.

## 6. L1156 / R21 two-integrator requirement is audited separately and never faked

- Manuscript L1155–L1156 (`R21`, Scope P) requires **two independent dynamics integrators**: one **coupled implicit midpoint** solver and one **independent discrete energy gradient** solver, sharing only serialized initial matter and scene.
- Pre-test source audit fact: existing `physicsN.py` is a single mixed midpoint-DG solver with O(N^2) pairs and 7N finite-difference Newton — **it is NOT two independent integrators**.
- Running one integrator with two time steps (`k0` and `k0/2`) is explicitly **NOT** R21 and is never presented as R21 verification.
- Phase 4 candidate mini-runs use fixed RK4 (S1), explicit RK4 step-doubling (ADAPT) and host native/custom explicit steppers (S2) to verify **physics equation implementability** (R03–R19, R25, R27 components). These mini-runs **do NOT implement the paper's implicit midpoint solver and therefore do NOT by themselves earn R20/R21 formal A grade**.
- Formal matrix `R20` and `R21` grades are updated in the matrix based on **documented interface capacity + code/source evidence + what was actually tested**, with `run_verified` tracked on a separate independent axis. A candidate can earn high `run_verified` for force-law physics tests while `R21` matrix grade reflects that the two specific integrators (coupled implicit midpoint + independent discrete energy gradient, with scaled residual `<1e-8` and 16 extra bisections) were NOT implemented in the mini-runs (labeled `NOT TESTED` for the exact L1156 pair where not built).
- If any candidate is evaluated on implicit-midpoint feasibility, its feasibility must be assessed on real Newton capability (host Newton solvers: MuJoCo Newton is for constraint solver, not general user ODE — candidate's own Newton loop calling host linear algebra is still candidate code; LAMMPS `fix nve` has no coupled implicit midpoint for custom `z` states; programmable kernels Taichi/Quadrants/JAX-MD allow writing a Newton loop in-kernel). This distinction is analyzed in Phase 6/7 route cost.

## 7. Default Hertz / LJ contact is NOT equivalent to paper D-law

- Paper D-law has: compression `A(q)` with `q = d/(r_i+r_j)` and `z`-dependent radii, quartic cohesive well `B(q)` extending to `1.2`, fixed `m` and fixed `I` independent of radius, smooth `eps`-regularized pressure-weighted friction gated strictly by `q<1` (zero friction outside overlap), hard normal dashpot switch at `q=1`, torque from `(c-x_i) x f^d` only, and coupled scalar internal state `z_i` evolving by `(p_i - dU/dz_i)/(v_h eta_i)`.
- Native Hertz contacts in MuJoCo or LAMMPS granular pair styles use `d/(R1+R2)` with fixed contact radii, Hertz `d^(5/2)` stiffness, native viscoelastic dissipation and Coulomb tangential history springs — **fundamentally different physical law**. All native defaults are disabled (`contype=conaffinity=0` in MuJoCo; `pair_style zero` + custom force hook / `pair python` in LAMMPS) before custom D-law forces are added.

## 8. Thresholds, budgets and stopping rules are frozen and immutable after seeing results

- `prereg_config.json` (SHA-256 `7b88263334a18bddaa46e32a5225dd2ea6b093528caab92351d5324ecc22f155`) is hashed into the ledger via `PROPOSAL` **before** Philip authorizes installation and before any candidate runs.
- After freeze, **no acceptance threshold, wall cap (except documented hardware safety stop before start), case initial condition, reference trajectory or tolerance formula may be relaxed or altered in response to candidate results.** Any bug found in the *test harness* (not candidate plugin) after freezing must be logged with `FAIL` + `CORRECTION`, demonstrated with minimal evidence, and if thresholds/cases are touched, prior candidate results are invalidated and re-run under a newly versioned `prereg_config_v3` with all versions preserved — never silently overwritten.
- Partial failures and crashes are retained with full raw `stdout`/`stderr`, exit codes, heartbeat JSONL and core-fault flags. Unrun experiments are explicitly `NOT TESTED`.

## 9. Hardware contention fairness (T011 running concurrently)

- T011 experiments are running concurrently on the same Intel Core Ultra 5 225H (14C/14T, 31.5 GiB RAM). To avoid perturbing T011 or creating artificial candidate comparisons: candidate child processes run **serially (max 1 concurrent child)**.
- Formal uncontrolled cross-engine speed ranking is **prohibited** under this load. Timing measurements are recorded with OS load snapshots and labeled **observational under concurrent T011 load**. Correctness and convergence verdicts do not depend on relative wall-clock speed. Formal clean-machine benchmarking is listed under remaining evidence needed for Phase 6 scale claims.
