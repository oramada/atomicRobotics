# T003 pre-registration (written before any T003 trajectory run)

Task T003, actor WB, attempt `runs/T003/a001`.
Purpose: reproduce T002 Stage 2 scenario A; extend the fixed-step conservative release to T=2.0 at five fixed total step counts; audit turning-point energy and step-wise energy changes offline.
No physics model, parameters, solver or criteria are changed. No event restart, no production solver, no dynamic z, no multi-point system, no training, no T004.

## Inputs, environment and commands

- Read-only inputs and hashes:
  - manuscript `protocol/Atomic_Robot_Mechanism_Discovery.tex` sha256 `7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14`;
  - `protocol.json` sha256 `8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf`;
  - `atomlab/substrates.py` sha256 `ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b`;
  - T002/a003 pre-registration sha256 `6b4c03cf580c03bb739d4ccdbabda3ff5fe92adfa26cbb046658ff3923e2fa56`, params sha256 `69ac133d44df2e57f0c7e8f6f974e4e01afb6fe5630d281decb8808a11b9d9c7`;
  - T002/a003 manifest sha256 `e68cfb1ef21a5754e7cc703de365d05de1bce2d5ca82575009be5edc61ebedad`.
- Locked read-only interpreter: `runs/T002/a003/.venv/Scripts/python.exe` (Python 3.13.14, NumPy 2.3.5, SciPy 1.17.0). Verified in `data/input_verification.json`; no package installed or changed.
- Physics from `protocol.json`: h=0.025, rho=8.0, K=20000.0, Gamma=0.25, delta=0.2, lambda=0.12, mu=0.65, epsilon=0.005. Two equal masses m=rho*4*pi*h^3/3; s=2h=0.05.
- Model exactly T002 Stage 2 scenario A: 1D along x, q0=1.1, b=(1,1), d0=1.1*s, x_i=(-d0/2,0,0), x_j=(+d0/2,0,0), v=0, frozen z=0, no spin/drive/damping/external force/contact kernel. Forces from real `atomlab.substrates.conservative("dilation", dx, z, b, p)` and the swapped-label call; U from the same returned energy.
- Velocity Verlet exactly as T002: v_half=v+0.5*dt*F/m; x_new=x+dt*v_half; F_new from author calls; v_new=v_half+0.5*dt*F_new/m. No clipping, rescaling, COM fixing, energy correction or parameter change.
- Commands (from `runs/T003/a001`):
  - `../../T002/a003/.venv/Scripts/python.exe -B src/reproduce_stage1.py`
  - `../../T002/a003/.venv/Scripts/python.exe -B src/long_window.py`
  - `../../T002/a003/.venv/Scripts/python.exe -B src/energy_accounting.py`
  - `../../T002/a003/.venv/Scripts/python.exe -B src/summarize_t003.py`
- Outputs under `runs/T003/a001` only, plain decimal float literals parseable by `float()` (no `np.float64(...)` wrapper in new CSV).

## Stop conditions (all runs)

Stop a trajectory at the first step with any non-finite position/velocity/force/energy, d<1.4h=0.035, q>1.2, or loss of particle order (x_j_x <= x_i_x). Preserve the first occurrence with preceding rows, stop investigation of that trajectory, record FAIL/UNKNOWN, and do not continue to later stages if Stage 1 fails. Do not change parameters or thresholds to evade a stop.

## Stage 1: reproduce T002 A at T=0.2

- New trajectories for dt=0.2/640, 0.2/1280, 0.2/2560 (k, k2, k4), N=640, 1280, 2560, every step saved.
- Strictly parse old `runs/T002/a003/data/release_A_k*.csv`: accepted numeric forms are plain decimal float literals or `np.float64(<plain decimal>)`; anything else is a parse failure (no eval). Compare row counts, step sequences, crossing directions/counts, and all numeric columns (t, dt, xi/xj/vi/vj/Fi/Fj components, d, q, KE, PE, PE_swapped, E, E_minus_E0, P, COM) at every corresponding step as absolute difference <=1e-12.
- Crossing check: downward (q_{n-1}>=1 and q_n<1) and upward (q_{n-1}<1 and q_n>=1) counts and first downward bracket/step equal T002.
- Old-definition turning points (copied exactly from T002 `summarize_t002.py`): local qmin if q[i]<=q[i-1] and q[i]<=q[i+1] and q[i]<0.999; local qmax if q[i]>=q[i-1] and q[i]>=q[i+1] and q[i]>1.0, i=1..N-1. Re-extract for k/k2/k4; compare with T002 derived turning list by (kind, index, t, q, E_minus_E0) within 1e-12. For k2, separately check first seven qmin and first seven qmax E_minus_E0 are rising each step, using dead zone 1e-12 (rising if diff>1e-12, flat if abs(diff)<=1e-12, falling if diff<-1e-12).
- Compare old CSV and new CSV values; report per-field worst absolute difference and first differing point. Gate: all differences <=1e-12; counts/steps/crossings identical; k2 first-seven pattern reproduced. Any failure: save minimal reproduction, ledger BLOCKED, do not lower gates, do not run Stage 2. This is a repeatability check using the same equations, not independent physics validation.

## Stage 2: T=2.0 at five fixed total step counts

- Runs only if Stage 1 passes. Same initial state and rules. Five fixed N: 6400, 12640, 12800, 12960, 25600, dt=2.0/N. 12800 equals original k2; 12640 and 12960 are neighbors fixed in advance, not chosen from results. Save every step.
- E0 is initial author potential at t=0; |E0|>0 for A. Report dE=E-E0 and dE/|E0| everywhere.
- For cumulative windows ending T=0.2, 1.0, 2.0 (step index round(N*T/2), exact check |t-T|<=1e-15): report dE at endpoint, dE/|E0| at endpoint, max |dE| and its time, max positive dE and its time, max negative dE and its time, max |P-P0|, max |COM-COM0|. Peaks are reported separately from endpoints. Also report full-run [0,2] maxima.
- Turning points, two definitions reported separately:
  - A, old grid: same local-extremum rules as Stage 1, full [0,2], t>0 only, no interpolation. Type inner if q<0.999 (qmin), outer if q>1.0 (qmax).
  - B, Hermite: radial relative speed rdot=(dx.dv)/d with dx=x_j-x_i, dv=v_j-v_i. For intervals between consecutive steps n and n+1 where rdot_n and rdot_{n+1} are nonzero and have opposite sign: linear zero crossing sfrac=rdot_n/(rdot_n-rdot_{n+1}), tstar=t_n+sfrac*dt; cubic Hermite interpolation of d(t) using d_n, d_{n+1}, rdot_n, rdot_{n+1} at sfrac; qstar=dstar/s; turning energy estimate = author substrates.potential("dilation", [dstar,0,0], z, b, p) with kinetic energy zero; dEstar=U(dstar)-E0. If rdot_n==0.0 exactly (n>=1), record that grid point once with U(d_n), and skip adjacent brackets so a zero is counted once; t=0 excluded. Type inner if qstar<1, outer if qstar>1; qstar==1 recorded separately. Estimates are diagnostic only: not fed back to trajectories and not treated as truth.
- For each definition and each type (inner, outer), chronological sequence i=1..M. Adjacent energy difference classification with dead zone 1e-12: rising if diff>1e-12, flat if abs(diff)<=1e-12, falling if diff<-1e-12. Report: first seven values (or fewer), first clear falling step after index 7 (smallest i>7 with diff_i<-1e-12; index, dE_i, diff), longest consecutive rising run (number of consecutive rising transitions, start and end index; earliest if tie), last index/value, whether any i>7 has dE_i < dE_7 - 1e-12 (and first such index). If no fall, state only "not seen through this window"; do not infer infinite growth.
- Compare the five step counts at the same oscillation index (same type and index) as well as at the same clock. Output a pivot table; report whether trends agree across the five N. If old-grid and Hermite definitions disagree on a reported classification, report the uncertainty rather than choosing one.
- Known observations from T002 are the first seven k2 turn samples; allowed outcomes for the longer window include continued rise, reversal, or dt-dependent behavior. No directional outcome is assumed.

## Stage 3: offline step-wise energy accounting (no trajectory change)

- Identity for each Verlet step n to n+1, with 0/1 start/end of the step:
  E[n+1]-E[n] = U[n+1]-U[n] + sum_a (x1-x0).(F0+F1)/2 + dt^2 * sum_a (|F1|^2-|F0|^2)/(8 m_a).
- Derivation is saved before implementation in `logs/energy_identity_derivation.md`: from v_{n+1/2}=v_n+0.5 dt a_n, x_{n+1}=x_n+dt v_{n+1/2}, v_{n+1}=v_{n+1/2}+0.5 dt a_{n+1}, KE difference equals (x1-x0).(F0+F1)/2 + dt^2(|F1|^2-|F0|^2)/(8m) per particle.
- Apply to the five Stage 2 trajectories. Left side measured from recorded E column; right side computed independently from recorded positions, forces, PE and dt. Gate: per-step |residual|<=1e-12; full-run |sum residual|<=1e-10 and sum |residual|<=1e-10. On failure check implementation first; do not attribute.
- Last term is reported separately per step-group and full-run; verify telescoping dt^2/(8m) sum_a (|F_N|^2-|F_0|^2) matches the summed per-step last terms (tolerance 1e-10). It is a fixed-step endpoint term, not continuous work input.
- Step classes from q_n and q_{n+1} (disjoint): inward_cross (q_n>=1 and q_{n+1}<1, neither endpoint exactly 1), outward_cross (q_n<1 and q_{n+1}>=1, neither exactly 1), pure_low (both<1), pure_high (both>=1), exact_hit (q_n==1.0 or q_{n+1}==1.0; recorded separately with subtype). Crossing steps record linear fraction sfrac=(q_n-1)/(q_n-q_{n+1}), estimated crossing time t_n+sfrac*dt, and linearly interpolated xi_x and xj_x at sfrac.
- For each group report: steps, sum dE, sum |dE|, sum dU, sum work term, sum of first two RHS terms, sum last term, recomposed sum, closure = sum dE - recomposed (must be <=1e-10 in absolute value overall), plus counts of positive and negative dE steps and net/abs ratio.
- Compare first seven cycles with later cycles: per trajectory define split_step as the grid step index of the 7th inner local minimum under definition A (old grid); steps n<split_step are `first_seven`, steps n>=split_step are `later`; report split_step and split_t. Also report overall. Check whether positive and negative errors cancel in each group; do not claim stiffness change is the only cause from any single group's size.

## Outputs and reporting

- Raw trajectories, turning tables, accounting tables, derived summary JSON/CSV/MD, logs, SHA256 manifest.
- English `handoff.md` generated by script from derived tables; numbers in narrative extracted automatically. Chinese reply limited to four items: (1) whether first seven reproduce; (2) at which oscillation/turn a fall begins and whether neighboring step sizes agree; (3) where step energy differences arise or cancel and what remains undetermined; (4) one question for Omar; plus directory, event range and unexecuted items.
- No claim of paper conclusion from this diagnostic.
