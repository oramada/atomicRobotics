# T004 a001 Part 1: source audit of local drive and energy accounting

Language note: this is the English translation of `runs/T004/a001/data/source_audit.md`, added in `runs/T004/a002` as language-compliance errata. The original Chinese file is preserved unchanged; no finding, hash, or numeric result was changed.

Status labels: SOURCE = directly from the manuscript or source code; INFERENCE = interpretation derived from equations/code; UNKNOWN = not determinable in this round.

## 0. Objects checked and summary

- `protocol/Atomic_Robot_Mechanism_Discovery.tex` sha256 `7ecdd8958768189d01b9d7f141e7d6e51910b27ee20eca6d818636aee7c5ca14`
- `protocol.json` sha256 `8ff111ff5c8482f774e81813f06f0826cc8be9cd163b09fd4e1aa6ec571664cf`
- `atomlab/material.py` sha256 `7b70013d04a01797bc8cceb9f9b493320d849b05320d165d128247630674e42c`
- `atomlab/substrates.py` sha256 `ff93ec8036f687752f7050d57b00c7dbca54d5c5f65d6181da345522f8d9c40b`
- `atomlab/probes.py` sha256 `4d1fcb78eb5ae45c1163dae7c28c1790635bf87708dffd24a954f58138ea90bf`
- `tests/test_pair_physics.py` sha256 `0680b6193e68439e029feb8843818829dc9228a8629d1efc38fa7103ffc9fd91`

This round only checks the boundary of local drive and the energy identity; it does not judge whether T001-T003 free-release diagnostics reach full-solver acceptance, and it does not treat passing software tests as scientific evidence.

## 1. Item-by-item translation of the energy identity into plain Chinese (English rendering)

The manuscript (`\subsection{One scalar command and local energy conversion}`, `\begin{theorem}[Power balance with a responsive medium]`) gives, for each material point:

`v_h eta_i zdot_i + dU/dz_i + N_{[-1,1]}(z_i) contains p_i`,

where `p_i = v_h chi_i gamma_i u(t)`, `|u|<=1`, `|u_dot|<=8`; `N_{[-1,1]}(z_i)` is the normal cone of the interval constraint (in plain terms: once the state reaches +-1, only forces directed into the interval are allowed; outward push is suppressed).

The corresponding continuous energy identity is:

`dE/dt = sum p_i zdot_i + P_ext - sum v_h eta_i zdot_i^2 - D_c`.

Plain-language breakdown:

- `E`: total energy, including translational kinetic energy of all material points, spin kinetic energy, internal potential energy `U`, and kinetic energy of moveable scene objects.
- `sum p_i zdot_i`: signed power injected (or absorbed) by the controller through the single broadcast channel. `p_i` is a generalized force on the internal state and `zdot_i` is its rate of change; same sign means positive input, opposite sign means negative input.
- `P_ext`: work from external boundary or scene motion, including the explicitly time-dependent potential `d_t U` and non-conservative external input; the manuscript requires moving boundaries to be counted only once, with boundary reaction work assigned to the motion that caused it.
- `-sum v_h eta_i zdot_i^2`: material internal response friction (damping) dissipation; whenever `eta_i>0` this term is non-positive and proportional to the square of rate.
- `-D_c`: contact dissipation, including scene contact; the manuscript Proposition gives internal contact dissipation `D_c>=0`, arising from normal compression damping and tangential friction.
- Normal-cone reaction forces of the interval constraint do "almost everywhere zero work" on continuous-time regular trajectories, so they do not appear in the continuous identity.
- In discrete time, however, projecting the state back to `[-1,1]` at the end of a step may produce extra dissipation. The manuscript's discrete audit proposition explicitly writes `-xi^T delta z`, requires it to be recorded separately, forbids counting it as controller input work; its size should decrease as the time step is refined.

SOURCE boundary condition: the identity above is a signed physical convention, not a charging account where input is necessarily positive. The manuscript separately defines a charging account `P_paid` and `E_paid`, charges for positive power, gives no credit for local absorption, and treats binding-energy release, fixture work, etc. separately.

## 2. Seven checkpoint items

### 2.1 Sign, dimensions, and input limits of `p_i = v_h chi_i gamma_i u(t)`

- SOURCE: the manuscript specifies `p_i = v_h chi_i gamma_i u(t)`, `|u|<=1`, `|u_dot|<=8`, with `gamma_i` fixed by the world and perturbed; `probes.py` and the section often have `gamma` near 1 (for example `gamma_i^+- = 1 +- .02 f_i`).
- SOURCE: `material.py` lines 46-47 actually compute `drive = vol*chi*gamma*u`, then `dz=response(z,eta,vol,drive,grad)`; line 49 computes `power=float(drive@dz)`. Sign direction matches the formula: `u>0` pushes `z` upward (dilation), `u<0` pushes `z` downward; `power` is the signed `sum p_i zdot_i`.
- SOURCE: line 14 checks only `abs(u)<=1`, `|z|<=1`, and shape; it does not check `|u_dot|<=8`, because the kernel has no time information. The bound/rate limit must be checked by the upper controller or integrator.
- INFERENCE: the manuscript provides no separate dimensional table; under reference dimensionless units all flow-equation terms share dimensions, so `p_i` should have the same dimensions as `dU/dz`. `v_h` is a volume, and `chi,gamma,u` are treated as dimensionless scalars in both manuscript and code; the code has no dimensional check. The allowed ranges `chi in [0,1]`, `eta in [.25,4]`, `kappa in [.5,2]` are listed only in the manuscript; `material.internal` does not range-check the columns of `c` (only shape).

### 2.2 State range of `z` and saturation boundary

- SOURCE: the manuscript specifies `-1<=z_i<=1` and expresses it with a normal cone/projection; equivalently: compute the unconstrained rate, then suppress outward motion at saturation.
- SOURCE: `material.py` line 14 rejects input with `|z|>1`; lines 50-52 in `response` compute `(drive-grad)/(vol*eta)` and set rate to 0 when `(z>=1 and rate>0)` or `(z<=-1 and rate<0)`. Inward motion at the boundary is still allowed (for example, at `z=1,u=-1` the rate can be negative).
- SOURCE/INFERENCE: the kernel does not automatically pull an already out-of-range input back; it only rejects out-of-range inputs and suppresses outward rate at the boundary. Therefore, if an explicit time-step integrator computes `z>1` directly from `z=0.99` with a large step, the integrator must do the projection itself; the kernel does not perform projection.
- SOURCE: `probes.pulse` line 24 uses `np.clip(z+dt*terms["rate"],-1,1)` for projection, but records neither projection loss nor separates the projection term from drive work.

### 2.3 `eta` damping term `v_h eta_i zdot_i^2`

- SOURCE: the dissipation term in the manuscript identity is `-sum v_h eta_i zdot_i^2`, obtained by multiplying the flow equation by `zdot_i`: `p_i zdot_i - dU/dz_i zdot_i = v_h eta_i zdot_i^2 + ...`.
- SOURCE: line 51 of `material.py` implements linear damping via `(drive-grad)/(vol*eta)`; line 47 returns `dz`, i.e. `zdot`. Therefore `v_h eta_i zdot_i^2` can be reconstructed from outputs, but `internal()` does not return a separate array for it; its `loss` field contains only contact dissipation `dissip`.
- INFERENCE: if `eta>0`, this term is non-negative; the manuscript specifies `eta in [.25,4]`. The code does not check `eta>0` or its range; passing negative eta would change the sign of dissipation; this round uses only legal positive values as written in pre-registration.

### 2.4 Sign and units of the contact dissipation term

- SOURCE: the manuscript gives `D_c = -f^d . w >= 0`; internal contact dissipation consists of normal `c_n[-w_n]_+^2` and tangential `mu N_ij ||w_t||^2/sqrt(||w_t||^2+epsilon^2)`, with `N_ij=K h^3[-A'(q)]/s_ij`.
- SOURCE: `material.py` lines 39-45: normal `damp` coefficient `cn=.5*h*h*sqrt(rho*K)`, with `wn<0` under compression, directed negatively along `+n`; tangential `damp += -mu*k*a/sqrt(...) * wt`, where `a=-comp/q^2<0`, so the coefficient is positive and directed along `wt`. Line 45 `dissip=float((slip*damp).sum())`.
- INFERENCE: from `force_i=... + damp`, `force_j=... - damp`, and `slip = v_surface_j - v_surface_i`, total contact power is `-damp.slip`, hence dissipation `D_c = damp.slip = loss`; both normal and tangential signs make `loss` positive dissipation power (corresponding to `-D_c` in the manuscript). This is a sign derivation, not a run result of this round.
- SOURCE/INFERENCE difference (no contact was run this round; static finding only): the manuscript tangential coefficient includes `1/s_ij` (because `N_ij=K h^3[-A'(q)]/s_ij`), whereas line 41 of the code uses `-mu*k*a/sqrt(...)`, where `k=K h^3`, with no `/s` factor. At `s=r_i+r_j approx 0.05` this is about a factor 20 and makes its dimensions inconsistent with the normal term. This is recorded only as a source-reading finding; this round does not modify code or run contact experiments and cannot count it as a reproduced implementation defect.

### 2.5 Work from external boundary or scene motion

- SOURCE: the manuscript explicitly defines `P_ext` as explicit boundary work, including `d_t U` and non-conservative external input; moving boundaries must be counted once, with reaction work assigned to the imposed motion; the charging account integrates fixture work separately and avoids double counting in dynamics.
- SOURCE: `material.py` is a "local force and response kernel"; its signature has no boundary position/velocity, time-dependent external potential, external force `f_ext`, or external torque input; the comment only says "external contact must also enter z gradient, using response() with its derivative". Its returned `energy/grad/force/moment/loss` cover only internal pair potential and `W`, and do not implement accounting for `d_t U`, moving-boundary work, or fixture work.
- SOURCE: `probes.pulse` also contains no moving boundary or scene work. No complete external-boundary-work module is visible in the current code.
- Conclusion: the manuscript specifies it clearly, the code neither implements nor tests it; this round also explicitly fixes particle positions, excludes contact, and has no external boundary motion, so this item is not tested.

### 2.6 Material internal energy `W(z)` and particle interaction potential

- SOURCE: the manuscript gives `U = W + sum_{i<j} U_ij`, `W(z)=sum_i v_h kappa_i z_i^2/2`, `U_ij=K h^3 A(q) - Gamma h^2 b_i b_j B(q)`, `A(q)=1/2[1/q-1]_+^2`, `B(q)` piecewise.
- SOURCE: `material.py` lines 18-20 first compute `grad=vol*kappa*z` and `potential=0.5*grad@z` (that is `W`); lines 23-31 accumulate `0.5*k*comp^2 - coh*B` over neighbor pairs (that is `U_ij`); hence `internal()["energy"]` is `W+sum U_ij`. `internal()["grad"]` accordingly includes `vol*kappa*z` plus pair-gradient terms `-lambda r_i q deriv/s`.
- SOURCE: `substrates.potential` lines 22-25 return only a single unordered pair's `U_ij`; `conservative` returns that pair's energy, force, torque, and `grad_z`, but not `W`. Therefore calling `substrates` and `material.internal` uses different potential scopes and must not be mixed.
- The separate single-particle/pair comparison in this round is precisely to distinguish `W` from `sum U_ij`.

### 2.7 Extra dissipation from discrete projection

- SOURCE: the manuscript discrete audit proposition gives `delta E = k vbar^T f_ext + pbar^T delta z - k D_c - delta z^T D_z delta z/k - xi^T delta z`, where `xi^T delta z` corresponds to end-of-step interval-constraint projection, with non-positive sign; the manuscript requires it to be recorded separately, not to credit energy removed by projection, and to check that it decreases under refinement.
- SOURCE: `material.py` provides only continuous rate `dz` and zero rate at saturation; it has no discrete projection step, no `xi`, no projection-work record. `probes.pulse`'s `np.clip` also does not record the clipped state amount or corresponding energy.
- The minimal diagnostic integrator in this round is a diagnostic tool, not `probes.pulse` and not a production solver. To avoid mixing projection dissipation into drive work, the main energy-identity tests choose trajectories not touching the boundary; saturation boundary is checked separately by static checks and a clearly labelled projection test; any clipping event is reported. This round's diagnostic must not be called full-solver acceptance.

## 3. What existing `test_pair_physics.py` tests and does not test

Tested (SOURCE from reading test code):

- `test_reference_energy_and_radial_force`: at `z=0`, static, `q=0.9,1.0,1.1,1.2,1.3`, and two `b` sets, checks pair energy against static energy from `material.internal`, and radial force along the normal (compression keeps binding energy but produces no extra attraction).
- `test_balance_and_relabeling`: at the same static points, checks particle force sum near 0, force/energy consistency after label swap, and opposite-end force from reversed `substrates.conservative` call.
- `test_force_is_negative_energy_gradient`: at `q=0.9,1.1,1.3`, two `b` sets, steps `S*1e-5, S*1e-6`, central differences check static force is the negative energy gradient.
- `test_one_sided_limits`: at `q=1.0,1.2`, `+-1e-7` offsets check potential slope continuity (first derivative matching) and radial forces at both ends.

Not tested:

- No time integration at all: no `zdot` evolution, no multi-step propagation of `material.internal`, no `u(t)`, no saturated boundary, no `|u_dot|<=8`.
- No test of drive work from `p_i=...`, `v_h eta zdot^2` damping dissipation, change of `W(z)` with `z`, or accounting of `W` plus `U_ij`.
- No local-drive energy identity, no step-size convergence, no projection dissipation.
- No contact (`D_c`), no `gamma` perturbation, no moving boundary/scene work or external field.
- No coverage of `q` moving with time as `z` changes, nor particle translation/velocity/spin coupling.
- No input-constraint checks such as `c` column ranges, `u` slope, or `eta>0`.

This round is allowed to add tests only for pre-registered local-drive behavior in a new attempt directory, without modifying the repository's official protocol or physical implementation. Whether to merge new tests into the repository is decided separately.

## 4. Items still not determined (UNKNOWN)

- The manuscript gives no separate dimensional table for `p_i`; the dimensional interpretation in this report is INFERENCE from the flow equation and code.
- Whether the missing `/s` in the contact tangential coefficient is an implementation defect, intentional, or a context omission by me needs author confirmation in a dedicated contact task; this round cannot run contact to decide.
- How `|u_dot|<=8` is enforced at controller/world level, and the exact discrete accounting of external boundary work, is not seen as a complete implementation in current code; it is untested/unimplemented scope.
- Whether current `material.internal` is called by any production solver, and whether an official midpoint/discrete-gradient solver exists, is outside this task; repository search shows only `probes.pulse` calling `internal`.
