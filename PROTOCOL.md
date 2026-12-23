# Atomic Robot, protocol 2

This archive accompanies *Does Functional Modularity Emerge from the Optimization of Physical Matter?* The source of truth is the version 2 manuscript and protocol.json. This is an offline analysis kit with mechanics and search components. There is no end-to-end simulator, no trained controller, no experimental data and no launch job. No experiments were run to prepare this release.

## Start without running research

Extract the directory and work from the folder containing protocol.json. Use Python 3.12 and the pinned packages. In a clean environment with package access the following commands install dependencies, inspect contracts and display the interface.

    python -m venv .venv
    . .venv/bin/activate
    python -m pip install -r requirements.txt
    python -B -m unittest discover -s tests -v
    python -B -m atomlab preflight
    python -B -m atomlab --help

The checks cover input rejection, disjoint splits, versioned schedules, administrative counts and the read-only preflight. They never integrate physics, train, fit an observer or evaluate a valid outcome panel. A successful preflight checks the contract. It explicitly reports official_mission_runner as false.

Read BACKENDS.md for the implementation sequence. The rest of this file describes future use on authorized, externally acquired inputs. No input is downloaded or created implicitly. All output paths must be new. Use one directory per search and law. A configuration override precedes the subcommand with --config PATH. Do not change any setting after registration. Use only trusted NPZ data and read-only locks.

## Migration

Version 1 evidence is incompatible. Reconstruct version 2 records only from genuinely eligible source data with an independent evaluator. Never pad old panels, concatenate correlated trajectories, rename columns to simulate another treatment, or reuse a test panel to select a candidate.

* 128 simultaneous intervals replace 64. Physical and engineering comparisons occupy 114. The other 14 belong to two primary, geometry-blind observers.
* The main mission records are E, P, H, C, U and F. Replacement is a separate tier-eight panel W, R and B.
* Conditional on the selected physical winner, confirm on the union of locked occurrences. The shifted-cut test uses the union of changed sites. Record whole-body error separately. The old five-point superiority test against independent regions is removed.
* Shared laws must save more than 64 selection bits. On confirmation require noninferiority within 0.05 to the five flexible controls. Require a 0.05 improvement over silence and the shifted cut, and over the transported smooth model on changed-count transfer. Error must be below 0.10. These are interval rules, not point-estimate comparisons.
* The dense implementation has a ceiling of 2,048 sites. There is no single cubic cutoff on occurrence size. Scale bins have independent quotas. A failed or censored bin has no measured gain.
* Fit and selection each require 512 sources. Original confirmation and transfer each require 16,384 independent sources per route. Triple and tier-eight replacement panels each require 4,096. Never treat the four solver/grid verdicts as independent observations.

## Planning and explicit comparison arms

    python -m atomlab plan --out matrix.json
    python -m atomlab catalog --spec bank.npz --arm P --tier 8 --out engineered.npz

The plan command only enumerates the base matrix and work schedule. It launches nothing. The matrix crosses five laws, two encodings, six seeds and four strategies. E is a whole field. P repeats one master. H permits one through four. N0 uses neutral selection. For randomized origin comparisons create paired E and N0 branches without reward-gradient updates in either. The pilot origin factorial uses different schedules from the base comparison.

Catalog is restricted to P and H. Bank input has xyz (n,3), properties (n,4), offset (m+1,), type (k,), rotation (k,3,3), translation (k,3). Offset is the integer vector of cumulative master lengths starting at zero. Type contains zero-based master indices. Supply proper poses. The output has only sorted xyz and properties. The command checks geometry and three material budgets. The evaluator must still validate bit costs, tier invariance of masters, launch clearance, initial work and the placement selection budget.

## File conventions

Use finite real numeric NumPy NPZ arrays with exactly the listed names. Use zero-based integer indices, preserving site order across body and panel records. Source is a unique independent block ID. Context identifies a family, with no family or source reused across splits of a route. Group dependent descendants upstream. Files alone cannot certify independence or that a trajectory came from the declared robot. Save raw traces, clocks, loads, seeds, data lineage, rejection reasons, calibration and treatment assignments in a separate evaluator archive.

### Physical route H0 and H1

* body.npz contains xyz (n,3) and properties (n,4) in order b, chi, eta, kappa, bounded respectively by [0,1], [0,1], [0.25,4], [0.5,2]. No group labels. Discovery takes place only at tier 8.
* fit.npz, selection.npz, confirmation.npz and newcontext.npz contain integer source and context (m,), pose (m,n,3), drive and response (m,n). Drive is the signed perturbation pattern. Response is the clipped paired activation difference divided by 0.04 at time 0.5. Pose precedes the pulse. Newcontext has the new layout's site count and order. Both measurements and drives are in [-1,1].
* poses.npz contains rotation (k,3,3) and translation (k,3). The map is x to R x + t in column coordinates. Choose a changed count and a legal first layout by the prospective protocol. Keep the external eligibility log.

Use development inputs only for the first two commands.

    python -m atomlab select --body body.npz --fit fit.npz --selection selection.npz --out lock.json
    python -m atomlab negative-controls --body body.npz --fit fit.npz --selection selection.npz --seed 17 --out decoys.json

The lock contains the selected explanation, code lengths, matched untied saving, best rank, competitors, physical diameter sets, scale coverage, cut perturbations, site inclusion, file identities and split provenance. The decoys rerun selection 199 times, for descriptive use. Example seeds here must be committed prospectively. Never renominate after viewing a decoy, transfer or confirmation score.

If selected.model is neither additive nor coupled, omit dependent template operations. Confirmation can still score the best unpartitioned model. The H2 and H3 branches always remain eligible. When a shared candidate exists prepare edits and poses before opening confirmation.

    python -m atomlab replace --body body.npz --fit fit.npz --lock lock.json --out replaced.npz
    python -m atomlab sham --body body.npz --fit fit.npz --lock lock.json --seed 23 --out sham.npz
    python -m atomlab compose --body body.npz --fit fit.npz --lock lock.json --poses poses.npz --tier 8 --out new

Record overlap as a physical edit failure. An uninformative sham is unavailable. Do not repair an occurrence after the fact. Compose writes new/body.npz for the solver and new/layout.json for the evaluator only. Transfer uses this layout record and the original fit.

    python -m atomlab audit --body body.npz --fit fit.npz --selection selection.npz --lock lock.json --confirmation confirmation.npz --out audit.json
    python -m atomlab confirm --body body.npz --fit fit.npz --lock lock.json --confirmation confirmation.npz --out forecast.json
    python -m atomlab transfer --body body.npz --fit fit.npz --lock lock.json --layout new/layout.json --original confirmation.npz --confirmation newcontext.npz --out transfer.json
    python -m atomlab triples --results triples.npz --out triple-report.json

Audit is for an independent evaluator. It opens the confirmation file for schema and split verification. Transfer verifies separation of the two confirmation panels. The fit procedure reconstructs the locked coefficients from the original fit data. It does not estimate coefficients on the new layout. Triples requires source (4096,) and response (4096,8,4) in bit-mask order A=1, B=2, C=4. The outputs are normalized exterior impulse, work, displacement and activation. The empty set is index 0. Check activity and the simultaneous triple residual separately.

### Geometry-blind functional H2 and process H3 routes

Use independent files for each route with fields source, context, drive (m,n) and motion (m,4,n). The normalized vertical displacement differences at 0.125, 0.25, 0.375 and 0.5 are defined in Appendix E. Only the first two frames enter forecast features. Coordinates, generator output, material, and anatomy are forbidden. The H2 path is fixed. The H3 path is inferred from the response to intervention and frozen before testing. Each route uses the same panel sizes as H1 with unchanged site indexing in the new fixture. Run the following separately for H2 and H3 with distinct files and output directories.

    python -m atomlab blind-select --kind H2 --fit bfit.npz --selection bsel.npz --out block.json
    python -m atomlab blind-edits --lock block.json --body body.npz --out multipliers.npz
    python -m atomlab blind-confirm --lock block.json --fit bfit.npz --confirmation btest.npz --transfer bnew.npz --edits edit-loss.npz --out blind-result.json

If the nomination is empty, retain that result and do not force downstream edits. Only the independent evaluator may open the body for blind-edits after lock. The output consists of targeted and sham susceptibility multipliers (4,n) on successive quarter intervals. H2 uses matching by susceptibility in the exterior. H3 delays the schedule by one frame. This file is an intervention request. A separate simulator must apply it, record both pulse branches and measure their effects. The edit-loss input contains source in the exact bnew order and targeted and sham loss vectors (16384,) in [0,1]. Keep the intervention log so the evaluator can verify that the applied schedule belongs to the lock. The seven margins support a functional or temporal conclusion only.

### Missions and origin

    python -m atomlab missions --results main.npz --mode full --out mission-report.json
    python -m atomlab replacement --results tier8.npz --missions main.npz --mode EPHCUF --out replacement-report.json
    python -m atomlab origin --results seeds.npz --out origin-report.json

Main contains integer source and stratum (65536,), with 4,096 blocks in each of 16 strata indexed 8c+4m+2p+b. Version columns are binary (65536,2,2), midpoint and discrete-gradient on axis 1 and base and fine on axis 2. The program is reversed for U and F. Missions modes full, original, base and intact expect EPHCUF, EPHC, EPH and E respectively, one named array per letter. Choose a mode before evaluating. Use only the corresponding letters as the replacement command's mode. Never drop a failing arm after scoring.

Tier8 contains source and stratum (4096,), indexed 4c+2p+b, 512 per cell, and W, R, B each (4096,2,2). Its source IDs must be disjoint from main. No unresolved solver verdict may be silently encoded as a binary outcome. The supplied complete-case commands refuse incomplete data. A fault requires adjudication or the separate partial-identification bounds in the paper.

Seeds contains a unique integer seed vector and outcome (runs,2,2,2) ordered E then N0, narrow then broad, slew 4 then 8. Values are 1 for support, 0 for failure and -1 for unavailable. Run independently for each hypothesis, law and representation. This command returns descriptive frequency bounds and complete-block interaction summaries. It does not use the mission confidence intervals.

### Reading the output

The margin, lower and upper fields already subtract the signed threshold. Paired model comparisons additionally return raw endpoints and separate noninferiority, equivalence and superiority flags from that one interval. A deterministic saving is a selection gate. The reporting commands do not certify scientific claims. Cross-check the original search identity, lock, edits, calibrated detector, eligible inputs and numerical release record first.

The optional acquire-diagnostic subcommand requires --body, --schedule, --dt, --steps and --out. A schedule has the physical panel schema without response. This is an explicit free-cloud development driver without fixtures and is ineligible for a mission or a primary probe panel.
