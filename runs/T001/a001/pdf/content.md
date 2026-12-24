<!-- Page 1 -->

## Atomic Robot

## Does Functional Modularity Emerge

## from the Optimization of Physical Matter?

December 21, 2026

Abstract

A sheet can fold at three locations because it contains three mechanical units, because unlike regions implement a common function, or because one wave passes through the sheet. We propose an experiment that makes these accounts disagree. Optimize responsive matter and one causal controller against missions without part labels, copying or a reward for repetition. Freeze the whole system. Ask independent observers to predict held-out interventions with an undivided field, a physical template, a shared function or a recurrent process. Measure how many bits sharing saves at a specified predictive tolerance. Change a boundary, replace the material, disrupt the proposed process and vary the neighbors. Only the physical description can enter a separate attempt to construct a complete robot from one type. Cross the design search with five energy-accounted material laws, two encodings and neutral selection. The outcome is a set of supported descriptions, their scales, their limits of transfer and their frequency under specified search conditions. This is a prospective simulation protocol. No experiments or numerical results are reported.

### 1 What would count as emergence?

Under what physical laws, resource constraints, environmental demands and computational budgets does optimizing initially unpartitioned matter produce reusable mechanical organization? Can we identify its boundaries, reproduce it independently and predict what happens when its context changes? For a fixed robot, three successful folds show repeatability. A fourth predicted fold tests transport. Replacing the original three by the same piece tests material interchangeability. Building a new entire machine from those pieces tests sufficiency. A wave can pass the first two tests even when every attempted physical cut destroys it. Which of these statements the evidence supports is the output of the study.

Definition 1 (A unit relative to an intervention family). Let c denote an admissible context, ι an intervention, Y a measured future and H− the information available before the prediction. A reusable description supplies occurrence maps Pa, a shared operator F and output maps Qa. Its prediction is QaF(PaH−, Paι, c). Charge the maps as well as F. Require transport at frozen parameters, a specific causal contrast and a shorter description at a registered error tolerance. A physical atom additionally has a fixed material template and at least two disjoint, interchangeable occurrences. Single-type sufficiency additionally requires an independently functioning assembly containing no other material.

1.1 Competing accounts and the unit of inference

For candidate world law H, field w, policy π, budget B, task family T and seed ξ, the order of operations is

(w, π)ξ = Search B,ξ \[︃ min g∈Gdev Ez|gR(FH(Φw(N), π, z)) \]︃ , (1.1)

1


<!-- Page 2 -->

Dξ = Probe(Freeze(Φw, π), I), ˆ︁hj = arg minh∈Hj L(h; Dfit, Dselect). (1.2)

Here Search denotes a finite training algorithm, not an optimizer with access to test expectations. The primary design path contains no latent variable for the number of units. Only the measurement path can contain Pa. Define the competing accounts by what must remain invariant.

H0 : ˆ︁Y = Fglobal(H−, ι), (1.3)

H1 : Xaj ≃ RaAj + ta, caj ≃ c ∗ j , Fa = F, (1.4) H2 : Q −1 a Ya ≃ F(PaH−, Paι), Pa = Pa(0), (1.5) H3 : Ya(t + τ ) ≃ Qa(t + τ )Fτ (Pa(t)H−, Pa(t)ι). (1.6)

In H2 the inverse denotes an output readout on the measured range. No global invertibility is assumed. H0 retains whole or continuously varying fields. H1 requires a transferable object. H2 permits a common function on unequal supports. H3 permits the material support to move. The geometry-blind routes run even when H1 proposes nothing. They can agree with each other. Never compare raw scores on distinct observables or choose a headline by the smallest reported error. Return a vector of decisions with the corresponding null performance. Failure of all alternatives leaves the adequacy of H0 to be checked directly.

RQ1. Existence. Which descriptions predict and survive intervention on the same frozen whole? A winning physical description addresses the original single-primitive question. Functional or process transfer alone cannot authorize copying material.

RQ2. Identification. At what scales are membership, effective mobility, internal timescales and interface observables identifiable? Which contours remain equivalent under every accessible intervention?

RQ3. Composition. Which exterior variables and history are sufficient to predict a changed neighbor, a changed count and the interaction of three occurrences?

RQ4. Sufficiency. Can a machine made solely from an inferred H1 template achieve the registered worst-stratum competence at the original physical scale?

RQ5. Engineering value. What is the price of explicitly requiring one type relative to a small catalog and to unconstrained design? Does recovery reduce adaptation work or improve performance at equal work?

RQ6. Origin. Across independent searches, how do physical law, task breadth, command bandwidth, resource scarcity and search effort affect the probability of each form of organization?

1.2 Relation to design methods

Topology optimization of compliant mechanisms \[1\], design of active material bodies \[2, 3\] and graph based robot design \[4\] motivate alternative choices about what the optimizer can write. Modular robot toolboxes and composable benchmarks \[5, 6\] motivate the separate reconstruction test. Gradients on regular trajectory segments can guide development experiments \[7\]. The question here concerns the causal interpretation of the object produced by a search. A generator can be highly expressive and still leave that question unresolved.

2


<!-- Page 3 -->

### 2 A common design problem

2.1 Keep the physical comparison fixed

At each resource tier N ∈ {8, 16, 32, 64} a design emits a cloud WN of material sites. A site has a position, a mass and four scalar properties governing cohesion and the response to a common command. It carries no permanent neighbor list. Short-range forces can join or separate any pair. A single causal policy π receives the tier, delayed sensory data and current instruction. It emits a bounded scalar broadcast. No branch receives an assembly action after launch. A mission carries an instrument to a station, reaches targets or regulates contact force, turns a handle or places an object while maintaining force, and returns the instrument. Energy expenditure, material losses and changes to the scene persist. Sixteen strata cross four sequences with two scale groups and two disturbance laws. The larger tiers and selected combinations are withheld from training. Appendices A–C specify the material and missions. For a source z in stratum s, let Yvabj (z) denote legal completion of stage j by frozen system v under solver a and time grid b. A stage that is never reached scores zero. Define

Zv(z) = min a,b∈{1,2} ∏︂ 4

j=1 Yvabj (z), µvs = Ez∼QsZv(z), J(v) = min s µvs. (2.1)

The four numerical executions are one observation. During optimization the inaccessible test laws Qs are replaced by public development groups.

2.2 Four independent searches

Write E for the direct whole-field search. It alone supplies the primary physical witness. P optimizes one master and two or more placements. H permits a catalog of one through four masters. N0 uses the whole-field decoder and random survival. Compare P with H to price a restriction to one type, E with P to measure the consequences of requesting repetition, and task selection with neutral evolution to test its origin. Only E can supply the primary discovery. A success in P after a failure of E is useful engineering evidence and leaves emergence unresolved.

2.3 Physical optima and finite searches

Let DE contain all physically legal tier-indexed clouds and policies under the common resource and information limits, ignoring the finite encoding. For a catalog of m templates set

WN = k ⨄︂N i=1 gN iTaNi , gN i ∈ SE(3), aN i ∈ {1, . . . , m}, kN ≥ 2. (2.2)

A placement rotates and translates coordinates while retaining scalar properties. The union counts every mass and prohibits overlaps. The catalog is fixed across tiers. Use m = 1 in DP and 1 ≤ m ≤ 4 in DH. Let Va = supv∈Da J(v).

Proposition 2 (Architectural restriction and search error). For nonempty physical classes, VP ≤ VH ≤ VE. For legal frozen outputs vˆ︁a(B) at work budget B, let ra(B) = Va − J(vˆ︁a(B)). Then

J(vˆ︁P ) − J(vˆ︁E) = rE(B) − rP (B) − (VE − VP ). (2.3)

Proof. A one-type catalog is legal in the larger catalog class. Erasing the catalog leaves a feasible physical cloud and the same policy. These inclusions imply the ordering. Substitution yields the identity.

3


<!-- Page 4 -->

A positive measured advantage for P is compatible with a restriction cost. A physical gap of .04 and a search error difference of .09 would give P a five-point lead. This is an algebraic example. The radial and tetrahedral encodings of E may be unable to reproduce an exact assembly in P within the code budget. Their finite search spaces have no assumed nesting.

2.4 Preventing information leakage

Lock search software, budgets and test generator before optimization. Designate radial run 1 of E as primary before drawing seeds. Retain unsuccessful runs. Commit all bodies, tier rules, policies, validation rankings and solver versions before inspecting any decomposition. Give the observer only physical arrays and fresh measurements. Withhold ancestry, generator coordinates, copy indices and performance of other arms. Verify that disabling the observer leaves every search decision unchanged. Within the observer, fit, select and confirm on disjoint sources. Fix the template and all alternatives before exposing confirmation measurements. Train a new controller only for the separately labeled reconstruction and adaptation comparisons. No mission verdict may trigger a second nomination.

2.5 Physical substrate as an independent factor

Cross every design arm with H ∈ {D, A, Q, K, F}, respectively dilation, affinity, anisotropic dilation, elastic modulation and a mediated scalar field. These are five specified universes. Classical particles, finite interaction range, scalar power delivery, the sensor model, the launch domain, energy accounting and the tasks are common assumptions. Reconstruct the same nominal cloud in every law for a paired portability audit. In the main factorial comparison independently optimize under each law. Portability of one design and prevalence after reoptimization answer different questions. Put d = ∥xj − xi∥, n = (xj − xi)/d, q = d/(ri + rj ). For A(q), B(q) from Appendix B write

U H ij = Kijh 3A(q) − Γh 2 b ′ i b ′ jB(q) + Vij , WH = vh ∑︂ i (︂ κiz 2 i /2 + wi )︂ . (2.4)

Unchanged entries have ri = h, b ′ i = bi , Kij = K, Vij = wi = 0. Replace only the following entries.

D : ri = h exp(λzi), A : b ′ i = bi(1 + zi/2)/1.5, (2.5) Q : ri(n) = h exp (︂ λzi \[3(a ⊤ i n) 2 − 1\]/2 )︂ , K : Kij = K exp((zi + zj )/2), (2.6) F : ri = h exp(λ tanh ψi), wi = (ψi − zi) 2 /2, (2.7)

Vij = 1 2 h 3 \[1 − d/(4h)\]4 +(ψi − ψj ) 2 , vhψ˙ i = −∂ψiU. (2.8)

Set ψ(0) = 0. The field has no separate drive. Its exchange graph follows instantaneous distance. The support radius for neighbor search must cover 4h. In K the modulated contact stiffness also applies to a wall, with the exterior value of z set to zero. In Q sample unit directors ai independently and isotropically in the evaluator after decoding, store them with the actual state and evolve a˙i = ωi × ai . Supply no designable axis. For replacements use paired site draws, and for new arrangements use the same exogenous draw law. The physical template then specifies a material distribution with quenched orientation disorder. Exact-template comparisons refer to the nominal material before disorder. A distinct audit treats carried directors as material and rotates them with the guest.

Proposition 3 (Power and angular momentum in the five laws). Use f c i = −∂xiU and in the director law add τ c i = −ai × ∂aiU. For isolated matter the conservative internal resultant and total moment vanish. With the projected drive of Appendix B and no other unaccounted inputs, the total power is

E˙ = ∑︂ i piz˙i + Pext − Dc − ∑︂ i vhηiz˙ 2 i − 1{H = F} ∑︂ i vhψ˙2 i . (2.9)

4


<!-- Page 5 -->

Proof. Differentiate the scalar energy under a common translation and an infinitesimal rigid rotation of positions and directors. The coefficients of the arbitrary translation and rotation are the negatives of the resultant and total moment. The derivative in a director direction is ∂aU · (ω × a) = −ω · τ c . Mechanical work cancels the position and director derivatives of the potential. Pair the two state equations with their rates. The projected normal has zero power on a regular constrained trajectory. This leaves the stated dissipation.

In particular Q generally needs the term (I − nn⊤)∂nU/d in the spatial derivative. Reusing the purely radial force there would violate the stated model. Use the compressive radial derivative at fixed direction for the friction capacity. Include environment derivatives and work in all branches. The passive control sets all couplings from z to mechanics to zero and belongs outside the five main cells.

Comparability. Equal nominal budgets do not guarantee equal attainable work. On isolated calibration material measure the vector cH of density, unloaded response, compression, shear, separation work, power and useful work per period. For an auxiliary matched comparison fit global constants ϑ on a training fixture by

inf ϑ∈ΘH max j |cH,j (ϑ) − cD,j |

max(|cD,j |, sj ) (2.10)

with sj = 1 in reference units and positive K, Γ, λ varied independently from half to twice their nominal values where active. Verify relative discrepancies below .05 on separate fixtures. A stiffness-modulated unloaded sample may generate no motion. If matching fails, report the total effect of law including its attainable work envelope. Do not tune coefficients against task outcomes. Apply the original microphysical values to the nominal matrix regardless of the matching result.

### 3 Which design freedoms change the outcome?

3.1 A design grammar restricted to the comparison arms

The optimizer in E writes occupancy and four material fields over the whole launch volume. Use the two irregular representations in Appendix A in separate runs. Neither permits copying a region. Spatial smoothness, interaction range and the task distribution still impose priors. Comparing encodings tests sensitivity to only some of these choices. Apply the same local field basis to each template in P and H. Decode each master once, with tier slope zero, in the N = 8 coordinates. Require at least four sites and noncollinear support per master. Use only proper rigid transformations of the decoded master. Imperfections are drawn after assembly. No operation warps an instance to fit. For a master T write q(T) = ( ∑︁ i mi , ∑︁ i vhχ 2 i , ∑︁ i vhb 2 i ) and bN = N(1.15, .035, .065). The single-type resource ceiling is kmax(T, N) = min j:qj (T)>0 ⌊bNj/qj (T)⌋ . (3.1)

This is an upper bound before packing and energy checks. Draw a utilization ζ uniformly on (0, 1\] and use max(2, ⌊ζkmax⌋) in P, rejecting infeasible counts. In H draw m uniformly from one to four and positive shares at uniformly on the simplex. Minimize ∑︁ t (kt − ζatkmax(Tt , N))2 over nonnegative integer counts with ∑︁ t kt ≥ 2 and ∑︁ t ktq(Tt) ≤ bN . Break ties by canonical ordering. Log unused types. For the catalog arms use a committed pose stream. Draw the first pose inside the cube, then approach from a random direction until the closest centers are 2.1h apart. Draw rotations uniformly on SO(3). Alternate this procedure with independent separated placements on successive attempts. Give each placement 64 attempts. A failed layout costs its proposal. Mutate the template, utilization, placement seed or pose offsets with equal probability. For H reserve one fifth of mutations for adding a fresh type, deleting a type or changing shares. Retain the same total bit limit and count all templates, offsets

5


<!-- Page 6 -->

and seeds. Placements are frozen before launch. Erase the generating labels before evaluating forces, neighborhoods or control.

3.2 Label blindness as an invariant

For any fixed decoded matter cloud let P permute the points, carrying their material, state and perturba tions with them. Let L be an arbitrary partition of those points into named copies.

Theorem 4 (Invariance to relabeling). Assume symmetric pair assembly, a permutation-invariant observer, a common input and unique evolution on the interval considered. Changing L after launch leaves the trajectory unchanged. Reordering the state changes the solution only by the corresponding permutation.

Proof. No term of the initial-value problem refers to L. Each point equation sums functions of its state and the state of its neighbors. Relabeling permutes the terms of each sum and permutes the point equations. The observer therefore issues the same command. The permuted original solution satisfies the permuted system with its initial data. Uniqueness gives the result.

A numerical implementation must be tested for order sensitivity. At nonunique impacts compare solution distributions and conserved quantities under randomized summation orders. A persistent change caused only by a copy ID is an implementation defect. A pass on this audit establishes that copy boundaries have no hidden mechanical authority.

3.3 Testing the price of a geometric restriction

Use P as the parent search for engineering ablations. In each comparison reoptimize every remaining variable with the same work limits. Freeze physical dimensions in the evaluator’s units. Require a valid decoded instance before scoring a comparison.

1. Shape. Restrict occupied support to a rectangular solid with free aspect ratios. Retain spatial variation in all four material coefficients.

2. Scale. Fix the largest support diameter at .40 √ 3 before packing. Recompute counts and poses at every tier.

3. Response. Require ηi/κi to equal one optimized constant per template. This restriction tests diversity of relaxation times. It allows multiple mechanical modes.

4. Interface count. Permit positive affinity only inside three optimized spherical patches of radius .05 in master coordinates.

5. Interface location. Move the three patch centers to three distinct face centers of the oriented support box, selecting the faces during optimization. Compare directly with the preceding restriction.

Affinity also influences internal cohesion. Record single-template integrity and loaded compliance before attributing a change to a contact site. No patch enforces attachment. These tests use development data and cannot affect the primary discovery. In the two-mode model of Appendix H.5, equal relaxation times collapse a cycle of deformation. This gives the response restriction a specific prediction to test before measuring mission success. Appendix K gives additional mechanical tests for a rigid approximation.

### 4 From a whole body to a candidate atom

4.1 Make the undivided explanation competitive

The physical observer receives the frozen N = 8 cloud. It estimates a response by applying paired, small changes to susceptibility under a standardized broadcast. The experimenter can apply a local perturbation

6


<!-- Page 7 -->

that the mission controller cannot issue. The response is the difference in local activation at time .5, divided by the input difference scale and clipped to \[−1, 1\]. Record motion, force and work independently. Activation prediction alone cannot demonstrate mechanical reuse. Let G assign disjoint regions to a common list of roles and allow an arbitrary remainder. The empty description G0 leaves all matter unpartitioned. Select a description and predictor jointly,

(G, ˆ︁ Mˆ︂) ∈ arg minG,M {Lspec(G) + Lpred(Dselect | G, M, Dfit)}. (4.1)

An undivided field can win. If a shared physical law wins, ask whether it compresses a comparable independently fitted explanation, remains accurate, transports and survives a physical change. In parallel, apply the two geometry-blind observers of Appendix E.5. Preserve their outcomes even when no physical cut is retained. Use the same blinded procedure on neutral bodies and concealed calibration cases.

4.2 Recover a physical record

For each occurrence align the material coordinates by proper rotation, average corresponding positions and material coefficients, then lock a single template T ∗ . Record A ∗ = (T ∗ , K, F, Q, I,L, C). (4.2) Here K, F are the stable core and uncertain fringe, Q contains measured modes, I contains load-bearing patches, L is the response law and C records the range of validated contexts. Coordinates and scalar properties define the object. The other fields state what the tests support. The record includes mass and principal dimensions, inertial tensor, compliant modes, estimated pitch and axis where stable, time constants, observable response order, force and moment distributions, histories of work and composition residuals. Preserve the uncertainty in each field. A missing or moving interface must never be replaced by an arbitrary fixed port. Appendices F–H give estimators. A boundary supported by one proposed cut alone remains uncertain. Preserve near-optimal alternatives and repeat the fit after changing the packing stream. Two other primary routes hide geometry and propose boundaries by intervention response.

4.3 A limit on what a local law can establish

Let S be the union of all occurrences, V the full set of sites and α = |S|/|V |. Write eI for the mean clipped absolute error on I, with each term in \[0, 1\]. If two predictors agree on the remainder, then

eV (H) − eV (M) = α\[eS(H) − eS(M)\] ≤ α. (4.3)

This follows by splitting the sum. At two percent coverage even perfect local predictions cannot produce a five-point whole-body gain over a predictor that agrees elsewhere. We therefore score the physical observer prediction contrasts on the locked S for every model. Report the whole-body scores and α beside them. The selection score still prices all sites and the description itself. A small predictive region must also survive the mission intervention.

4.4 Information required to share a law

Proposition 5 (Why superiority to an untied fit is the wrong test). For shared linear predictors with or without exterior terms let FS denote the common-coefficient class and FU the same role regression with separate coefficients for each occurrence. For any fixed distribution and common integrable loss,

inf f∈FU Eℓ(f, Y ) ≤ inf f∈FS Eℓ(f, Y ). (4.4)

If the best conditional predictor is in FS, equality holds.

7


<!-- Page 8 -->

Proof. Replicate the shared coefficients in every block, including zeros for omitted exterior terms. This embeds every shared predictor in the untied class. A Bayes rule in the smaller class attains the lower bound in both.

As observations grow, a required positive gain against a consistent untied fit can exclude a perfectly repeated mechanism. A finite advantage may reflect variance reduction. Compare accuracy at a noninferiority margin and require a separate information saving. Use the same noninferiority logic for the flexible global controls. Require a signal relative to zero, a successful boundary intervention and physical transfer. Record superiority and equivalence separately where the interval permits them.

Reproducible length convention. Write n for number of sites, G for the ordered matched list and qM for the number of learned scalar coefficients. Round learned weights and intercepts to binary32 for prediction, computing the fit in double precision. The score is

LM = 8 + 1{G ̸= ∅}(2 + kr)⌈log2 (n + 1)⌉ + 32qM + ∑︁ d,i(ydi − yˆ︁di) 2 2σ 2 log 2 , σ = .05, (4.5)

q0 = 0, qwhole = n(n + 1), qsmooth = 25, qnonlinear = 65, qrank(d) = 2nd + n, (4.6) qA = r(r + 1) + qR, qC = r(r + 4) + qR, qU = kr(r + 4) + qR, qR = 251{kr < n}. (4.7)

Use a fixed eight-bit tag for model and rank. The ordered sites encode both membership and correspondence. Shared and untied fits on a given cut pay identical mapping cost. The nonlinear features below are fixed elements of the common decoder. The last term is a Gaussian residual score in bits up to common constants, including any common measurement precision. Spatial correlation makes the score a model-dependent description criterion. No literal compressor, independent-residual likelihood test or parameter-free intrinsic complexity is claimed. Test quantization and σ = .025, .10 in separate development audits. The fixed convention, rather than adjusting a price after seeing the answer, makes the comparison reproducible. With M the winning shared model, U the independently fitted model on the same roles, define ∆L = LU − LM on selection data. The required saving is strictly greater than 64 bits. If the selection squared errors are equal, shared exterior coefficients save exactly 32(k − 1)r(r + 4) bits. If they differ, sharing survives the price test precisely when

SSEM − SSEU < 2σ 2 log 2 \[32(qU − qM) − 64\]. (4.8)

The saving is a deterministic eligibility rule on development data. Independent confirmation tests accuracy, transfer and the cut. It does not turn the observed number of bits into a population estimate.

4.5 Does the observer impose a preferred size?

For the physical route use bins b = ⌊log2 r⌋ with 4 ≤ r ≤ ⌊n/2⌋. The previous global cubic work quota ∑︁ r 3 ≤ 32 · 106 excluded any single candidate with r > 317. Such a quota would confound physical scale with compute. Use independent quotas per bin and log censored bins, failed registrations, unexamined pairs and coverage. Bins index search effort. Physical support diameter, mass and shape characterize the recovered scale. At each anchor add nearest-site sets of sizes 2 b and ⌊n/2⌋ when admissible. Combine them with all threshold components from Appendix E. Group by exact cardinality. Sweep references in lexicographic order, interleaving cardinalities within a bin. Try up to 128 disjoint pair registrations per bin, stopping after six distinct matched sets. A match adds an entire unoccupied occurrence. No allowance is borrowed from another bin. These quotas define a finite search. A cap hit cannot support absence at that scale. For r ≤ 32 use the full assignment below. For larger supports take independent principal frames of centered coordinates and enumerate eight relative sign choices. Recursively split each ordered subset at its median along the widest reference coordinate, splitting its partner at the same rank along the

8


<!-- Page 9 -->

corresponding candidate coordinate. In leaves of size at most 32 use linear assignment with spatial cost in these frames divided by the reference radius plus .2 times normalized material distance. Combine leaf assignments and test every resulting full permutation by one proper rigid fit on the original sites. Choose the lowest full normalized RMS. No leaf has an independent rotation at acceptance. For leaf sizes si and q = 32 the cubic proxy obeys

∑︂ i s 3 i ≤ q 2∑︂ i si = q 2 r, Wsplit = O(r log2 r + q 2 r) (4.9)

per sign with recursive sorting. Repeated eigenvalues can make frame alignment unstable. Retain the alternate signs and audit randomized frames on development data. This procedure removes the single-assignment cubic ceiling. It neither guarantees optimal correspondence nor bounds the cost of fitting response models.

An atomicity spectrum. For each bin take the best shared candidate Mb by selection length and let L0 be the smallest length among the five unpartitioned predictor families, including all registered ranks. Report the signed relative saving and a physical coordinate

ℓb = mediana(2h + max i,j∈Sa ∥Xi − Xj∥), A(ℓb) = L0 − L(Mb) L0 , (4.10)

ℓV,b = (︃ 3rbvh 4π )︃1/3 , αb = kbrb n . (4.11)

Store the full set of diameters. ℓV,b is an equal-material sphere radius. Neither the field diameter nor the enclosing box fixes an atom diameter. Preserve negative values. Missing bins have no value. The spectrum is a selection statistic. For a validated spectrum define Avalid(ℓb) = A(ℓb) only for a candidate with independent predictive, cut and substitution evidence, leaving all others unverified. The primary family funds one frozen physical winner only. To confirm q scale winners in a follow-up, preregister all q before testing and allocate a new simultaneous family over scales and contrasts.

Identifying a scale. Define a development plateau Λε = {ℓb : A(ℓb) ≥ maxc A(ℓc) − ε} with ε = .01 among available bins. Require repeatable local maxima under repacking, rotation and matched material refinement before naming a preferred scale. For two resolutions define

βh = log(ℓ(h2)/ℓ(h1)) log(h2/h1) . (4.12)

A constant physical diameter has slope zero. A constant number of grains in geometrically similar regions has slope one. Unmatched material laws, a tied plateau or inconsistent peak matching leave this comparison unresolved. Compare separated peaks by nested replacement. Distinct maxima do not alone prove hierarchy. Report a flat or negative spectrum with its observed coverage.

### 5 Replacement, transfer and reconstruction

5.1 Which part of the original robot is necessary?

Evaluate three versions at the discovery tier N = 8. Use the intact system W, simultaneous replacement R of all proposed occurrences by the same T ∗ , and sham B with the same geometry and material histogram as R but independently shuffled material roles within each copy. Hold the original policy fixed. Feedback may compensate, so replay the original open-loop commands separately. Removing the occurrences and keeping only residual matter is a diagnostic for redundancy. An impossible edit is a physical limitation. An unreadable record is an evaluator fault.

9


<!-- Page 10 -->

The template must retain useful performance and outperform its sham. A spatially uniform template makes the material shuffle uninformative. In that case withhold this particular causal verdict and design a separate geometry experiment. Do not declare that the unit is absent. Check the same template at larger tiers without recomputing its coefficients. The primary physical replacement estimand concerns N = 8 only. Cross-tier occurrence and cross-tier construction are different claims.

5.2 Can the inferred law predict an unfamiliar neighbor?

Choose a legal layout with a different count from discovery before observing responses. Transfer the coefficients in role order and recompute exterior inputs from its geometry. No fitting is permitted. Score predictions under unused loads against a transported smooth field. This test is conditional on one new layout. A second assay varies the layout and asks when a pair description breaks down. For three regions let Y (S) denote the measured response when only regions in S receive a diagnostic perturbation. All matter remains present. The error made by predicting a triple from the baseline, singles and pairs is exactly

∆ABCY = Y (ABC) − Y (AB) − Y (AC) − Y (BC) + Y (A) + Y (B) + Y (C) − Y (∅). (5.1)

Pair forces can yield a nonzero third-order response through the motion they induce. A supported unit can therefore need a many-body composition law. Appendix G gives the withheld triple test and a bound relating local prediction errors to collective instability.

5.3 Can copies alone build a robot?

Keep T ∗ fixed at its original physical scale. Build C entirely from copies, with a changed count at every tier. Allow a limited search over placement and a new policy. No residual material or additional attachment device survives. Compare this system with the original E and also test it with the unadapted policy. The latter diagnoses controller dependence. Since both placement and policy may change, J(E) − J(C) measures the cost of the complete reconstruction procedure.

A separate adaptation question. Reverse the two work stations. Give U, which reuses T ∗ , and F, which can redesign the whole field, the same archive and adaptation budget. Let µ¯v be the mean of the sixteen rates on the relevant program. The utility contrast is µ¯U − µ¯F . Include the cost of discovering T ∗ separately. A positive utility contrast does not demonstrate that discovery has already paid for itself.

### 6 Convergence and the origin of repetition

6.1 Did independent searches find the same mechanism?

After every nomination is locked, compare T ∗ with the unit from the corresponding P run. Matching final capability alone cannot show convergence. Use three measurements on an independent development audit.

1. Shape and scale. Record mass and diameter ratios. Center each cloud and minimize symmetric mean squared nearest-neighbor distance over proper rotations. Normalize its square root by the larger diameter. Do this at physical size and again after unit-diameter normalization.

2. Response. In matched local frames apply the same admissible broadcast, loading direction and preload. Compare time series of force, motion and work in common units. Report normalized errors and alignment uncertainty. Do not rotate the answers independently for each input.

10


<!-- Page 11 -->

3. Interchangeability. Substitute the master from P at the poses of T ∗ in the reconstructed robot, then reverse the substitution in the engineered layout. Freeze each host policy. Record resource violations and collisions before scoring. Never resize a guest to rescue a failed transfer.

Fit orientation on geometry alone using 64 seeded initial rotations followed by alternating nearest-point assignment and proper rigid registration. Retain the best achieved residual and all symmetry ties. Compare with pairs from unrelated runs matched by mass and with N0 proposals. Similar shape with divergent work loops suggests different mechanisms. Similar response across different shapes supports functional convergence on the tested inputs. These comparisons are exploratory and cannot change the primary witness.

6.2 Why might repetition arise?

A useful fold can appear by accident. To isolate task selection, pair each E run with a neutral population N0 at the same representation, initial population and proposal budget. Give both the same variation opportunities. In the paired origin experiment replace reward-gradient mutations in both branches with isotropic coefficient perturbations of the same step bound. Randomize assignment of the two random streams within each pair. Use uniform parent choice and survival in N0, including the choice of the final feasible body. No performance-based filter may enter its lineage. Train a controller for that body after selection under the same final policy budget. Apply the blinded observer at generations 1, 8, 16 and 32 on development probes. Record the fraction of bodies with a plausible cut, predictive gain, stability and physical transfer. Keep every run in the denominator. Compare the full discovery event and a prediction-only event. The former can rise because task selection produces competent bodies even when the prevalence of repeated structure stays fixed.

pa(λ) = Pr{a run under (a, λ) passes the test}, ∆sel(λ) = pE(λ) − pN0 (λ). (6.1)

The probability includes optimization, selection, calibration policy and evaluation noise. New missions for one body leave the number of searches unchanged. Independent search pairs supply the observations for ∆sel.

First randomized extension. Cross two training curricula with two command slew limits. In the narrow curriculum sample one branch uniformly at the start of each run and keep it throughout training. In the broad curriculum balance both branches. Keep training episodes, tier mixture and evaluation sources matched. At each curriculum compare |u˙| ≤ 4 with |u˙| ≤ 8. Use the same test law across curricula and the assigned slew limit at evaluation. This estimates the effect of bandwidth throughout training and use. A separate common-cap replay diagnoses dependence on the test limit. For each independent seed block collect all four outcomes Adb for breadth d and bandwidth b. Report (A11 − A01) − (A10 − A00) averaged over blocks with its width-four uncertainty bound. Run the neutral comparison in each cell. Diversity may favor reuse or specialization. Vary scarcity, contact range, size and actuation separately in later runs. Six seeds per encoding give pilot estimates only.

6.3 Probability of emergence under resource and search limits

Let x = (H, e, d, b, ρR, B) index law, encoding, curriculum breadth, command slew, a multiplier of the three material caps, and an effort cutoff. Use ρR ∈ {.5, 1, 1.5} and checkpoints B ∈ {1, 8, 16, 32} generations as a separate extension. The base experiment fixes ρR = 1, full breadth, slew eight and generation 32. In the scarcity extension keep task dimensions and drive energy caps fixed. Freeze an independent audit and

11


<!-- Page 12 -->

record a nomination at each checkpoint without restarting evolution.

pj,a(x) = Pr ξ {complete evidence for Hj | x, a}, Patom(x) = p1,E(x), (6.2)

∆j (x) = Eξ\[Aj,E,ξ(x) − Aj,N0,ξ(x)\], (6.3) Djj′(x) = Pr(Aj = 1, Aj ′ = 0 | x) − Pr(Aj = 0, Aj ′ = 1 | x). (6.4)

The last statistic compares two forms on the same search. Record the full joint support, competence, conditional discovery among competent bodies and unconditional discovery. Conditioning on competence changes the selected population and need not estimate a causal effect. Keep an unresolved indicator U separate. With n searches the observed fraction lies in \[ ∑︁ A/n, ∑︁ (A + U)/n\]. A conservative interval for a paired difference subtracts opposite endpoints. The primary witness is the prespecified first radial E run under D. Each of the other four laws has equal standing in the factorial analysis of origin. No other cell replaces the primary witness. The paired E, N0 experiment disables reward gradients in both branches and is distinct from the unrestricted base training algorithm. For a future powered study choose mo origin contrasts, family error αo and detectable paired difference d0 before seed generation. For binary block differences use width two in the prospective power formula of Section 7, width four for the curriculum interaction and width eight for its difference across selection arms. Resample entire seed blocks for descriptive response curves. A prespecified secondary model is

logit Pr(Aj,a,ξ = 1 | x, uξ) = β0j + βj,H + γj,e + λj,a + θ ⊤ j (d, b, log ρR, log B, db) ⊤ (6.5)

+ δj,H1{a = E} + uξ, uξ ∼ N (0, σ2 j ). (6.6)

Use reference levels D, radial and N0. Estimate marginal rates by averaging the inverse link over the block distribution. Separate the three mechanisms of failure by tracking proposal availability, predictive success and interventional success along with the joint event. A change in the fitted probability can reflect detector sensitivity. Require matched blind calibration in every law and release raw rates before any model-based pooling. No phase transition or optimum scale is presumed.

### 7 Evidence and decision rules

7.1 Independent panels and simultaneous coverage

Freeze the first radial submissions from E, P, H as the primary comparison set. Use the remaining seeds and the second encoding to examine replication. Do not substitute a better seed. The following intervals condition on all nominations and fitted models. They quantify new-world and new-probe uncertainty for the locked systems.

Lemma 6 (A simultaneous bound for unequal blocks). For each of m specified contrasts let Di be independent across source blocks, supported in an interval of width ri, with deterministic nonnegative weights wi summing to one. For ˆ︁θ = ∑︁ i wiDi and θ = Eˆ︁θ a simultaneous two-sided radius at family error probability α is

ϵ = √︄ 1 2 log(2m/α) ∑︂ i w2 i r 2 i . (7.1)

Each contrast may have its own support widths, weights and panel. Correlation between contrasts is permitted.

Proof. For the centered log moment generating function of Di , its second derivative is the variance under an exponential tilt. The support is unchanged. Variance is bounded by the mean squared deviation from the interval midpoint, at most r 2 i /4. Two integrations give Ki(t) ≤ t 2 r 2 i /8. Independence and exponential Markov give an upper tail probability bounded by exp\[−2ϵ 2/( ∑︁ i w 2 i r 2 i )\] after minimizing over the exponential parameter. Apply the bound to the negative and sum over the fixed family.

12


<!-- Page 13 -->

Reserve m = 128 intervals at family error probability α = .05 for the prespecified radial, dilation comparison. Lock every target, contrast, intervention, seed family and normalization first. Let I(D) denote the simultaneous interval for ED. A signed margin passes if its lower endpoint is positive, fails if its upper endpoint is nonpositive and is unresolved otherwise. The allocation is

128 = 4 · 16 ⏞ ⏟⏟ ⏞ E,P,H,C + 2 · 16 ⏞ ⏟⏟ ⏞ P −E, P −H + 2 ⏞⏟⏟⏞ R−W, R−B + 1 ⏞⏟⏟⏞ U−F + 8 ⏞⏟⏟⏞ H1 prediction, cut (7.2)

+ 2 ⏞⏟⏟⏞ transfer + 4 ⏞⏟⏟⏞ exterior + 1 ⏞⏟⏟⏞ triple + 7 + 7 ⏞ ⏟⏟ ⏞ H2,H3 . (7.3)

The first 114 slots concern physical mechanisms and engineering. The final fourteen are reserved for the independent geometry-blind routes. Unavailable slots remain empty. Comparisons derived by deterministic endpoint arithmetic on these intervals require no additional allocation. Never extend conditional coverage across seeds, laws, new cuts or separately selected winners. Use 4,096 independent world blocks in each of sixteen strata. Reserve a separate N = 8 replacement panel with 512 blocks per sequence and disturbance cell, eight equal cells. Use four numerical executions for each mission version. For each discovery route reserve 512 fit, 512 selection, 16,384 confirmation and 16,384 transfer blocks. The triple assay has 4,096 independent layouts. Changed-count transfer under H1 is conditional on one locked layout. For H2, H3 transfer changes the host’s loading context. Keep these estimands separate. Repeated observations from a common source are averaged inside it. Within-source method comparisons use paired differences.

Resolution and power. For equal weights ϵ = r √︁ log(5120)/(2n). A binary rate has r = 1, an arbitrary difference of two such rates has r = 2. At 4,096 sources the two radii are about .0323 and .0646. At 16,384 they are .0161 and .0323, and at 65,536 about .0081 and .0161. The former 4,096-row probe schedule would need an observed gain above .1146 to support five points of superiority and could not demonstrate five-point noninferiority at an observed tie. The expanded schedule permits such a tie to pass noninferiority. Its observed gain threshold for superiority is about .0823. The 4,096-source physical sham still needs about .1146. These are analytic implications of the proposed limits. Use the unrounded radii for every decision. For power at least 1 − β at a true distance d > 0 from one threshold a sufficient size is

n ≥ r 2 2d 2 (︃√︂ log(2m/α) + √︂ log(1/β) )︃2 . (7.4)

This comes from adding the interval radius and the one-sided deviation bound. To guarantee power for an entire conjunction use a separate failure allocation over its required margins. No budget adjustment is permitted after accessing confirmation.

7.2 Separate decisions for discovery, equivalence and superiority

For a comparator H define DH = eS(H) − eS(M) and I(DH) = \[lH, uH\] on the locked union S. With ϵNI = .05 the shared response is noninferior when lH > −.05. Equivalence requires both lH > −.05 and uH < .05. Superiority by five points requires lH > .05. A noninferior fit can be too uncertain for equivalence. A strongly superior fit need not be equivalent. Use these as different statements about the same interval.

Physical prediction. Lock the best rank on selection. Let Hf contain the untied, whole, smooth, low-rank and nonlinear controls. Require a shared model selected independently, ∆L > 64 and a stable core. The eight original predictive margins and two transfer margins are

.10 − EeS(M), .05 + EDH (H ∈ Hf ), EDzero − .05, EDcut − .05, (7.5) .10 − Eenew(M), E\[enew(smooth) − enew(M)\] − .05. (7.6)

13


<!-- Page 14 -->

The last comparison asks specifically for a predictive benefit on a changed count. Also report transfer equivalence from the same endpoints. Report the full-body diagnostic separately. A stable contour with poor transfer is an identified feature of the original recording at best. The chosen criterion is intentionally stronger than the existence of a convenient compression.

An adequate undivided explanation. If the physical selector returns no shared nominee, lock the best unpartitioned predictor by selection score and reuse the otherwise vacant physical accuracy slot for .10 − EeV (H0). The choice occurs before confirmation. Mark whether the predictor also beats zero descriptively. A small absolute error on a silent body has little scientific content. Keep any winning untied description as a distinct alternative. This branch cannot claim irreducibility or veto the two blind routes.

Physical intervention. For H1 require the original host to satisfy J(E) > .70 and use the two paired tier-eight margins µ (8) R − µ (8) W + .075 > 0, µ (8) R − µ (8) B − .05 > 0. (7.7) Require calibrated detection, solver audits, independent transfer and an informative sham. The W, R, B contrasts are on the dedicated tier, even though competence uses all sixteen strata. The control tests material arrangement. A homogeneous mechanism can leave it unresolved. Report the local claim separately if the all-tier host is incompetent. No positive physical assertion follows from H2 or H3 alone. Conversely, their negative outcomes do not veto H1.

Coupling and higher order. In both original and transfer contexts record I(eA) and I(eA − eC) on the applicable sites. A lower difference endpoint above .03 supports an exterior effect. An upper endpoint at most .03 and an upper additive error bound below .10 support additive adequacy. Otherwise report uncertainty. Reserve the triple interval for the clipped residual in Appendix G and require its separate activity screen. Coupling, pairwise adequacy and material reuse are three decisions.

Sufficiency (RQ4). Require the reusable-unit finding and J(C) > .70. A common template that can replace a region but cannot build a competent whole is still reportable as an embedded mechanism. An intact system that fails the competence threshold leaves the full claim unresolved even if a probe result is interesting.

Engineering comparisons (RQ5). For a rate with simultaneous bounds \[ls, us\], the interval \[mins ls, mins us\] covers its worst stratum. Use the same construction on the paired differences to test uniform advantage of P over E by .05. Support noninferiority of P to H only when J(H) > .70 and the upper bound on maxs(µHs − µP s) is below .075. If H selects one type, this comparison measures the option to diversify. Evaluate a separately constrained mixed catalog with two types each carrying at least one eighth of active mass in a development diagnostic. Require µ¯U − µ¯F > .05 for the adaptation claim. A difference of minima and a minimum of paired differences answer different questions. To compare J(P) − J(E) subtract opposite endpoints of the two rate intervals. For example, if the two-stratum rates are (.80, .95) and (.90, .75), the first system has a five-point advantage in worst-case performance and a ten-point deficit in the first stratum. A uniform advantage would be false.

Origin (RQ6). Use a separate, prospectively sized family of independent search blocks. Report qualifying counts out of all six attempts per encoding in the pilot. If a qualify and u are unavailable, give \[a/6,(a + u)/6\] for the observed fraction. Do not assign the mission-level confidence bound to this fraction.

14


<!-- Page 15 -->

Faults and missing evidence. A failed policy, illegal placement, overrun of a physical budget or failure to reach a stage is a method failure. For an evaluator fault retry the same record with the same source under a fixed recovery rule. Bound unresolved binary outcomes by \[0, 1\] and paired differences by subtracting opposite endpoints before applying statistical radii. A missing required assay blocks the complete claim. Keep all ordinary numerical disagreements in the minimum in (2.1). No later run overwrites a nominal failure.

### 8 Feasibility, interpretation and release

8.1 Stage the computation before committing to a full study

First validate isolated interactions, a powered contact and one complete mission with both solvers. Next run the observer against concealed controls, check the feasibility of the task family and measure actual cost per point step, pair evaluation and controller update. Freeze any revisions before starting the confirmatory study. The first feasibility pilot should establish whether useful motion is possible under the scalar broadcast. A motionless population teaches little about modularity. A full matched set includes E, P, H, C on the original program and U, F on the reversed program. Its mission count including a separate three-version replacement panel is

16 · 4096 · 6 · 4 + 4096 · 3 · 4 = 1,622,016. (8.1)

Twelve complete sets for one law would request 19,464,192 mission executions. A fully populated five-law matrix would request 97,320,960 such executions. These are design counts before search, diagnostics, neutral experiments, changed-law studies, training, independent probes or adjudication. A missing template cancels dependent assays and leaves their reason in the record. Pilot costs and termination counts must accompany any production estimate.

Finite work. At fixed development checkpoints report the best validation score against cumulative work. For a predeclared work unit and target q record the first checkpoint Ba(q) at which the validation score reaches q. Report censored targets, the fraction reaching each target and the ratio BE(q)/BP (q) when both are observed. Charge failed attempts. Keep wall time, solver operations and training counts separate. Evaluate common cutoffs selected independently of performance. Development hitting times cannot certify hidden-world ability.

8.2 The record that would settle a run

Publish the frozen clouds in physical units, controller weights, budget ledgers, acceptance logs, source splits and independent solver checks. For a supported candidate release its coordinates, inertia, role correspondence, boundary alternatives, mode spectra, force and work maps, contact orientations, count rules and predicted responses. Supply independent replay of a substitution, a sham, a changed layout and a failure when available. Choose the lowest eligible source index for each illustration. Never let a representative trajectory determine a rate.

Interpretation. If P succeeds and E produces no transferable region, repetition may be a useful search constraint. If E succeeds with a distributed response, the missions admit a solution outside the tested local descriptions. If a unit transfers but the boundary moves, publish the law with uncertain spatial support. If independent searches converge in form, response and substitution, report the tested range of convergence. None of these outcomes proves that all capable robots share a unique primitive.

15


<!-- Page 16 -->

Conclusion. The decisive experiment changes the neighbors of a proposed mechanism while holding its specification fixed. A successful prediction and a physical transplant would establish local reuse on the tested domain. Rebuilding a competent robot from the same template would establish a stronger result. Only independent changes to the conditions of search can explain why the unit appeared.

### A What the optimizer is allowed to write

A.1 An unpartitioned initial condition

Take l0 = .25 m, m0 = .50 kg, g0 = 9.81 m/s2 as a reporting convention. Use t0 = √︁ l0/g0, F0 = m0g0, E0 = F0l0 and P0 = E0/t0. The main equations use dimensionless quantities. The world, payload and clocks are independent of candidate scale. There are no measured material constants in this proposal. The complete robot is an unordered finite measure

dh = ∑︂n i=1 vhδ(Xi,ci) , vh = 4 3 πh3 , ci = (bi , χi , ηi , κi), Xi ∈ R 3 . (A.1)

Xi is a rest position. bi sets short-range affinity, χi the local susceptibility to one broadcast, ηi a response time coefficient and κi the cost of departing from the relaxed material state. The field may also leave a region empty. A point carries no host, joint, angle, axis, normal, address, attachment label or list of partners. All points have inertial mass mi = ρvh and spin inertia Ii = 2mih 2/5. Fix ρ = 8 in every primary comparison. The elements represent coarse interacting particles. Their interaction shell can change while their inertial core remains fixed. For the reference resolution let h = .025 in length units. Use bi , χi ∈ \[0, 1\], ηi ∈ \[.25, 4\], κi ∈ \[.5, 2\]. All response coefficients are scalar. An active patch oriented at 37◦ must be produced by the arrangement of matter. There is no orientation argument in the broadcast law. All scalar fields are immutable except the dynamical state defined below. Any imperfection imposed by the evaluator is a known distribution with hidden realizations.

A.2 Parameterizing matter without a template

For the unrestricted field let N ∈ {8, 16, 32, 64}, LN = (N/8)1/3 and tN = log2 (N/8)/3. Take a launch cube of side 4LN above a level floor and a freely oriented ellipsoid within it. Let D ∈ \[.18, 3.8\] be its largest diameter in units of LN , and the other two diameters independent fractions in \[.1, 1\] of this size. The ellipsoid is a support bound. Reject material clipped at its boundary. A global translation, proper rotation and the support parameters are genes. Axes of the bounding volume carry no physical force. Disclose the ratio of actual occupied diameter to the limit and rerun the development comparison with a box and a doubled launch area. Map the ellipsoid to a unit ball with coordinate q. A vector field F(q, tN ) ∈ R 5 defines all matter in

one evaluation. Its first component specifies occupancy by F0 ≥ 0. Map components one through four into the material intervals by the logistic function. Use the same coefficients at every tier. Let coefficients be affine functions of tN with a separately charged slope and intercept. There is no block for a new tier. Both extrapolation and failure on a larger budget are possible.

F (a) (q, t) = a0(t) + ∑︂ M

ℓ=1 aℓ(t)(1 − rℓ) 4 +(4rℓ + 1), rℓ = ∥q − qℓ∥ /wℓ , (A.2)

F (b) (q, t) = ∑︂ ℓ∈vertices(τ(q)) λℓ(q)aℓ(t), ∑︂ ℓ λℓ(q) = 1. (A.3)

The first representation has mutable irregular radial supports. For the second, tetrahedralize irregular sites with a fixed enclosing cube and use barycentric coordinates in the containing tetrahedron τ . Include

16


<!-- Page 17 -->

and price the eight cage vertices. No toroidal wrap, translated stencil of design coefficients, repeating unit cell, reflection tying or duplication mutation is available. A tetrahedron only interpolates values. The material solver never sees its edges. Insertion, deletion and motion of an interpolation site are allowed. Align neither field representation to the direction of travel. Evaluate the first basis after transforming coordinates and evaluating coefficient slopes.

Sampling. Draw candidate centers in occupied volume in random order with initial exclusion 1.6h and final exclusion 2h. For a deterministic decoder, commit the proposal stream and orientation with the design. Estimate volume by a fixed 2 18 point uniform integration panel over the support. Request ⌊.50V /v ˆ︁ h⌋ sites. To permit densification start at radius .8h, increase in 32 equal increments and project pair overlaps symmetrically after each increment. After each sweep project centers outside the occupied set onto the nearest admissible location. Cap each increment at 500 sweeps and reject unfinished overlaps above 10−10. Report packing rejection as a selection pressure. Record positions, integrals and the independent integration error audit. Hold the realized cloud fixed throughout confirmation. A separate repacking audit changes only the sampling stream and orientation. No test requires a connected initial body.

Global constraints. Require at least eight sites for the whole body at reference resolution. Enforce

∑︂ i mi ≤ 1.15N, ∑︂ i vhχ 2 i ≤ .035N, ∑︂ i vhb 2 i ≤ .065N, (A.4)

Eavailable = 120N, Pavailable = 20N. (A.5)

All sums are taken exactly once over the decoded cloud. Increasing matter in one location consumes potential resources everywhere else. The number of connected components does not enter. The diameter of a putative atom will be measurable only after inference.

A.3 Launch and information restrictions

The support and launch transform are frozen before test access. Place the lowest point with its core clear of the floor by .1h, satisfying the launch cube and jitter margins. The scene may support the instrument on its tray. No rack, scaffold, initial grasp, preloaded external restraint or attachment command is supplied. All velocities, spins and internal activations start at zero. Internal attractions may exist at launch. Set the lowest floor height at zero gravitational potential and debit initial elevation, elastic preload if any and irreversible use of binding energy as specified below. Apply a common rigid launch perturbation to the entire body. Draw translation uniformly in the ball of radius .05h and rotation about a uniform axis with angle uniform in \[−.005, .005\] rad. Condition the pair on valid clearance. A method that offers no admissible launch fails that tier. There is no repositioning once the clock starts. Initial orientation is part of the frozen placement rule. The task scene cannot guide it. An external observer supplies a delayed public instruction, visible goal and instrument poses, an overhead depth image of the revealed region and the net normal load on a task target. Sample two fixed calibrated cameras of 96 by 96 pixels, one overhead and one oblique, masked at unopened partitions and occluded by the first visible surface. Use a fixed projection of the public scene bounds, quantize lengths to .005, and sample at period .01t0. Use only the delayed aggregate outcome of contact. No internal coordinates, site identity, inferred mode, true hidden field or material point velocities are returned. The policy can remember its own commands and elapsed time. The observer is an explicit shared simulation resource. This experiment does not test self-contained sensor design.

17


<!-- Page 18 -->

### B Local dynamics without permanent neighbors

B.1 State and conservative interaction

For each point evolve xi , vi , ωi , zi with scalar internal variable −1 ≤ zi ≤ 1. Define ri = h exp(λzi), λ = .12. This radius changes the range of interaction. The forces determine the displacement in world coordinates. Use dij = ∥xj − xi∥, sij = ri + rj , q = dij/sij and a finite cohesive reach δ = .20. Write

A(q) = 1 2 \[1/q − 1\]2 +, B(q) = { 1, q ≤ 1, (1 − ((q − 1)/δ) 2 ) 2 , 1 < q < 1 + δ, 0, q ≥ 1 + δ, (B.1)

Uij = Kh3A(q) − Γh 2 bibjB(q), W(z) = ∑︂ i vhκiz 2 i /2, U = W + ∑︂ i<j Uij . (B.2)

Propose K = 2 · 104 and Γ = .25 for the reference resolution. Compression costs energy. A narrow attractive well is available to every pair according to the same affinity law. With n = (xj − xi)/dij the conservative force on i is f c ij = (∂Uij/∂dij )n, and that on j is its negative. In the attractive transition the force on i points toward j. Below the rest separation it points away. Both energy and its first derivative match at the two cutoffs. The unordered sum covers the entire material cloud. Construct a neighbor list only as an acceleration structure. Include every potentially interacting pair and rebuild before relative displacement or swelling consumes the buffer. Neither age nor copy membership appears in Uij . No contact is promoted to an unbreakable edge. A pair can form, break, change neighbor and form again. Where dij approaches zero the energy diverges. Treat a numerical core separation below 1.4h as a resolution fault requiring refinement. Reject interpenetrating trajectories. What this assumption buys and costs. This substrate supplies an isotropic source of dilation and short range adhesion. It does not supply bending, ratcheting, rolling, directional adhesion or a distinguished place to connect. Those would have to emerge collectively. It may favor granular aggregates and exclude useful electromagnetic, fluid or chemically driven mechanisms. Vary the microscopic law to assess this bias.

B.2 Friction, spin and the work of a contact

Let cij = xi + (ri/sij )(xj −xi) be a shared contact point. Define the velocity difference of the two material surfaces there,

w = vj + ωj × (cij − xj ) − vi − ωi × (cij − xi), (B.3)

wn = n ⊤w, wt = w − wnn, Nij = Kh3 \[−A ′ (q)\]/sij . (B.4)

For q < 1 apply the following force on i, its negative on j, and the corresponding moments about both centers, f d ij = cn\[−wn\]+(−n) + µNij wt √︂ ∥wt∥ 2 + ϵ 2 , cn = .5h 2√︁ ρK, ϵ = .005. (B.5)

Outside compression set f d ij = 0. Use µ = .65 for internal material contact and the world coefficient on scenery. A contact transmits no prescribed free couple. Integrate

miv˙i = mig + ∑︂ j̸=i (f c ij + f d ij ) + f env i , Iiω˙ i = ∑︂ j̸=i (cij − xi) × f d ij + Menv i . (B.6)

Here and below quantities on unordered pairs are evaluated once and scattered with opposite signs. Use the analogous point–surface normal compression potential with q equal to signed center distance divided

18


<!-- Page 19 -->

by ri and zero affinity for external fixtures. Apply equal reactions and moments to movable scene objects. Rigid goal objects are part of the task, never available as internal building blocks. Record actuator work done by moving targets separately.

Proposition 7 (No free internal thrust or contact power). With no external forces, moments or contacts, internal interactions preserve total linear and angular momentum, including spin. The dissipative power of an active pair is

−f d ij · w = −cn\[−wn\] 2 + − µNij ∥wt∥ 2 √︂ ∥wt∥ 2 + ϵ 2 ≤ 0. (B.7)

Proof. Forces cancel in pairs. The conservative pair is central. The sum of orbital and spin moments from the dissipative forces is cij × f d ij − cij × f d ij = 0. Evaluate the two surface velocities at the same cij and sum their powers. The difference is −w by definition.

Changing a radius inside a free cloud can rearrange its mass and change its orientation. It cannot move the center of mass away from its ballistic path. A simulator that violates this test can reward artificial locomotion. Applying tangential force at particle centers without spin would introduce a spurious internal torque.

B.3 One scalar command and local energy conversion

Let U include U, all conservative scene-contact energies, potential energy of gravity and any explicitly driven boundary potential. The local generalized drive is pi = vhχiγiu(t) with |u| ≤ 1 and |u˙| ≤ 8 in reference units. The world fixes γi and disturbances. At each point use a projected gradient flow

vhηiz˙i + ∂ziU + N\[−1,1\](zi) ∋ pi . (B.8)

Here NC(z) = {b : b(y − z) ≤ 0 ∀y ∈ C} for z ∈ C. Equivalently, take the unconstrained rate (pi − ∂ziU)/(vhηi) and suppress outward motion at saturation. For an interior pair,

∂ziUij = −λ ri sij q (︂ Kh3A ′ (q) − Γh 2 bibjB ′ (q) )︂ . (B.9)

Compute the analogous term for contacts with walls and objects. This term is essential. A compressed material element must do work to expand. Prescribing ri(t) independently of the forces would give the controller an unpriced actuator. The scalar source can inject energy but no net linear or angular momentum. The same signal reaches all points at once. Making the drive uniform removes the ability to use a matrix of independent force commands as a concealed mechanism.

Theorem 8 (Power balance with a responsive medium). Let E = ∑︁ i (mi ∥vi∥ 2 + Ii ∥ωi∥ 2 )/2 + U plus kinetic energy of movable scene objects. Let Pext collect explicit boundary work including ∂tU and any nonconservative external input. Let Dc be the dissipated contact power, including scenery. Along a regular solution, E˙ = ∑︂ i piz˙i + Pext − ∑︂ i vhηiz˙ 2 i − Dc. (B.10)

Proof. Differentiate the kinetic and potential terms. Conservative translational and rotational forces cancel the corresponding potential derivatives. Proposition 7 gives the remaining contact power. Multiply (B.8) by z˙i and sum. The reaction of the interval has zero work almost everywhere, including a sustained saturated state. Substitute for the remaining internal-variable derivatives. Moving boundaries must be counted once, with their reaction work assigned to the imposed motion.

19


<!-- Page 20 -->

Charging the candidate. The signed power in (B.10) is a physical identity. The performance ledger charges positive power without credit for local absorption. Write Ubind = − ∑︁ i<j Γh 2 bibjB(qij ), A0 for positive initial elastic, internal and gravitational energy of the candidate above the floor, and

Ppaid(t) = .1 + .02u 2∑︂ i vhχ 2 i + ∑︂ i \[piz˙i \]+/.8, (B.11)

Epaid(t) = A0 + ∫︂ t 0 Ppaid(τ )dτ + max 0≤v≤t \[Ubind(0) − Ubind(v)\]+. (B.12)

Charge all material and include a charge for net drive work supplied by moving fixtures, ∫︁ t 0 \[Pfixture\]+dτ , in Epaid without double-counting it in the dynamics. The running maximum prevents a one-time release of binding energy from constituting an unlimited free battery. Track kinetic energy and losses after every stage. A start that already exceeds the allowance is invalid. Exceeding either cap during the mission fails it. The policy sees remaining allowance, never future fixture work.

### C A hidden distribution over mission programs

Task definitions independent of morphology. Draw a program first, a scene second and a disturbance process third. A program is a temporal expression over observable events. It specifies what must happen to the environment. It may not refer to a wheel, leg, number of joints, chosen topology or planning algorithm. Denote the finite primitive alphabet by A = {Carry, Reach,Track,Turn, Place, Return}. Let Seq require ordered completion, And simultaneous maintenance over an interval and Until preservation of a predicate until a second event occurs. The primary mission grammar is

M = Seq(P1, P2, P3, P4), (C.1) P1 = Carry(o, B1), P2 ∈ {Reach(p),Track(F)}, (C.2) P3 ∈ {And(Track(F ′ ),Turn(u)),Until(Track(F ′ ), Place(o ′ , B2))}, (C.3) P4 = Return(o, B0). (C.4)

The experiment balances a hidden binary assignment to P2 before launch. The composition stratum then determines P3 from that bit. Reveal P1 initially and Pj+1 only upon completion of Pj . The visible scene behind the next partition is masked. Hidden variables are committed before the method acts. A hidden variable may be inferred from legitimate visible effects. No event is selected by looking at the current method’s weakness.

Task semantics. The instrument o begins supported in the launch tray. Carry requires its center inside B1 and speed below .05 for one continuous time unit. Require tilt below π/6 during transport. Permitted supports are the tray, the robot and station surfaces. Free flight exceeding .20, an impact above the declared instrument impulse limit, or leaving the permitted volume fails the mission. Reach requires touching three ordered target spheres through a partition aperture using any part of the candidate material. Require a dwell of .5 on each target without contact with forbidden partition faces. Track requires following the normal load on a moving target with windowed RMS error at most .10Fref, peak at most 1.40Fref and no separation lasting more than .10. Start acquisition when the policy declares contact readiness, once per tracking stage. Supply one unit for acquisition, then score the next five units. Use the entire scored interval for RMS. Turn requires rotating a constrained handle by π/2 within .05 rad, with final rate below .05. Place requires moving a second item o ′ at least one unit into B2 and releasing it for one unit. In the concurrent clause the handle must be turned while tracking is active. In the until clause maintain tracking through release and the dwell, for at least five units, extending the scored interval as needed. Return requires the original instrument in B0 with the Carry terminal criteria. The instrument impulse limit is 2mo in the reference units over .05, with all simultaneous contacts summed by vector

20


<!-- Page 21 -->

before taking the norm. Fix deadlines of (60, 30, 50, 70)t0 relative to each stage start, including time spent coming together or separating. Time cannot be banked from one stage to another. For a signed predicate margin b(X), implement GI b = inft∈I b(Xt) and FI b = supt∈I b(Xt). For deadline T and dwell d, terminal entry has robustness

ρenter = sup t∈\[0,T −d\] inf u∈\[t,t+d\] b(Xu), ρb Until c = sup t∈\[0,T\] min{c(Xt), inf 0≤u<t b(Xu)}. (C.5)

Use normalized physical margins, separate irreversible-event flags and interpolation at predicate crossings. A positive mean tracking score cannot compensate for an instrument drop. Score the entire mission by Y = ∏︁4 j=1 Yj where an unreached stage is a failure for this product. For diagnosis report the conditional survival decomposition Pr(Y = 1) = ∏︁ j Pr(Yj = 1 | Y1 = · · · = Yj−1 = 1). A condition with no survivors has undefined subsequent conditional rates. Never treat survivors from different methods as exchangeable subpopulations.

C.1 World construction and the 16 test conditions

Held-out combinations and scales. Define each test condition, or stratum, by s = (c, m, p, b) ∈ {0, 1} 4 . Assign target weight 1/16 to each. The branch bit b = 0 specifies Reach and b = 1 specifies Track at stage two. The bit b ⊕ c specifies Turn for zero and Place for one at stage three. Both require simultaneous force tracking. Thus each task sequence receives its own decision at each scale and disturbance law. A system that always succeeds on Reach and succeeds on only half of Track missions would average 75 percent under equal branch weights. Such a system fails the competence test. Within each source world draw independent continuous coordinates uniformly on the stated intervals unless coupled below. Allocate an equal number of independent source seeds to all 16 strata before generating any scenes. All numbers are proposed design choices to freeze before test access.

1. c controls task composition. For c = 0, pair Reach with Track–Turn or Track with Track–Place. For c = 1 exchange these pairings. The two individual branches remain marginally balanced and the second branch is fixed by the first and the hidden stratum. The evaluator withholds the stratum label. A policy may infer individual factors from its observations. Development permits only c = 0 pairs, plus isolated primitives and single-stage scenes of every type.

2. m controls scale. For m = 0, draw N uniformly from {8, 16}. For m = 1, draw it from {32, 64}. Set LN = (N/8)1/3 . Scale the route bend radius, aperture height and target depth by LN and object mass by L 2 N . Preserve gravity, material laws and local interaction length. No large-tier missions are available in training. Freeze the tier-conditioned field and policy before the test draw.

3. p controls joint disturbance statistics. For p = 0 draw world friction µ ∼ U\[.55, .95\], observation delay d/t0 ∼ U\[0, .02\] and broadcast efficacy γ ∼ U\[.92, 1.02\] independently. For p = 1 draw one w ∼ U\[0, 1\] and use µ = .55 + .40w, d/t0 = .02(1 − w) and γ = .92 + .10w. Each marginal is identical, while difficult values occur together. Delay all policy observations by interpolation with a timestamp. Use initial readings for prehistory. Each point has a fixed independent response multiplier in \[.99, 1.01\] sampled uniformly at launch. Couple these draws by spatially sorted initial records with independent tie indices and store them before any permutation audit.

At stage three impose a 25 percent efficacy loss for eight time units in a moving spatial band. Use the launch-to-final-station horizontal direction e and project all candidate positions onto it at stage onset. Center the band at the mass median and give it initial width .4LN . Translate it at .05 units per time in direction e. Use a smooth cosine taper from full loss at the center to zero at the edges. Choose the median from present matter without using labels. The imposed multiplier enters pi and its work charge at the same instant. A lateral disturbance occurs uniformly between 25 and 75 percent of the third deadline if the stage is still active. Give every point a common velocity increment of magnitude .15 perpendicular to

21


<!-- Page 22 -->

e with random sign. Record the externally supplied impulse and kinetic energy change explicitly. Apply the same exogenous draws across conditions. Log whether a stage ended before the second disturbance.

Continuous geometry. Use a navigable corridor with three successive straight sections of lengths LN U\[2, 3\], turning angles drawn independently from {−π/3, π/3} and width LN U\[1.8, 2.4\]. Add an uphill section of slope U\[0, .20\] radians and a transverse sill of height U\[.05, .25\]. A station at the far end contains an aperture of width U\[.55, .90\], center height LN U\[.65, 1.2\] and ordered targets at depths LN U\[.3, .8\]. Offset the three targets laterally by (−.12, 0, .12). The next station is a further 2LN away. Draw the moving surface amplitude from \[.02, .10\], frequency from \[.10, .60\] cycles per time unit, and phase uniformly on \[0, 2π). Use reference forces in \[1, 3\], compliant surface stiffness in \[150, 300\] and damping in \[3, 6\]. Place the handle or second object LN U\[.6, 1.2\] laterally from the contact patch. Draw instrument mass from L 2 N U\[.25, .50\] and the second object mass from L 2 N U\[.10, .25\]. Give every station an open maneuvering region of side 4LN . Mark the lower face of each target patch as an allowed contact region and other barrier surfaces as forbidden where specified. Position goal boxes of side .8LN on unobstructed tray surfaces. Every stream must supply the same units and coordinate conventions.

Eligibility and infeasible tasks. The world generator rejects invalid geometry, overlapping initial objects, missing supports, disconnected free space even for an idealized point path, inconsistent predicates and goal volumes smaller than the designated objects. Apply these geometry checks before assigning methods. Reject the entire scene if required stations or the return passage are occluded by construction. Save rejection reasons and the resulting conditional distribution. Do not discard an eligible world because all robots failed. An all-method failure can mean excessive difficulty, an inadequate search budget, a numerical defect or true infeasibility. A secondary witness subset may include an independently recorded successful policy. Never use witness availability to select the primary denominator. Selection bias from feasibility screening. If source worlds have law Q and an oracle finds a witness with conditional probability w(z), the accepted law is Qw(dz) = w(z)Q(dz)/EQw. For any binary success variable Y , EQw Y − EQY = CovQ(Y, w) EQw . (C.6)

Thus an oracle that preferentially solves wheeled scenes can bias the measured coverage of wheeled designs even when its solutions are never disclosed. Pair every method on identical source blocks and report oracle-conditioned performance as a separate estimand. A task generator constructed by first choosing a robot and then retaining its successes would answer a different question.

Remaining scene conventions. Put the launch, first and second stations on the route centerline. The maneuvering regions are unobstructed floor space only. No reassembly takes place there except through the material dynamics. Model the instrument as a rigid box with sides .30, .20, .16 and an upward reference normal. Use a sphere of radius .12 for the second object, target spheres of radius .045, a handle with lever length .20, viscous rotational resistance .10 and a moving circular pad of radius .25. Use a sinusoidal prescribed pad displacement normal to the work surface, measured from its nominal unloaded position. The contact patch acts through the declared compliant element with unilateral reaction. Average the normal force over a trailing window of .05 in both evaluations. Verify all initial supports, no rejected object overlaps and a permitted swept volume for the fixture. Charge the fixture work to the material ledger. Keep the handle and targets fixed to the scene except for their declared degrees of freedom. A strict challenge is intentional. Easier development curricula may begin with isolated tasks, shorter paths and lighter loads. Freeze the distribution and terminal criteria above for every confirmatory block. No deadline or target will be adjusted to produce a success after results are known.

22


<!-- Page 23 -->

### D The search procedure

D.1 A controller with no mechanical address space

The policy receives only the shared observations, the current instruction, budget tier and its own memory. The proposed controller uses three stride-two convolution layers with 16, 32 and 64 channels, a pooled 128-dimensional scene embedding, a recurrent state of width 128 and one scalar output. At time tk sample ξk ∼ N (ℓθ(Hk), .152 ) during training and take the mean at evaluation. Use

uk+1 = clip\[−1,1\] (︁ uk + 8∆ttanh ξk )︁ , u0 = 0. (D.1)

Interpolate linearly between ticks. The reference controller can encode timing and frequency but cannot choose an element to push. An acquisition declaration uses the observed target force crossing a fixed policy-selected fraction of the target, once per tracking stage. This is a scoring event with no mechanical effect. The camera and feedback law are shared across search conditions. For optimization only, assign each completed or terminated episode a bounded return

R = .60Y + .20 ∑︁4 j=1 Yj 4 + .15 ∑︁4 j=1 pj 4 + .05Y \[1 − Epaid/(120N)\]+. (D.2)

pj is the best attained fraction of ordered task predicates, with fractional dwell credit and zero for unreached stages. For a transport stage use the clipped fraction of the required path traversed by the instrument along the corridor centerline. For force tracking use the fraction of required scoring time sustained before the first criterion violation. For a concurrent objective take the minimum progress. An invalid candidate or numerical exploit receives no learning credit. Partial progress does not enter the test indicator. If all candidates have zero validation completion, report the best partial behavior for diagnosis and mark selection of a general mechanism unresolved.

D.2 Joint search over matter and policies

A feasible whole field has no fixed number of parameters. Reject a design only for a demonstrated budget violation, invalid initial state, malformed record or numerical nonresolution under the recovery policy. A soft objective for screening uses the four development groups g defined by N ∈ {8, 16} and branch bit b ∈ {0, 1}, always with c = p = 0. For mean returns Rg use

Jβ = − 1 β log ( 1 4 ∑︂ 4

g=1 e −βRg )

, min g Rg ≤ Jβ ≤ min g Rg + log 4 β . (D.3)

The inequalities follow by keeping the largest summand for the upper bound and bounding every summand by the largest for the lower bound. Increase β from 4 to 32 over the search. Use the unsmoothed worst group score for final selection. No score term rewards rigidity, number of pieces, periodicity, geometric symmetry, similarity to a conventional joint or ease of explanation.

Initial generation. Use six independent searches per field representation and physical law in each base arm. Each has 48 candidates per generation and 32 generations. For the whole-field arm the first generation samples log D uniformly, field counts between 8 and 64 and independent zero-mean Gaussian amplitudes with variance 1/M. Draw the occupancy threshold to target filled volume fractions in \[.08, .80\]. For the radial representation draw centers uniformly in the proposal volume and radii log-uniformly from 3h to its diameter. Apply a random global rotation, decode, then check mass and launch feasibility. Allow 64 attempts per slot and report every rejection. An unused slot does not carry forward. No initial field is shaped around a bearing, planar linkage, limb or port pattern.

23


<!-- Page 24 -->

Variation. The moves below specify task-selected whole fields. For neutral search replace the last move by an isotropic coefficient step, use uniform parent selection and uniform promotion at every round, and choose the final feasible field uniformly. Use the catalog moves in Section 3 for P, H with the same population schedule. At each later generation sample 12 fresh proposals. Draw 36 parents from the preceding archive by tournaments of size three using Jβ, breaking ties by lower energy then immutable index. Retain one quarter of those parent choices from uniformly sampled occupied bins for material fraction and rest diameter. Do not bin by a guessed mechanism class. Sample one of the following operations with equal probability.

1. Insert or delete a basis function, or change its center, support width or nodal value. A threshold crossing may change connectivity. No test requires preserving the former component count.

2. Locally raise or lower matter occupancy. Re-decode a physical neighborhood at least 3h across. Recompute all point counts and budgets.

3. Alter a response field in a randomly supported neighborhood. Keep the spatial support fixed for this operation. Regenerate b, χ, η, κ and the resource integrals.

4. Change global scale or aspect ratio. Scale the field while leaving physical interaction length and world fixed.

5. Perturb the global support transform or dependence of field coefficients on tier. Regenerate the whole initial condition and check each tier.

6. Use a continuous update in material coefficients supported by paired simulated returns. Reject an invalid step and record the failure. Only continuous field parameters are eligible for this operation.

Use a zero-mean Gaussian step of standard deviation .08 of the permitted interval for bounded continuous genes and .1 in log space for scale. Cap the generator at 256 terms per scalar field and a common 2 18 bits for the quantized design and placement code. Store all coefficients and seeds. The representation cap and the physical material budget are distinct constraints.

A derivative that remains meaningful at a topology change. In a fixed coefficient chart q let F(q) be the bounded expected return of the complete decoder and a fixed training procedure, including a value of zero on invalid proposals. With ϵ ∼ N (0, I) define Fσ(q) = EϵF(q + σϵ). Then

∇Fσ(q) = Eϵ \[︃ F(q + σϵ) − F(q − σϵ) 2σ ϵ \]︃ . (D.4)

Differentiate the Gaussian convolution, whose kernel derivative is integrable against a bounded F, then reflect the negative perturbation. No differentiability of the decoded geometry is needed. The gradient belongs to the smoothed objective. Use four paired directions, σ = .04 in normalized coordinates and a step of norm at most .05. Share exogenous world seeds in each pair. Debit every query to the candidate budget. A smoothed optimum need not optimize the original threshold. Re-evaluate it after decoding.

Controller adaptation. Given a frozen matter proposal, update the policy by the likelihood-ratio estimate

gˆ︁ = 1 m ∑︂m j=1 ∑︂ k∈j (Rj − ˆ︁b(Hjk))∇θ log pθ(ξjk | Hjk). (D.5)

The baseline predicts the return from prior histories and is held fixed during the update. Use batches of eight episodes, gradient clipping at unit norm and an adaptive moment optimizer with step 3 · 10−4 , moment coefficients .9, .999 and denominator offset 10−8 . A controller may inherit weights only from its own parent during screening. All finalists are retrained from scratch. At test there is no cross-world memory, online search over matter, or permission to tune the physical law.

24


<!-- Page 25 -->

D.3 Preserving a fair comparison under finite work

Each generation gives each feasible proposal 32 training episodes and four ranking worlds per group. For the continuous update exchange up to 16 training episodes for its eight paired proposal evaluations on two matched worlds each. Promote nine leaders and three random survivors for 128 additional episodes and 16 new ranking worlds per group. Promote three leaders and one random survivor for 512 further episodes and 32 new worlds per group. Evaluate on a balanced development solver in the first round and both numerical schemes thereafter. Use full resolution for the last round. Carry invalid slots as failures. A common panel of 64 fresh development worlds per group reranks the last-round survivors across generations. Nominate two distinct finalists per search. Retrain each with three independent starts of 2,048 episodes. Nominate the median-performing replica on 128 further development worlds per group, breaking ties by fixed index. Retain the two median replicas in each search. Use one final validation panel of 512 new worlds per group and both solvers at both time steps. Keep the highest minimum-group completion, allowing up to .02 absolute loss to reduce mean charged energy with failures priced at the full allowance. Break remaining ties by material mass and immutable index. Report the entire surviving frontier. Charge pair-force evaluations, point steps, controller operations and training episodes separately. An early failure saves time but cannot purchase extra candidate slots. In addition to the fixed episode design publish score against cumulative work and the common-work cutoff reached by every arm. For an explicit work ceiling let n∗ = ⌊1.15N/(ρvh)⌋ and s∗ = ⌈210/k0⌉ with k0 from Section I. Allow at most 128s∗n∗ point updates, 4096s∗n∗ pair evaluations and 108 policy operations per control tick, counting all rejected line searches. Exceeding a solver ceiling is an evaluator fault. A policy timeout is an abstention. No throughput claim is intended. A study with insufficient computation must publish a revised design before unblinding, never shrink the sample after seeing the result.

Proposition 9 (What a selected design can establish). Let K be a frozen, validation-independent list of K0 candidates. Let v(a) be the minimum true success over g development groups, and nv the independent validation count per group. A selection rule within η of the empirical maximum obeys

max a∈K v(a) − v(aˆ︁) ≤ η + 2 √︂ log(2gK0/αv)/(2nv) (D.6)

with probability at least 1 − αv.

Proof. Apply the bounded-mean inequality of Section 7 to every candidate and group. On the joint coverage event the group minimum changes by at most the same radius. Apply this once to the true best candidate and once to the selected one.

The bound controls selection error inside the list. The error from missing an entire region of material space is unconstrained. For validation bounds \[la, ua\] preserve all a with ua ≥ maxb lb − .02. An interval of acceptable sizes, shapes and internal organizations may be more defensible than a unique design. The blind test estimates the performance of a frozen witness under a new population.

### E How a boundary becomes a hypothesis

E.1 The null hypothesis belongs in the observer

A partition is an analyst’s variable. Let V = {1, . . . , n} be material records with a persistent identity used only to integrate state and align measurements. A hard hypothesis is

P = (T, {Ita : \[rt \] ↪→ V }t≤T,a≤kt , R), V = R ∪˙ ⋃︂ t,a im Ita. (E.1)

25


<!-- Page 26 -->

The images are disjoint. Ita identifies the sites that play corresponding roles in occurrence a of type t. R is arbitrary remainder. T = 0 leaves all sites in R. Permuting occurrences or consistently renumbering roles changes no prediction. Use this equivalence when comparing runs. T = 1 with k1 ≥ 2 is the physical alternative. Restricting this branch makes the claim about a single reusable type precise. A successful two-type fit would answer a different question. There are at least three distinct nulls. A homogeneous material can have many statistically interchange able sites and no privileged mesoscopic boundary. A heterogeneous machine can have distinguishable regions with no reusable internal response. A global mode can give distant sites common phase and striking visual similarity. Each can defeat the proposed single-type model. They must be given the same sensor data and opportunity to generalize.

Separating physical identity from convenience. Let C be the declared family of external envi ronments and feasible interventions. Two candidate descriptions are equivalent at tolerance ε if their predicted responses satisfy

dC(P, Q) = sup c∈C E min{1, ∥YP (c) − YQ(c)∥obs} ≤ ε. (E.2)

Use common disturbances in this definition. The zero relation is an equivalence up to unobservable differences. Positive tolerance can break transitivity. Report the diameter of a set of near-equivalent solutions. Testing finitely many contexts yields evidence on those contexts, never an upper bound over an unrestricted supremum.

Proposition 10 (Nonidentifiability from a single environment). Suppose Y = Au + Bv where u is a local excitation and v an exterior excitation. If every observed trajectory has v = Gu, the pair (A, B) is observationally indistinguishable from (A − HG, B + H) for every compatible H.

Proof. The difference in predicted output is H(v − Gu) = 0. A new intervention with H(v − Gu) ̸= 0 separates the two descriptions. For a finite experiment stack the observations in a design matrix. Every direction in its null space retains exactly this ambiguity.

A broadcast input can create precisely this deficiency. The mission policy retains its single channel. An independent evaluator must vary material susceptibility, environmental loading and relative position in separate, unscored assays. Publish singular values of each excitation matrix and identify untested directions. A legally observed movie cannot resolve this ambiguity on its own.

E.2 The measurement that the observer requires

Perform the primary discovery at the N = 8 launch state of a prespecified frozen winner. This is the only source of template matter. Use development-only fixtures and no policy in the acquisition process. Sample a probe pattern f ∈ \[−1, 1\]n and a feasible prepared state x 0 with recorded pose, zero velocity, spin and activation. Run two branches with common forcing and boundaries,

γ ± i = 1 ± .02fi , u(t) = min(.5, 8t), yi = clip\[−1,1\] z + i (.5) − z − i (.5)

.04 . (E.3)

A source contributes one row. Keep the unclipped responses, saturations, force, work, motion and full trajectories in the evaluator archive. Clipping bounds the loss. It can obscure mechanism differences. The response z alone measures internal transduction. Physical substitution is a separate required test. Whole-machine recomposition addresses sufficiency. A site-wise probe is an intervention by the scientist. It never becomes a command for the robot.

26


<!-- Page 27 -->

Sampling contract. Reserve 512 independent sources for fitting, 512 for selecting the explanation, 16,384 for confirmation and 16,384 for transfer to a changed count. Before acquiring responses, assign independent source identifiers and context families to splits. Group all descendants of an initial condition, loading program, noise realization or checkpoint on one side of every split. Within each panel draw probe patterns in equal proportions from independent random signs, signed balls of radius .05, .10, .20 with uniformly chosen material center, independent sums of two such balls clipped to \[−1, 1\], and a signed half-space through the median projection along a uniform direction. Randomize the signs of ball amplitudes. These supports depend only on physical coordinates. The input carries no inferred cut. For the production fixture use a level plane and one frictionless plane approaching from a unit direction in the upper hemisphere. Orient the latter toward the cloud from outside its supporting plane. Advance by a(1 − cos(2πt))/2 from tangency, with a uniform in \[0, .5h\]. Freeze the direction octant by azimuth sector, using the eight consecutive sectors of width π/4 in pairs (0, 4),(1, 5),(2, 6),(3, 7) for fit, selection, confirmation and transfer respectively. Sample within sectors uniformly in solid angle. Use an independent proper yaw of the body in \[−.05, .05\] radians. Both branches begin from the same legal pose and retain normal material and environmental dynamics. Store the fixture program separately. The simple predictive baselines marginalize over this unobserved fixture. Compare a second set with fixture covariates exposed equally to all models.

E.3 Generating candidate regions at several scales

The observer sees X, material coefficients c and the fit responses. Put dij = ∥Xi − Xj∥, ℓ = .05 and c˜ = c/(1, 1, 3.75, 1.5) componentwise. Remove each row mean from the response matrix, center each resulting column and normalize it to unit length, taking a zero column to zero. Call the resulting columns ui . Form three distinct affinities A x ij = e −dij/(3ℓ) , Ac ij = A x ije −∥c˜i−c˜j∥ , Ay ij = |u ⊤ i uj |e −dij/(8ℓ) . (E.4)

Threshold each at .10, .25, .40, .55, .70, .85, .95 using strict inequality. Collect connected components of sizes 4 to ⌊n/2⌋. Also take the nearest dyadic sets beginning at four sites and the largest allowed half-body set about up to 48 farthest-point anchors under the same size bounds. The first anchor is farthest from the centroid. Each next anchor maximizes distance to its nearest predecessor. These overlapping proposals can lie entirely inside one connected body. Absolute correlation admits anti-phase motion. False boundaries due to global drive are expected. For r ≤ 32 compare same-size, disjoint proposals by linear assignment using sorted within-region distance signatures divided by the reference radius and √ r. Add .2 times material distance. Alternate proper rigid registration and assignment three times. Accept a correspondence only when the reference is noncollinear and

e(A, B) = minR∈SO(3),t (︃ r −1 ∑︁r j=1 ⃦ ⃦ ⃦RXAj + t − XBj ⃦ ⃦ ⃦ 2 )︃1/2

maxj ⃦ ⃦ ⃦ XAj − X¯A ⃦ ⃦ ⃦ ≤ .15 (E.5)

at the returned assignment. Reflections are distinct. For larger supports use the recursive correspondence procedure specified in the main text. Every accepted map is checked in original physical coordinates. Log index-order and cap sensitivity. An empty proposal set is a legitimate output.

E.4 A testable response law and competing explanations

In this subsection A, C, U label regression models only, independently of the mission versions. For a candidate G = (Ia) k a=1 with r roles, define fa = (fIa(1), . . . , fIa(r) ) ⊤. For i = Ia(j) let Ea = V \\ im Ia.

27


<!-- Page 28 -->

Construct external input summaries using the measured initial pose,

hs(i, E) = ∑︁ l∈E\\{i} exp(− ⃦ ⃦x 0 i − x 0 l ⃦ ⃦ 2 /(2s 2 ))fl

1 + ∑︁ l∈E\\{i} exp(− ⃦ ⃦x 0 i − x 0 l ⃦ ⃦ 2 /(2s 2)) , s ∈ {.05, .10, .20}. (E.6)

Write h for the vector of these features in this section. No neighbor type or connector label enters. For each output role j compare

yˆ︁ A aj = αj + w ⊤ j fa, yˆ︁ C aj = α ′ j + w ′ j ⊤ fa + v ⊤ j h(Ia(j), Ea), (E.7) yˆ︁ U aj = αaj + w ⊤ ajfa + v ⊤ ajh(Ia(j), Ea). (E.8) A predicts isolated responses additively across occurrences. C shares a law with an external influence. U fits unrelated coefficients to each occurrence. The normalized sum in C already introduces many-neighbor effects. A predictive gain by C indicates sensitivity to the recorded exterior inputs. A separate test below examines physical pairwise sufficiency. Fit all slopes by centered ridge regression with common penalty .01 and unpenalized intercept. With centered inputs D and targets Y , use Bˆ︁ = (D⊤D + .01I) −1D⊤Y , restoring means at prediction time. Clip outputs to \[−1, 1\]. An undivided model uses the entire f vector to predict all n outputs. A smooth field model shares one set of coefficients over all sites on features pi = (fi , h(i, V )), ci and vec(cip ⊤ i ). The smooth field supplies all residual predictions for every segmented model. Include a zero response. Fit exclusively on the fit panel. Select by the complete length in the main text. Break a tie in favor of an undivided explanation, then by fixed model and proposal order. Lock the best rank and the untied fit on identical roles. No additional scan of confirmation data is permitted.

Stronger undivided controls. Factor the whole slope by singular decomposition. Use ranks min(n, d) for d = 4, 16, 64, deduplicating equal ranks. Quantize each factor and recompute the intercept from fit means. Use a nonlinear comparator on the smooth features concatenated with their within-source global means. Apply two fixed width-64 hyperbolic tangent layers with independent normal entries scaled by inverse square root of input width, normal biases of standard deviation .1, and a common frozen NumPy generator initialized at 217. Only the affine readout is fit. Include a fully trained network and quadrupled fit panel as separate sensitivity analyses before interpreting a finite-sample gain as fundamental.

E.5 Two primary observers without geometry

Acquire four frames at t = (.125, .25, .375, .5) in separate controlled panels, using the same paired pulse and split sizes as the physical route. In each source let

Yℓi = clip\[−1,1\] (︄ e ⊤ z (x + i (tℓ) − x − i (tℓ))

.04 lref )︄ , lref = 1. (E.9)

Here ez is the upward unit vector. Use the fixed laboratory axis and store complementary channels for diagnosis. The observer receives only signed input f, these scalar time series and administrative identifiers. No coordinates, pose, material values, generator, inferred physical roles or fixture labels enter this path. Use independent sign patterns in this route to avoid disclosing spatial proximity through the input covariance. Perturbations, however, still obey the declared simulator. Maintain the same material indexing across contexts and do not transmit the source identifier into the predictor. Let D be the centered fit drive matrix, Y c ℓ centered responses and estimate a regularized finite

28


<!-- Page 29 -->

input–response derivative

Kℓ = (D⊤(DD⊤ + .01I) −1Y c ℓ ) ⊤, Aij = ∑︂ ℓ (K2 ℓ,ij + K2 ℓ,ji), (E.10)

di = ∑︂ j Aij , L = I − diag(d) −1/2A diag(d) −1/2 , (E.11)

ϕ(S) = ∑︁ i∈S,j /∈S Aij 10−12 + ∑︁ i,j∈S Aij . (E.12)

Here rank(D) ≤ 511 at the fit size. The matrix describes the observed excitation subspace. Null directions cannot be inferred. Exclude sites with di ≤ 10−12 from the eigenproblem. For the next sixteen eigenvectors after the first, take both ordered tails of length 2, 4, 8, 16, 32, ⌊n ′/8⌋, ⌊n ′/4⌋, ⌊n ′/2⌋ where n ′ is the number remaining and 2 ≤ r ≤ n ′/2. Deduplicate and keep 64 lowest ϕ values, using index order for ties. Freeze the first 64 eligible pairs of disjoint seeds in that order. Test order sensitivity. A low cut value alone can indicate dead material. The predictive and causal tests remain mandatory.

Two hypotheses from the same inputs. For H2, hold each seed Sa fixed. Its cardinality can differ from the other seed. For H3 let the first mask be Sa and at subsequent frames let

Saℓ = Top|Sa| ( ∑︂ j∈Sa K2 ℓ,ij : i ∈ V )

, ℓ = 2, 3, 4. (E.13)

Reject an entirely stationary path or one with a later total influence at most 10−12. Only the initial seeds must be disjoint. Paths may merge. A locked path is a population estimate in material coordinates, inferred on fit rows only. No algorithm may chase high responses on a test movie. Quantify overlap, movement, separation, return and sensitivity to alternative clocks. In a separate generalization allow a causal mask from past measurements only. That extension cannot affect the primary result.

Prediction without future information. For source d and occurrence a let overbars denote spatial averages over the indicated set. Use

Xda = (︁ fSa , √︂ f 2 Sa , fV , Y1Sa1 , Y2Sa2 )︁ , (E.14) Zda = (︁ Y3Sa3 , Y4Sa4 )︁ , Zˆ︁ da = α + BXda. (E.15)

Compare a pooled affine law, two independent ones, a zero response, and a whole-field law from (f, Y1, Y2) to the four targets. The cross prediction for a is trained exclusively on the other occurrence. Use the same ridge, precision and clipped predictions as in H1. For each fixed target pair charge 8 + 32q bits plus the same residual score and ⌈log2 (n + 1)⌉ ∑︁ a,ℓ(1 + |Saℓ|) mapping bits to every competitor. Here q = 12, 24, 0, 4(3n + 1) respectively for shared, independent, zero and whole. Select the largest minimum saving of the common law against the other three, requiring more than 64 bits. Never compare losses for different target pairs without their own paired controls. This selection tests relative explanatory gain on a specified target, conditional on the target map.

A causal challenge to a recurring function or process. Use new loading directions, a changed exterior load path and the same indexed host. For the transfer fixture add a second plane approaching from the opposite azimuth at half the first plane’s amplitude, with the same eligibility checks. Take an intact measurement. Independently replay it with susceptibility attenuated by 25 percent in the union of the proposed masks and a matched control. In H2 use size- and susceptibility-matched exterior sites chosen by minimum-cost assignment of absolute susceptibility differences. If insufficient exterior sites exist, withhold the assay. In H3 apply each mask for its corresponding quarter interval. The control

29


<!-- Page 30 -->

cyclically delays the mask schedule by one frame. This preserves cumulative site exposure. Require a distinct schedule. Apply the same edit in both pulse branches. Log work and state, and match external draws. Charge edits to the assay only. Let dT , dB denote clipped absolute differences of the edited and intact Z averaged over both occurrences and forecast times. Compare targeted and matched disruption. For H3 also report a development replay with a static time-averaged attenuation mask. A sensitivity to timing need not imply a propagating wave. Crossing paths, correlated fixtures and unobserved state can induce an apparent moving support. Reserve the description of a wave for a separate direction and speed test on new histories.

Independent confirmations. For each route define e as mean clipped absolute prediction error over its four outputs per source. The seven signed margins, in order, are

.10 − EeM, .05 + E(eU − eM), .05 + E(ewhole − eM), E(e0 − eM) − .05, (E.16) .10 − Eecross, .10 − EeM,new, E(dT − dB) − .05. (E.17) All seven must have positive simultaneous lower bounds. Require independent calibration and admissible edits. These outcomes support common function or a time-indexed process in the declared domain. No rigid registration, changed count or whole-machine construction can be inferred from them. Apply both routes even after an undivided physical winner. Report whole-system competence separately for each route.

Why some material can never be assigned uniquely. Suppose a layer D has no effect on any accessible measurement or allowed intervention and never changes legality or resource feasibility under reassignment. Then every description placing it inside a candidate S has an observationally equivalent description with D outside. For a family of m such independently assignable sites at least 2 m cuts agree exactly. Even noiseless observations cannot choose between them. Charging description length can select a convention. It cannot supply the missing evidence.

### F Boundary identification and physical edits

F.1 A region, its fringe and the limits of identification

Let Gˆ︁ win on selection data. For each occurrence exchange its most peripheral site for the closest unused point to that site, if one exists. Also exchange the closest pair across successive occurrences, up to eight pairs. Keep the ordered roles fixed through these swaps. Lock the best local alternative G′ using selection score alone. It is a challenger even if it beats the initial nominee. Do not promote it using the same data. Let B be all proposals and local alternatives of the selected law within eight bits above the initial score or better. Here S denotes a single occurrence. For that occurrence, align each alternative by greatest Jaccard overlap, counting a missing occurrence as empty. Compute

pi(S) = 1 |B| ∑︂ B∈B 1{i ∈ SB}, KS = {i : pi ≥ .8}, FS = {i : .2 < pi < .8}, OS = {i : pi ≤ .2}. (F.1)

Require |KS ∩ S|/|S| ≥ .8 in each occurrence. The numbers measure stability under enumerated descriptions, with no posterior interpretation. If only one candidate is competitive, pi is uninformative about unvisited cuts. Save the locations, volumes and assigned roles of all three sets. For each selected region report physical mass, covariance eigenvalues, diameter including 2h, occupied volume, internal response time spectrum, active surface and input–output order. These are answers about geometry and scale conditional on the evidence.

30


<!-- Page 31 -->

For the shifted control let J be the union of old and new sites at roles that changed. On one independent confirmation source define

eI (M) = |I| −1∑︂ i∈I min(1, |yˆ︁ M i − yi |), Dcut = eJ (G ′ ) − eJ (Gˆ︁). (F.2)

Fit the challenger on the same fit rows as the nominee and freeze both. Using J prevents an arbitrarily large unchanged exterior from diluting the contrast. Use I = S for the locked union of occurrences in the primary contrast and I = V for the full-body diagnostic. Freeze J before revealing the responses. An alignment that cannot produce a changed cut leaves this question unresolved.

Physical inward and outward tests. Define S − by peeling at least one site, rounding up the outermost tenth of S ranked by nearest-exterior distance. Define S + by adding the closest equally many exterior sites without overlap. For unequal shells require registration using only fit geometry. Transport susceptibility, stiffness and response time together. At fixed total material, exchange a shell for a remote matched shell, or permute coefficients within that shell if no match exists. Keep a comparison with the same number of exchanges well inside KS. Forecast the signed changes in task force and work before the change. A causal boundary is supported at the coarsest resolution where transfer survives outside edits and fails as predicted upon invasion of the core. If the sham changes the response just as much or the exchange is impossible, report uncertainty. These shell tests characterize the spatial tolerance and cannot rescue a failed primary cut.

A second estimate of stability. On a development audit, resample whole fit sources with replacement 200 times, regenerate proposals and redo selection with independent development rows. Compute the Jaccard distribution and probability of no matched region. Include unmatched runs as zero overlap. Compare repackings by projecting mass to a common coordinate frame using Gaussian kernels of width 2h. Report the symmetric difference in physical volume before and after registration. Distinguish registration ambiguity, a change of mechanism and a cloud that fails outright. Never measure boundary stability by resampling individual sites as independent trials.

F.2 A single physical template

Map occurrences to a common proper frame. Starting at the first occurrence, alternate alignment and averaging five times. With means centered, the target objective and template are

min A,{Ra,ta} ∑︂

a,j ⃦ ⃦ ⃦ XIa(j) − RaAj − ta ⃦ ⃦ ⃦ 2 , Ra ∈ SO(3), (F.3)

c ∗ j = k −1∑︂ a cIa(j) , T∗ = {(Aj , c∗ j )} r j=1. (F.4)

Retain the achieved residual. The algorithm may stop at a local minimum. Every subsequent use has one frozen set of coordinates and coefficients. Reject any core overlap, inadmissible launch or exceeded resource allowance. A local warp, a repair pass or a context-specific coefficient would create another design. Saving aligned instances alone does not establish interchangeability.

Proposition 11 (Replacement cost). Replacing all matched occurrences by T ∗ preserves mass and cannot increase either quadratic material charge for these sites. Initial energy and contact viability need separate checks.

Proof. There are kr equal masses before and after. For a scalar coefficient s with role average s¯j , the reduction in the corresponding charge is vh ∑︁ a,j (saj − s¯j ) 2 ≥ 0 by expansion. Distances between the averaged positions and exterior points need not be conserved. The pair potential is nonlinear in those distances.

31


<!-- Page 32 -->

One atom across tiers. The field at another tier can reorganize completely. Do not extract a new template from each budget. At N = 16, 32, 64 apply the geometry proposal routine with the fit-response affinity disabled. Match the N = 8 template against candidate regions of its size, including the r nearest sites around each anchor. Keep nonoverlapping matches ordered by registration residual, breaking ties lexicographically in the committed record. Require two or more matches at each tier for the cross-tier replacement claim. No admissible match is a failure of this strong claim. A successful N = 8 local explanation remains reportable. Do not infer that the high-tier body itself contains the template merely because a new assembly of the template works there.

Paired substitutions. Use the unaltered body W, the simultaneous replacement R with untouched residual, and a sham B with the same positions as R and the same material tuples randomly permuted among roles separately in each occurrence. Fix the permutation seed before any outcomes. Each sham has the same mass, material histogram, geometry and resource integrals as R. Require valid starts. If all permutations leave properties unchanged, this sham carries no information. Flag the material contrast as unavailable. Include a separate geometry sham in development, moving each occurrence by the root mean square displacement of the replacement in a random proper direction subject to legal clearance. A homogeneous geometrical unit requires a separately registered geometry test. A failure of the material sham cannot establish its absence. Use the original frozen policy for W, R, B. Pair policies by source observations and disturbances, never by forcing equal trajectories. Also replay the intact open-loop command on all edits in development. Preservation only in feedback can mean controller compensation. Record one-at-a-time exchanges, bilateral exchanges and all-at-once replacements, with the latter primary. Inspect residual-only behavior and the response of the template in isolation. An unchanged outcome after removing all inferred occurrences would challenge their functional importance.

### G Composition and new assemblies

G.1 What information must cross the cut?

Take a linearization at a fixed smooth operating point with dynamic stiffness D(s) = s 2M + sC + K. For a proposed region, split the retained boundary variables b from the interior i by observed cross-cut mechanical couplings. Forcing and response satisfy (︄ Dbb Dbi Dib Dii )︄ (︄ qb qi )︄ = (︄ fb fi )︄ , Sb(s) = Dbb − DbiD −1 ii Dib. (G.1)

If Dii is invertible, eliminate qi to obtain Sbqb = fb − DbiD −1 ii fi . For an internal first-order state use the corresponding block of the first-order resolvent. Include contact terms crossing regions once, in a separate matrix Dcross. For fixed coordinates rotated and gathered by Pa, the reduced assembly equation becomes \[︄ Dcross(s) + DR(s) + ∑︂ a P ⊤ a S (a) b (s)Pa \]︄ q = fext + ∑︂ a P ⊤ a f (a) eff . (G.2)

DR includes residual matter. Pa transports measured coordinate frames. It imposes no weld. A transferable type predicts S (a) b in local coordinates using the same operator for each occurrence. If contact switches, condition on state and predict the switch times as well. At an interior resonance retain the singular modes. An inverse evaluated across a pole is an invalid interface. Proposition 12 (An error budget for composition). Write D for the exact reduced assembly operator and Dˆ︁ = D + E for a learned version. For the same force, if ⃦ ⃦D−1E ⃦ ⃦ < 1 then ∥qˆ︁− q∥ ∥q∥ ≤ ⃦ ⃦D−1E ⃦ ⃦ 1 − ∥D−1E∥ (q ̸= 0), ∥E∥ ≤ ∥Ecross∥ + ∥ER∥ + ∑︂ a ∥Pa∥ 2 ∥Ea∥ . (G.3)

32


<!-- Page 33 -->

Proof. Subtract the equations to get qˆ︁− q = −(I + D−1E) −1D−1Eq. Apply the convergent geometric series and the triangle inequality in the induced operator norm.

A small local fitting error can become decisive near a collective instability. Stratify transfer by the smallest singular value of the predicted assembly operator. Preserve failures near resonance. A law that predicts only well-conditioned static loads has limited scope.

Estimating the dimension of an interface. Collect increments of generalized velocities inside the candidate and reactions outside it over varied loads and directions. Subtract predicted common-drive and fixture response. Let Hoi be the fitted finite-horizon map from residual interior excitations to exterior measurements, with units normalized by frozen work scales. For nonzero Hoi estimate

rcut(ϵ) = min {︄ d : ∑︁ j>d σ 2 j (Hoi) ∑︁ j σ 2 j (Hoi) ≤ ϵ 2 }︄ . (G.4)

A small rank can reflect weak excitation. Compare independently excited directions, randomized equal-area cuts and support under reversed loading. Search for a fixed surface patch only if its location in material coordinates stays stable. If transmitted forces migrate, describe the coupling by a moving distribution. A unit can have a useful boundary with no permanent connection point.

G.2 Discriminating superposition, coupling and higher-order effects

For a fixed measured target and three independently perturbed neighborhoods let Y (S) record its response when exactly the subset S receives a diagnostic perturbation. All matter remains present. On matched histories define

∆ABY = Y (AB) − Y (A) − Y (B) + Y (∅), (G.5) ∆ABCY = Y (ABC) − Y (AB) − Y (AC) − Y (BC) + Y (A) + Y (B) + Y (C) − Y (∅), (G.6)

∆SY = ∑︂ U⊆S (−1)|S|−|U|Y (U). (G.7)

Summing ∆U Y over U ⊆ S gives Y (S) because each proper subset has coefficient (1 − 1)|S|−|U| . Hence a pair-truncated response on triples has residual exactly ∆ABCY . This is an identity for the measured input–output behavior. Pairwise microscopic forces can generate a nonzero third-order response through repeated interactions or evolving geometry.

Withheld triples. Use a separate diagnostic with three legal copies of T ∗ . Prepare two copies near one another and vary the third independently. Draw half the admissible poses near contact within \[2h, 2h(1 + δ)\] closest distance and half at a gap exceeding the attractive range. Apply the scalar pulse of (E.3) for .5 time units in all eight settings, multiplying γi in an active occurrence by 1.02. Use central differences for signed force when the intervention direction matters. Record a fixed output vector of exterior impulse, signed work, tracked displacement and mean activation in the same material frame. Scale components by 1, 1, LN , 1, respectively. Clip each component to \[−1, 1\] before taking differences. Lock the pair-truncated prediction before opening the triple. Reserve 4,096 independent layout and loading blocks. Report E min(1, ∥∆ABCY ∥∞) with a simultaneous interval relative to .05. A smaller upper bound supports pair adequacy on this assay only if the empirical mean of the largest single-perturbation response norm exceeds .05. This activity screen is descriptive. A larger lower bound rejects it. A silent array cannot count as evidence of composition.

33


<!-- Page 34 -->

Memory. Hold present pose, applied force and broadcast fixed to measurement tolerance. Approach them from opposite loading histories. Predict the next interval first from present measured variables, then with the last .5 time units of load and activation. A reproducible discrepancy after conditioning on pose alone indicates missing state. Do not infer a physical hysteresis law until measured velocity, spin, stored activation and contact state have been controlled. Report the range of histories on which the proposed law transports.

G.3 Can a new robot be made from the proposed unit alone?

Freeze the extracted T ∗ , local response law and correspondence. In a new scene the only material permitted in assembly CN is

CN = k ′ ⋃︂N

a=1 {(RaAj + ta, c∗ j )} r j=1, k′ N ≥ 2, k′ N ̸= k, Ra ∈ SO(3). (G.8)

Choose the smallest feasible count above the discovery count for the primary transfer probe, falling back to the largest feasible smaller count. Check all launch, power and mass caps. Pick the first legal layout from 256 seeded proposals that is not congruent to the original. Draw the first pose uniformly in the launch cube with uniform rotation. For each additional occurrence choose a uniform direction and uniform rotation, sweeping toward the existing cloud from outside until nearest site distance reaches 2.1h. Reject collisions and cube violations. The proposed approach constructs a difficult close-neighbor context. It does not set orientation-specific attachment rules. No geometry repair is allowed. Count failure to produce a legal changed count as failure of this trial. Include an independent random separated placement series as a sensitivity comparison. Transfer the frozen regression coefficients to that layout in role order. Recompute the exterior features from the new pose. Include a transported smooth comparator with the original site-independent coefficients. Neither model may refit. Draw new transfer probes with context families disjoint from previous panels. This is a conditional test of one frozen layout under varied loads. Generalizing over layouts requires a separate panel whose independent block is a layout, with repeated loads averaged within it. For the mission version CN , permit finite development search over counts and poses with the template frozen. Require at least one changed count at every tier relative to discovery. No residual, new material, coupler, weld, contact graph, individual channel or manual assistance survives. Use the same global pose proposal family above and a count sampled uniformly over feasible values up to the mass and material bounds. Test the original whole-body policy first as a diagnostic. The scored CN uses the budgeted policy adaptation below. If the local template transfers with residual matter but CN fails, record a reusable submechanism and decline the claim that this one type suffices to build whole robots.

G.4 Engineering utility as a separate decision

Compare a template-constrained design U with a newly optimized unrestricted field F on a withheld task family. Reverse the order of the two work stations, exchanging their fixtures, stage predicates and associated deadlines. Keep Carry and Return, material limits and world strata fixed. The transfer program is generated independently within each source block using a paired exogenous scene seed. Use new public development draws from the reversed program with small tiers only. Expose both methods to the same original archive, controller initialization, resource bounds and public tasks. Permit F to initialize from the intact field or a blank field and choose between them by development score. Charge initialization trials. F may represent repeated matter but receives no special copy operator. Give C, U and F each 64 design proposals with 32 controller episodes per proposal, four ranking worlds per development group, followed by 2,048 policy episodes on the winning design. For C use the original public program. For U, F use the reversed one. Charge design evaluations, controller updates and pose searches. Count preparation of T ∗ separately as a one-time cost. For compute parity, additionally report

34


<!-- Page 35 -->

at the smallest cumulative point-step and pair-work budget reached by both methods. Do not charge a simulator failure as a cheap successful proposal. Commit all policies, counts, poses and priors before opening test programs. Let C0 be discovery work, cU , cF the work per subsequent adaptation to the same required success, and J the number of future adaptations. The work saving is J(cF − cU ) − C0. If cF > cU , strict savings begin at ⌊C0/(cF − cU )⌋ + 1. If either method never meets the required score at the registered budgets the corresponding hitting cost is censored. Do not extrapolate a break-even count. The primary utility estimand below compares success at equal budget and does not require guessing J.

### H Recovering a mechanism from trajectories

H.1 Why a successful movie is insufficient

A flexible body can trace an arc under one excitation without possessing a persistent rotation axis. A jammed aggregate can look rigid until a modest load releases it. A controller can compensate for mechanical deficiencies by timing an oscillation. Infer the mechanism after the candidate is frozen and before the intervention trials. The detector may use internal states for analysis. Its segmentation, fitted coordinates and forces are never fed back as observations or constraints to the tested system. Distinguish four structures. The interaction graph contains current physical neighbors. The motion description records correlated displacement under probes. The load path records mechanical work and reactions. A functional unit is a proposed subdistribution whose transfer to a different context preserves a specified response. They can disagree. Two regions can move together because of the floor. Two touching regions can carry negligible load. Two separated regions can be synchronized by the common stimulus.

H.2 Removing rigid motion without imposing rigid regions

On a discovery panel record position, velocity, spin, internal state, pair forces and work at a fixed physical rate. For any material subset S fit a rigid transform between times t and t ′ ,

e 2 S (t, t′ ) = min R∈SO(3), b∈R3 ∑︁ i∈S mi ∥xi(t ′ ) − Rxi(t) − b∥ 2 D2 ∑︁ i∈S mi . (H.1)

Use a proper rotation from the mass-weighted cross-covariance, with translation given by the two centroids. A singleton always scores zero. Require noncollinear support, at least two percent of the examined body’s mass, and comparable residuals under different external loads. Report the entire curve of held-out residual versus number of fitted regions. Always admit the explanation that no stable rigid partition exists. As a complementary local test fit the best affine map on the material neighbors at a reference instant. With rij (t) = xj (t) − xi(t) and reference neighbor set Ni , put

D2 i = min A∈R3×3 ∑︁ j∈Ni wij ∥rij (t ′ ) − Arij (t)∥ 2

∑︁ j∈Ni wij ∥rij (t)∥ 2 . (H.2)

Mark insufficient rank as unidentifiable. Use the polar decomposition of A to separate strain from rotation. Large affine strain with small Di suggests coherent deformation. Large Di suggests rearrangement or slip. Freeze the definition of neighbors at the reference time for this statistic so that disappearing contacts cannot erase their own residual.

H.3 How many mechanically accessible modes exist?

For a mechanically equilibrated free body freeze z and the active smooth contact branch. Let M be the translational mass matrix, K = ∂ 2 xxU and G the columns for infinitesimal rigid translations and rotations.

35


<!-- Page 36 -->

Construct a basis Q satisfying G⊤MQ = 0, Q⊤MQ = I. The internal tangent modes solve

Q ⊤KQ vk = λkvk, δxk = Qvk. (H.3)

For noncollinear points remove six global modes. For supported states remove only exact unobservable symmetries, and include the active constraints. Treat disconnected components and their relative rigid motions explicitly. Negative eigenvalues indicate instability of the conservative equilibrium. They are not useful compliant axes by default. Frictional stick–slip, spin and internal response require the full state linearization below.

Proposition 13 (How a joint-like mobility can appear without a joint). For n noncollinear points with fixed z, suppose every interacting central pair is at a smooth force-free separation with curvature ke > 0, with no external constraints or prestress. Let R be the matrix whose row for edge ij maps displacement v to n ⊤ ij (vj − vi). Then

K = R ⊤ diag(ke)R, dim ker K − 6 = 3n − 6 − rank R. (H.4)

Proof. For a radial interaction U(d) the relative-coordinate Hessian is U ′′nn⊤ + (U ′/d)(I − nn⊤). The transverse term vanishes under the hypothesis. Sum the quadratic forms of the remaining terms. Positivity of each ke makes the kernels identical. Rank–nullity and the six independent global motions give the claim.

This is a restricted analytical check. The reference well has two one-sided curvatures at q = 1. Use the corresponding one-sided quadratic form or a smooth verification well. The equality is not asserted at a switching contact with an undefined Hessian. Prestress can stiffen a first-order mechanism. Finite motion can be blocked by collisions even when an infinitesimal mode exists.

A constructive thought experiment. Imagine two dense regions that are individually rigid to first order. After removing their common rigid motion, their relative infinitesimal motion is a six-vector v = (v0, ω). A narrow set of force-carrying contacts contributes rows

a ⊤ j = (n ⊤ j ,(rj × nj ) ⊤), a⊤ j v = 0. (H.5)

If five independent rows persist, their null space is one-dimensional. For a unit representative with ω ̸= 0 the inferred pitch and closest point on the instantaneous axis are

p = ω ⊤v0 ∥ω∥ 2 , a = ω × v0 ∥ω∥ 2 . (H.6)

The identity v0 = −ω × a + pω follows by the vector triple product. A small pitch and a stable axis would justify an approximate rotational description. If ω = 0, the instantaneous motion is translational. If the fitted axis moves with load, preserve that fact. No such rows were requested of the generator. They are inferred from contacts after the fact. A sixth independent contact could arrest the motion, and loss of an independent contact could release a second direction. These are falsifiable predictions for intervention.

H.4 A scalar command can excite more than one observable motion

Linearize about a fixed regular state, including material relaxation and contact damping. With δX = (δx, δv, δω, δz), write

δX˙ = AδX + Bδu, y = CδX, H(s) = C(sI − A) −1B. (H.7)

36


<!-- Page 37 -->

Here B has one column. The number of independent input channels, the instantaneous velocity rank, the number of low-stiffness modes and the dimension of a reachable state space are different quantities. In the elementary example

z˙1 = −az1 + u, z˙2 = −bz2 + u, det\[B, AB\] = a − b. (H.8)

When a ̸= b, a pair of differently timed drive histories can span two state directions locally. With a = b and identical initial states the two coordinates remain identical. This explains why time constants can supply a kind of mechanical control that a count of actuators misses. For a finite observation interval T the reachable and observable Gramians are

Wc = ∫︂ T 0 e AtBB⊤e A⊤tdt, Wo = ∫︂ T 0 e A⊤tC ⊤CeAtdt. (H.9)

Use the singular values σj of W 1/2 o W 1/2 c to report an effective input–output order, rϵ = min{k : ∑︁ j>k σ 2 j ≤ ϵ 2 ∑︁ j σ 2 j }. Report ϵ = .01, .05, .10 with fixed physical normalizations, horizon and sensors. A vanishing response has order zero by convention. The resulting integer belongs to this probe, operating point and tolerance. It may change with the operating state.

Lemma 14 (An observable lower bound on reduced order). For the sampled linear system xk+1 = Adxk + Bduk, yk = Cdxk, form Hij = CdA i+j d Bd for 0 ≤ i, j < m. Every realization of the same blocks with r states satisfies rank H ≤ r.

Proof. Stack the block rows CdAi d vertically and the block columns A j dBd horizontally. Their product is H and their common inner dimension is r.

This supplies a lower bound on the order of a linear explanation of a measured response. Different realizations related by a change of state coordinates have the same blocks. They need not locate the same physical region. Local intervention is needed to give a mode a mechanical interpretation.

H.5 A mechanism prediction before seeing any geometry

What can a common scalar field plausibly do without prescribing separate motor commands? Consider two response coordinates extracted from material regions. In the small-signal limit suppose their dynamics reduce to τiy˙i + yi = giA cos(ωt), τi > 0, i ∈ {1, 2}. (H.10) The coordinates are observables inferred from a whole body. They are not instructions to build a pair of segments. In the unloaded, unsaturated local law, τi = ηi/κi and gi = χiγi/κi . Coupling and contact can shift both fitted values.

Proposition 15 (A directed cycle from one broadcast). In periodic steady state the signed area in the response plane is A12 = 1 2 ∮︂ (y1 dy2 − y2 dy1) = πA2 g1g2 ω(τ2 − τ1) (1 + ω2τ 2 1 )(1 + ω2τ 2 2 ) . (H.11) At fixed nonzero amplitude and nonzero gains with unequal time constants, the magnitude has a unique peak at the positive frequency satisfying

3τ 2 1 τ 2 2 ω 4 + (τ 2 1 + τ 2 2 )ω 2 − 1 = 0. (H.12)

Proof. Set θ = ωt. The periodic solution is yi = giA(cos θ + ωτi sin θ)/(1 + ω 2 τ 2 i ). The determinant of the map from (cos θ,sin θ) to the two responses multiplies the unit circle’s signed area π. For the second assertion differentiate the positive frequency factor. The sign of its derivative is that of one minus the two positive terms in the displayed polynomial. The polynomial increases strictly for ω > 0 and changes sign once.

37


<!-- Page 38 -->

An admissible input must also satisfy A ≤ 1 and Aω ≤ 8. Hold A fixed within those limits when testing the predicted peak. Matching the time constants collapses the loop. Exchanging them reverses its sign for fixed gains. This is a concrete causal prediction even before deciding whether the response looks like a hinge, a wave or a cyclic change of contact.

When does a cycle generate useful motion? In a restricted quasistatic regime suppose the instantaneous advancement of a tracked output s can be described locally by

s˙ = a1(y) ˙y1 + a2(y) ˙y2. (H.13)

For a simple response loop in one smooth contact regime, the net displacement is the oriented integral of ∂1a2 − ∂2a1 over its interior. This follows from the planar circulation theorem. If the magnitude of this derivative difference is bounded by K then |∆s| ≤ K|A12| for the ellipse in (H.11). Constant ai give zero net displacement at every frequency. A phase difference permits a nonreciprocal deformation. A load-dependent mapping from deformation to motion must still be identified. Frictional state changes and inertia can invalidate this reduced law.

A test that can disprove the explanation. Fit the two relaxation times from held-out step responses on the discovery panel. Estimate ai by local perturbations in both directions. Predict the loop orientation at three previously unused frequencies, the location of its peak and the sign of output displacement after swapping the relaxation times of equal-volume regions. Preserve χ and κ, exchange only η when the baseline stiffnesses match, and respect its admissible interval. A different predicted orientation in the observation space, a missed peak or a failure to reverse the response challenges that particular reduction. The boundary interventions remain the primary evidence for RQ2.

H.6 A symmetry obstruction to apparently spontaneous motion

Suppose a reflection R preserves the initial state, coefficients, environment and complete command history. Transform velocities as polar vectors and spin as an axial vector. Since the force law depends on distances, scalar fields and equivariant contact terms, the reflected path obeys the same equations. Uniqueness then implies X(t) = RX(t). Any signed observable s satisfying s(RX) = −s(X) must vanish. In particular a perfectly reflection-symmetric body with reflection-symmetric loading cannot reliably select one of the two opposite lateral directions by this scalar drive in a unique symmetric solution. A real search can break that symmetry in the material field, in its frozen launch orientation or through the external task. Numerical ordering can also break it. For this reason compare a candidate with its reflected copy in a reflected world with reflected disturbances. Use identical open-loop commands first, then mirrored observations to the feedback controller. With nonunique branches estimate the distribution of the two signs under independent small perturbations. A preferred direction that follows point indexing instead of material orientation is disqualifying.

H.7 Interfaces as observations

Let S, T be disjoint sets of tracked points. For an observation window I define a resultant, a moment about x∗, and work delivered by S to T,

FS→T = ∑︂ i∈S,j∈T fj←i , MS→T = ∑︂ i∈S,j∈T (cij − x∗) × fj←i , (H.14)

WS→T (I) = ∫︂ I ∑︂ i∈S,j∈T fj←i

- \[vj + ωj × (cij − xj )\] dt. (H.15)

38


<!-- Page 39 -->

The conservative central force can be evaluated at the same point since its spin moment vanishes. Signed work is not antisymmetric when an interface stores energy or dissipates it. A static support can carry force with zero work. Report both absolute transmitted impulse and signed work. Fit spatial patches from the density of repeated load-bearing interactions, after mapping observed locations back to material coordinates. For point i in a candidate region let ai be the time-integrated magnitude of force from all exterior matter. Define the participation count

nload = ( ∑︁ i ai) 2 ∑︁ i a 2 i , Aload = h 2nload. (H.16)

If no cross-boundary load exists mark the count undefined and the impulse zero. A small patch need not be a connector. Probe whether a second occurrence, approached from new orientations without a snap operation, can transmit a standardized force, separate, and repeat. Test locations on moving and stationary regions alike. If contact migrates, publish a time-dependent distribution of load. Do not extract a fixed port by construction.

H.8 From an explanation to a prediction

Fit three explanations from the same development traces. A local linear model uses the modes above. A piecewise model permits contact-dependent changes in a small number of coordinates. A distributed model predicts deformation and forces on an unsegmented material field. Every model receives the same excitation and observed loading. The simplest useful explanation is the shortest one that predicts new trajectories under fixed tolerances. Call a response distributed if a preregistered reduced model fails while a distributed model succeeds. If both fail, report an unidentified response. A poorly fitted low-order model alone does not prove that a distributed mechanism is necessary. For a candidate region S, define a physical edit parameter α multiplying its susceptibility. On a differentiable segment of the frozen system X˙ = f(X, u, α), a model prediction for outcome J = g(X(T)) + ∫︁ T 0 l(X, u, α)dt can use

−λ˙ = f ⊤ X λ + lX, λ(T) = gX(X(T)), (H.17) dJ dα = λ(0)⊤Xα(0) + ∫︂ T 0 (lα + λ ⊤fα)dt. (H.18)

Include the controller state when differentiating closed-loop behavior. This identity follows by integrating the first variation against λ and canceling the state terms. A mode-switch time t∗ defined by b(X(t∗), α) = 0 has derivative −(bXX− α + bα)/(bXf −) for a transverse crossing without explicit time dependence. Near grazing, or for changed contact sequences, freeze predictions from actual finite perturbations on the discovery panel. Never extrapolate a local derivative through an unverified snap or separation.

### I Numerical verification and material sensitivity

I.1 Two integrators for the same equations

Implement one coupled implicit midpoint solver and a second independent solver using a discrete energy gradient. Each receives the same serialized initial matter and scene and reconstructs the same pair law. Never send the trajectory, neighbor lists or contact modes of one solver to the other. Couple the external field, initial perturbations and policy randomness. Each policy responds to the trajectory it actually sees. For generalized position and response variables q = (x, z), write d = q + − q −, q¯ = (q − + q +)/2. For a time-independent potential V the second solver may use

∇V = ∇V (¯q) + V (q +) − V (q −) − ∇V (¯q) ⊤d d⊤d d, ∇V ⊤d = V (q +) − V (q −). (I.1)

39


<!-- Page 40 -->

Use physical nondimensionalization before forming this expression, and its continuous limit for vanishing increments. For pair terms use the distance-based construction below to preserve central forces. A general Cartesian correction need not preserve angular momentum.

Pairwise discrete work. Write a ± = x ± j − x ± i , d ± = ∥a ±∥ here only. Use

n = a + + a − d+ + d− , n ⊤(a + − a −) = d + − d −. (I.2)

Compute a discrete gradient of Uij in the three scalar arguments (d, zi , zj ). Multiply its first entry by n for the force on i and negate for j. Scatter the other two entries to the internal-state equations. The force is parallel to the midpoint separation. Use a single contact point for dissipative terms, stage velocities for the two surface velocities and the matching angular updates. Include external moving-boundary coordinates in the discrete work. Threshold singular distances and solve contact onset by subdivision. Never freeze a neighbor list across a step when a pair could cross the cutoff.

Proposition 16 (A discrete audit of energy flow). Let k be a step duration. Suppose ∆x = kv¯ and M∆v = k(−∇xV + fd + fext) in generalized inertial coordinates with constant M. Use

Dz∆z/k + ∇zV + ξ = p, Dz = diag(vhηi), ξ ∈ N\[−1,1\]n (z +). (I.3)

For a stationary boundary the kinetic-plus-potential increment satisfies

∆E = kv¯ ⊤fext + p ⊤∆z − kDc − ∆z ⊤Dz∆z/k − ξ ⊤∆z. (I.4)

The last term is nonpositive. Its magnitude measures projection dissipation.

Proof. Pair the momentum equation with v¯, the response equation with ∆z, and add. Apply the discrete work identity. Since z − is feasible, ξ ⊤(z − − z +) ≤ 0. For spin, the same argument applies to constant sphere inertia. For rigid scene objects use an independent work audit including their angular kinetic energy.

The continuous reaction has zero power, while projection at step end can dissipate a nonzero amount. Do not reward a candidate for energy removed by the projection. Record it separately and verify that it decreases under refinement.

Time grids. Use a controller period .01 and base maximum step k0 = .01/32 for the primary resolution. Before each step estimate a mass-scaled bound ω 2 loc on the spectral norm of the conservative mechanical tangent and a bound λloc on the response relaxation rate. Use block row-sum upper bounds, including incident pair terms. Bisect the step on the fixed control clock until kωloc ≤ .20, kλloc ≤ .20 and predicted relative motion of any near pair is below .1h. Check again on the accepted step. The second grid halves both the maximum step and those local thresholds. These screens assess accuracy. Stability requires a separate analysis. Split at command changes, scored events, impacts and detected contact changes. Require scaled residual below 10−8 , refining on failure. After 16 extra bisections return a numerical fault. Final adjudication halves limits again on disagreements and a fixed blind sample of agreements.

Acceptance tests. Test isolated free clouds with gravity disabled, spinning collisions, reciprocal pair encounters, a driven point against a stationary wall, one material point at saturation, a moving fixture and a passive release of cohesion. Predefine relative tolerances of 10−6 on free momentum drift against the reference momentum scales, 10−3 on integrated energy residual relative to 1+ total absolute work, and 10−3 on unaccounted projection loss as a fraction of 1+ supplied energy. At rest, no command and no external driving permit no increase of total energy beyond the numerical tolerance. Preserve the original verdicts. The finer adjudication can diagnose an unresolved fault but cannot turn an ordinary failed trajectory into a success.

40


<!-- Page 41 -->

I.2 The crucial distinction between resolution and physics

The microscopic constants need not produce the same macroscopic material when h changes. For a regular packing with O(1) near neighbors per point there are O(h −3 ) interacting pairs per unit volume and O(h −2 ) crossing a unit cut. Let one cohesive well have depth ah and relative width δh. At small strain ε within the well,

bulk cohesive energy density ≍ ah h 3δ 2 h ε 2 , separation work per area ≍ ah h 2 . (I.5)

Proposition 17 (A resolution obstruction). Under the stated packing assumptions, fixed relative interac tion width and a nondegenerate fraction of load-bearing pairs, no single power ah = chp can preserve both a finite positive small-strain cohesive modulus and a finite positive separation work per area as h → 0.

Proof. The first scaling at fixed δh requires p = 3. The second requires p = 2. These requirements are incompatible.

Consequently a simulation at half particle size with the same Γ is a change of physical model as well as of numerical resolution. The reference ah = Γh 2 bibj privileges separation work. We make no claim of a continuum limit from that law. Keep h fixed when checking the two time integrators. For a separate material-resolution audit, generate disjoint homogeneous calibration specimens at h, h/ √ 2 and h/2. Fit only global coefficients of an extended potential to predeclared virtual targets for mass density, quasistatic compression and shear, relaxation time, peak tensile traction, separation work and free activation strain. Allow an independent short-range curvature term and a longer cohesive tail. Use a second set of loading directions and rates for checking. Require all normalized errors below five percent before calling the materials matched. Use an absolute reference scale for a target of zero. If no fit meets all targets, classify the comparison as a different-material sensitivity study. Do not select coefficients for their task scores.

I.3 Auditing dependence on the law

The five nominal laws in Section 2.5 are crossed with design strategy. Within a separate portability audit hold a spatial design fixed, change the law and retrain only its controller. Measure the passive control, the new work envelope and all unmatched bulk quantities. The energy argument in Appendix B describes the dilation branch, with the earlier angular and field corrections required elsewhere.

Other priors to challenge. Repeat the development comparison with zero affinity, a factor-of-two change in the ratio of transport to force-control importance during selection, rotated sampling coordinates, half and twice the stimulus bandwidth, and an addressable four-channel control. In the last control, each point has fixed nonnegative response weights summing to one. Replace u in the local drive by the corresponding convex combination and enforce the same aggregate power and material limits. If four channels help, part of the difficulty came from control bandwidth. A test under four channels cannot certify the original one-channel claim. Freeze these diagnostics separately. They cannot select a replacement for the primary submission.

### J Falsifying the observer itself

Blind calibration before task data. For each nominal law an independent evaluator generates 200 cases per class using random clouds with planted repeated response blocks, a continuous response field, an undivided low-rank common mode, and geometrically repeated but dynamically unrelated neighborhoods. Conceal labels except during scoring. Vary noise, occupancy, deformation and excitation rank. Publish detection against effect size, median best-matched intersection over union, false positive

41


<!-- Page 42 -->

rates and abstentions. Require at least .80 recovery at intersection over union .70 in the strong-signal subset and at most .05 empirical false identification in each null class. Show binomial uncertainty. These proposed screening gates require independent calibration data after any change of detector. For a concrete positive control draw two to five disjoint regions of sizes 8, 16, 32 placed with independent rotations. Use a common random within-region response matrix of spectral norm .6, exterior radial input gain .2 and centered Gaussian noise of standard deviation .02 before clipping. In the strong subset use no coordinate distortion and independent signs with full-rank excitation. For unrelated regions redraw each matrix independently. In the continuous control use a normalized Gaussian interaction of width .12 with amplitude .6. In the common-mode control use two random spatial modes with shared drive and independent noise. Match site count, contexts and pose distribution. These are statistical controls. Separate known simulated causal edits are needed to calibrate physical replacement.

A blind assay for each kind of organization. For the functional controls, draw two disjoint regions of unequal size and map their mean drive and first two measured frames to later responses with identical versus independently drawn coefficient matrices. For the process controls, carry the same response on a sequence of four shifting masks, then construct a stationary control and a common traveling fixture stimulus with no local recurrence. Use the same multiplicative intervention and the same ghost schedule in every control. Hide site order by a common permutation. Include merged trajectories. Mark mask identity only for scoring. For a planted process use

IoUpath = max π∈Sym(2) 1 8 ∑︂ 2

a=1 ∑︂ 4

ℓ=1 |Sˆ︁ aℓ ∩ Sπ(a)ℓ | |Sˆ︁ aℓ ∪ Sπ(a)ℓ | . (J.1)

Keep one permutation across time so that relabeling a crossing cannot conceal identity loss. Score an unreturned region as zero. Require the same recovery and false identification screens in each law and route before releasing its task results. Score the geometry-blind routes without a shape match. Report false process detections on stationary controls separately from valid functional detections on the same cases. Calibration of a planted statistical predictor cannot replace testing edits in simulated material.

Physical positive and negative controls. Before the task study, prepare paired fixtures with two or more planted copies and randomize the role labels supplied to the evaluator. Hide the construction from the observer. In the positive fixture replace every occurrence with its exact registered template. After restoring the initial coordinates and coefficients, verify identical solver inputs up to permutation. In a second fixture deliberately exchange high- and low-susceptibility roles under asymmetric loading. Retain examples in which that intervention has no effect. Their presence quantifies how often a sham would be uninformative. Require the evaluator to flag any purported substitution that changes the total site count or adds an unpriced support.

Negative controls on the real data. Shift complete response rows circularly by independent nonzero offsets within fit and selection panels 199 times. Regenerate proposals, registrations and the best model each time. Compare the observed score gain to the decoy distribution. The exceedance fraction is descriptive because the shifts need not be exchangeable under heterogeneous fixtures. Run the selector on orientation-scrambled and material-permuted development bodies as well. A nuisance that triggers false detection calls for a matching null model before confirmation.

Beyond equal point counts. Hard congruent masks may miss a function that travels through material or is sampled at varying density. A sensitivity analysis of the physical observer replaces assignment by a nonnegative transport matrix Π between volumes m, n with Π1 ≤ m, Π⊤1 ≤ n. At fixed transported mass τ minimize ∑︂ ij Πij (︁ ⃦ ⃦ ⃦RXi + t − X′ j ⃦ ⃦ ⃦ 2 + β ⃦ ⃦ ⃦c˜i − c˜ ′ j ⃦ ⃦ ⃦ 2 )︁ + λ ∑︂ ijpq ΠijΠpq(dip − d ′ jq) 2 . (J.2)

42


<!-- Page 43 -->

Use τ equal to .6, .8, 1 times the smaller volume, β = ℓ 2 and λ = 1/τ . Price unmatched mass and the transport description. Test on fresh panels. For moving memberships pia(t) allow ∑︁ a pia(t) ≤ 1 and penalize ∫︁ ∑︁ ia |p˙ia|dt only in the observer. Exchange material identities, then exchange the passing excitation pattern. A traveling wave may carry a reusable computation without a fixed object carrying it.

Minimality and hierarchy. Search nested subdivisions of surviving occurrences on a separate ex ploratory panel. Give each subunit the same replacement and changed-count tests. Define

Mε = {︃ m(T) : T passes its tests, L(T) ≤ inf Q passing L(Q) + ε }︃ . (J.3)

If nonempty, report the smallest tested transferable mass, shortest description and widest robust range of compositions. These can disagree. Compare a two-type hypothesis with separately priced masks and a hierarchy with a parent-to-child map. A repeated pair may explain the same evidence as two smaller repeats. Testing a removed child in a new parent separates them. If the only passing physical scale tracks h, classify the result as resolution dependent.

### K Engineering translation and exact checks

Consider translating a recovered response into rigid regions, drives and connection sites only after the tests of emergence. Require a persistent low-strain region before assigning a rigid link, an axis stable across new loads before proposing a bearing, and repeated transmission at the same patch before proposing a connector. Leave an unsupported feature unspecified. If the interface moves with the load, retain the material model. The following restricted problems check the translation. A motor in these calculations supplies no power to the primary experiment.

K.1 Scale under a fixed external load

At fixed density and geometric similarity, mass scales as D3 and moment of inertia as D5 . In the particle model, changing size at fixed h can also change the fraction of interacting surface sites. Estimate available moment against an imposed rotation before applying the following cubic-capacity model. Report when its premises fail.

Proposition 18 (The load tradeoff under uniform scaling). Consider geometrically similar mechanisms of length D with constant density, a fixed external payload at distance proportional to D, and a rotary drive whose available moment scales as kD3 . At a fixed horizontal pose let the self-weight and payload moments be aD4 and bD with a, b, k > 0. The required fraction of capacity

ρ(D) = aD + bD−2 k (K.1)

has a unique minimum at D∗ = (2b/a) 1/3 .

Proof. Mass scales as volume and the lever arm as length. Divide the two moments by capacity. The derivative is (a − 2bD−3 )/k and the second derivative is 6b/(kD4 ) > 0.

This calculation is a diagnostic for a fixed family. A changing copy count, sliding joint, new transmission, or different port offset changes the premises. The optimizer must resolve those choices jointly. The formula gives no preferred atom size in advance.

43


<!-- Page 44 -->

K.2 How the position of a connector changes the design

Consider a proposed rotor axis u through a and a tool attached at a point x on its moving piece. The instantaneous point velocity, power pairing and reflected torque from a force F and free moment M are

vx = ˙q u × (x − a), τload = u ⊤ (︁ (x − a) × F + M )︁ , F ⊤vx + M⊤uq˙ = τloadq.˙ (K.2)

Moving the connection changes the reachable velocity, the torque demand and the collision envelope at once. For a fixed force the position derivative is ∇xτload = F × u. The admissible surface perturbation is its projection through I − nn⊤. A change of connector location on a moving plate is therefore a mechanically meaningful optimization variable even if neither the motor nor the plate changes. Proposition 19 (A continuous placement test). Suppose one output directly provides positive tangential force F at speed v against a resistance, with stall torque T and no-load speed Ω. Neglect inertia and other torques. A connector at radial offset r > 0 can meet this demand under the linear torque–speed envelope exactly when F r2 − T r + T v/Ω ≤ 0. (K.3)

A feasible offset exists if and only if F v ≤ TΩ/4. When feasible the two endpoints are

r± = T ± √︁ T2 − 4F T v/Ω 2F . (K.4)

Proof. Tangential velocity requires angular speed v/r and moment F r. Substitute into F r ≤ T(1−v/(rΩ)) and multiply by positive r. The quadratic has positive roots precisely under the stated discriminant condition, counting a double root once.

Intersect the interval with supported surface patches and insertion clearances. For several prescribed demands served by the same mounting location, intersect all their intervals. If the surface misses that intersection, the search can move the axis, grow a supported flange, change the transmission, add a site, or use another copy. Exclusion applies only to this direct single-axis arrangement. It says nothing about a different multibody mechanism.

K.3 One type across incompatible tasks

Consider a separate finite diagnostic in which the evaluator reveals one task i ∈ T after a catalog is fixed. Each task can use a single design d with a permitted assembly a, policy π and uncertainty ξ. It incurs loss Li . Here simultaneous tasks have no resource coupling. Proposition 20 (Cost of commonality). For finite nonempty design and response sets define vi(d) = mina,π supξ Li(d, a, π, ξ), assigning +∞ to an empty response set. If V0 = maxi mind vi(d) is finite, then

V1 = min d max i vi(d) ≥ V0, V1 = V0 ⇐⇒ ⋂︂ i {d : vi(d) ≤ V0} ̸= ∅. (K.5)

The minimum number of distinct types needed for a threshold c is the minimum cardinality of a cover of T by the sets Sd(c) = {i : vi(d) ≤ c}, with value +∞ if the union misses a task.

Proof. For any fixed d, the maximum of the componentwise minima cannot exceed maxi vi(d). Minimizing proves the inequality. Equality is attained precisely by a design in every displayed sublevel set. Each admissible collection of types covers the tasks it can serve. Conversely assign each task to one of the covering types and use an attaining response for that pair. The assignment assumes no shared resource coupling between simultaneous tasks.

The diagnostic cover allows a different design to be drawn for each task. Our primary four-stage missions commit the entire body at launch. A cover for the diagnostic therefore supplies no guarantee about those missions.

44


<!-- Page 45 -->

What a proof of insufficiency would require.

Proposition 21 (A finite family bound from incompatible tasks). Suppose m disjoint events Aj in task space have masses pj . For each event let Dj be a superset of the primitive types that could solve even one task in the event. If the Dj are pairwise disjoint, a system that must pick one type for its entire mission before seeing the event has success at most 1 − ∑︁ j pj + maxj pj .

Proof. A fixed type belongs to at most one Dj . It must fail on the other events, even if the controller is omniscient after event revelation. Random selection before observing the event is a convex mixture of those bounds.

A serial-arm calculation cannot establish such a bound if a different topology can bypass the arm. The allowed grammar must appear in the proof. Seek pairs of tasks whose requirements force disjoint type sets under every legal load-sharing arrangement. A constructive witness would be stronger evidence against a universal primitive than a poor average from a single learner.

K.4 What scales with the number of repeated modules?

The gravitational cost of repetition. Consider a straight horizontal chain of n revolute joints and n identical links of length l, each of mass b, with distal joint mass m at each interior vertex and terminal mass mt . The proximal housing is supported. Let aτ > 0 be a safety factor and τ >¯ 0 a common torque limit. For the joint with k links downstream the moment magnitude is

T(k) = gl \[ mtk + b ∑︂ k

j=1 (j − 1 2 ) + m k ∑︂−1 j=1 j \]

= gl \[︃ b + m 2 k 2 + (︃ mt − m 2 )︃ k \]︃ . (K.6)

Theorem 22 (Static repetition limit). For b, m > 0, mt ≥ 0, a horizontal chain satisfies aτT(k) ≤ τ¯ at every joint exactly when

n ≤ nmax = ⌊︄ −B + √ B2 + 4AC 2A ⌋︄ , A = (b + m)/2, B = mt − m/2, C = ¯τ /(aτ gl). (K.7)

If reach L = nl is fixed instead and link mass is b = λl, the required base moment becomes

T(n) = gL(mt + λL/2 + m(n − 1)/2). (K.8)

Proof. The finite difference T(k + 1) − T(k) = gl\[mt + b(k + 1/2) + mk\] is positive for k ≥ 0. Hence the base alone binds. The positive root of An2 + Bn − C = 0 gives (K.7), and substituting l = L/n gives the fixed-reach expression.

At fixed reach the link contribution stays constant but every extra joint adds gLm/2. If the mass per joint changes with n, keeping that term bounded requires mn = O(n −1 ). Maintaining bounded torque per joint then demands attention to the available torque law as well. This is a counterexample to extrapolating graph composability into unbounded load-bearing capability. Separating redundancy from leverage. Compare three interventions. For fixed link length increase both n and L. For fixed reach decrease link length while preserving linear density. For fixed total joint mass also enforce (n − 1)mn = MJ for n > 1. For the third intervention the gravity bound is identical at the base, so residual differences arise from kinematics, velocities, inertia distribution, controller authority or numerical effects. Give every chain the same endpoint path and time horizon. Declare joint-limit and self-intersection rules before solving inverse kinematics. Count absent solutions separately from tracking failures.

45


<!-- Page 46 -->

K.5 A replayable translation record

Release the local axes, material-to-link map, swept volumes, center of mass and inertia for each inferred rigid piece. Give bearing seats, transmission, drive envelope and thermal assumptions for each proposed actuator. For each proposed port give its material support, frame, contact normal, permitted approach directions, load envelope and observed failure modes. Reconstruct masses, inertias and transforms using a second parser. Hold the world and task scale fixed. Charge all housings and connectors before comparing performance. A translation with extra independent motor channels is a different experiment.

### L Executable specification and release conditions

One versioned contract. The companion Python reference uses protocol version 2. An execution record is keyed by (H, e, a, ξ, N, s, z, v,solver, grid). A training worker may see only public task sources, a decoding budget, its own controller and its permitted design operations. The observer gets immutable arrays after nomination. The independent evaluator holds hidden seeds, stage predicates, randomized edits and outcome data. A null physical result suppresses the derived C, U, F or replacement records when those constructions are unavailable. Do not fabricate failed arms. Preserve intact, catalog, neutral and blind results. A failed legal attempt and an impossible measurement have different meanings.

Field and assembly. The reference exposes compact radial and irregular tetrahedral field evaluation, a design matrix for the four arms and five laws, and a catalog decoder for P, H only. A master bank with row offsets and integer type choices maps supplied proper poses to a sorted unlabeled cloud. The evaluator still needs to check the launch region, position jitter, energy, bit cost and source independence. E and N0 must use the same whole-field decoder. Sharing the force law is allowed. Passing a pose catalog to either of those two search workers changes their hypothesis.

Mechanics. The package gives the dilation kernel, pair energies and conservative derivatives for all five nominal internal laws and a diagnostic free-cloud stepper. The latter excludes fixture contact and cannot supply an official panel. Implement independent production midpoint and discrete-gradient solvers with external contacts, field evolution, director torques, sensor delay, event interpolation and work ledgers. The rigid-world, controller, packing and training services require implementation. Verify energy and angular momentum, label blindness, order stability and replay before task optimization.

Evidence. Use the independent physical selector and geometry-blind selectors on fit and selection data only. Each lock contains source lists, configuration identity, fit identity and masks. Produce independent official panels from a committed assay schedule. The evaluator must validate the acquisition lineage, restore timing and mask conventions, keep transfers separate and check the response units. File identities guard against accidental changes. They do not prove that an experiment was conducted correctly. The package computes the physical and functional intervals, triple contrast, replacement comparisons, catalog comparisons and paired pilot frequencies from complete records. Human or independent program review of the joint evidence is required before a scientific claim.

Computational limits. The dense reference observer accepts at most 2,048 sites. That software limit has no authority over the design search. At tier eight the theoretical mass bound is ⌊9.2/(8vh)⌋. Dense distances require 8n 2 bytes and all double-precision poses 24mn bytes for m probes. Confirmation predictions are batched, but the reference still loads panels in memory. Implement streaming, sparse or matrix-free estimation and independent agreement tests before attempting larger bodies. For the influence map write Kℓ = Y c⊤ ℓ (DD⊤ + .01I) −1D and apply it in factors. For a radial summary with retained weight S and omitted weight T, bounded inputs give an error at most 2T /(1 + S + T). With

46


<!-- Page 47 -->

cutoff R, T ≤ n exp\[−R2/(2s 2 )\]. Propagate these bounds through fitted coefficients or recompute close decisions exactly. A scale with insufficient computation is censored.

Readiness. The scientific protocol is prospective. File checks, sample counts and independent code paths can be reviewed without running a trajectory. Readiness for a full study additionally needs a measured capacity plan, numerical verification, concealed positive and negative controls, independent acquisition, an immutable source ledger and independent release of the hidden panels. The reference package has no end-to-end launch command. A readable configuration or passing the software checks cannot substitute for any of these requirements.

### References

\[1\] O. Sigmund. On the Design of Compliant Mechanisms Using Topology Optimization. Mechanics of Structures and Machines 25(4), 493–524, 1997. doi:10.1080/08905459708945415.

\[2\] S. Kriegman, D. Blackiston, M. Levin and J. Bongard. A scalable pipeline for designing reconfigurable organisms. PNAS 117(4), 1853–1859, 2020. doi:10.1073/pnas.1910837117.

\[3\] D. Matthews, A. Spielberg, D. Rus, S. Kriegman and J. Bongard. Efficient automatic design of robots. PNAS 120(41), e2305180120, 2023. doi:10.1073/pnas.2305180120.

\[4\] A. Zhao, J. Xu, M. Konaković Luković, J. Hughes, A. Spielberg, D. Rus and W. Matusik. RoboGrammar: Graph Grammar for Terrain-Optimized Robot Design. ACM Transactions on Graphics 39(6), 2020. doi:10.1145/3414685.3417831.

\[5\] J. Külz, M. Mayer and M. Althoff. Timor Python: A Toolbox for Industrial Modular Robotics. IEEE/RSJ IROS, 2023. doi:10.1109/IROS55552.2023.10341935.

\[6\] M. Mayer, J. Külz and M. Althoff. CoBRA: A Composable Benchmark for Robotics Applications. arXiv:2203.09337.

\[7\] Y. Hu, L. Anderson, T.-M. Li, Q. Sun, N. Carr, J. Ragan-Kelley and F. Durand. DiffTaichi: Differen tiable Programming for Physical Simulation. arXiv:1910.00935.

47

