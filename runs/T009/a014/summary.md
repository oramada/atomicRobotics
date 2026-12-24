# T009 overall summary

Task: T009 three-particle multi-contact friction and spin accuracy diagnosis
and time-step control verification. All twelve sections addressed; attempts
a001-a014; ledgers E000294 onward. T008 all_layer2_pass remains False; no
T006/T007/T008 or review files, author code or manuscript were modified; no
Git or Overleaf actions; no fourth particle.

## Main results

1. Errata (a001): T008 exp6 grid-3 signed driving work: sum of per-particle
   discrete negative driving works is -1.6528992085715233e-9 J; per-step
   aggregate-sum-then-negative-part is 0 J; neither is a proven
   continuous-time integral.
2. High-accuracy reference (a002): g3-g7 on exp5 with all limits halved each
   level; g3/g4 reproduce T008 to 0.0; convergence passes in both historical
   17-point and dense tables; g7 (k 4.8828125e-6) accepted as provisional
   reference. D67 dense x 3.50e-9, v 9.48e-6, w 9.65e-4, z 6.72e-8; historical
   D67 w 1.82e-5.
3. Early phase (a003): dense error concentrates in t <= 0.3125 ms (time shares
   0.99-0.9997 for pairs 45/56/67; 10/12 pair-field maxima before 3.125e-4 s);
   spin sign reversals within one 4.88e-6 step; slip enters the regularised
   zone from 2.93e-5 s; torque cancellation; total energy residual 6.9e-10 J
   while kinetic component errors are 3.7e-8 J.
4. Factor controls (a004-a007): friction necessary for spin divergence;
   initial spin, compression and pair multiplicity each contribute; single
   processed pair still shows early peak; friction-spin interaction is
   non-multiplicative.
5. Control formula audit (a008): existing k*omega_loc, k*lambda_loc and
   predicted relative motion omit velocity-dependent dissipation. Derived and
   FD-verified Lambda_f = max_i sum_incident [kf*kappa + cnd*2/m]; at g7
   k*Lambda_f up to 8.7, 39-48 percent of accepted substeps above 0.2;
   pointwise not interval bound; implicit midpoint amplification analysis
   suggests x <= 1 rather than 0.2 as accuracy target.
6. Strategies (a009-a011): T009-A uniform g6 is cheapest passing scheme
   (737 substeps, 10.09 s); T009-B diagnostic early window passes trivially
   (485 substeps, 11.74 s); T009-C friction-aware candidate passes accuracy
   and is grid-converged (c_g3 vs c_g4 w 2.3e-13) but costs 2836-2877
   substeps and 71-73 s (3.6-3.8x g7, 7x g6). Therefore C is accuracy-valid
   and diagnostic of the missing rate, but not a low-cost method at 1e-2
   tolerance.
7. Regression (a012-a013): candidate keeps exp2 mirror and exp4 C3 symmetry,
   keeps exp1 two-particle degeneracy (far particle exactly inert, candidate
   g3 vs baseline g3 w 6.0e-5), preserves energy/state gates, adds no Newton
   failures beyond baseline exp6, is bit-identical on exp6 g3 where the bound
   does not bind, and removes baseline grid sensitivity on the new pre-frozen
   R1 asymmetric friction-spin case (baseline g3-g4 w 7.0e-2 vs candidate
   3.8e-13). Cost overhead 1.0-2.0x substeps and 1.1-3.2x wall; wall flag
   raised on exp4 (3.22x) and exp1 (3.07x); zero-slip symmetric cases pay
   1.6-1.8x substeps for the conservative low-slip bound.

## Deliverables

a014/handoff.md (eight sections), this summary, manifest_index.md.
Each attempt a001-a013 contains frozen hashes, raw runs or analysis tables,
and a verified SHA256SUMS.txt. No new task is started; this handoff awaits
independent review.
