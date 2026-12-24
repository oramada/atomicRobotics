# T011 a001 duration analysis (isolated particle, formal material law)

Formal law: v_h eta_i dz_i/dt = v_h chi_i gamma_i u - v_h kappa_i z_i (no pair terms),
so z_iso(t) = (chi_i gamma_i u / kappa_i)(1 - exp(-kappa_i t / eta_i)),
tau_i = eta_i / kappa_i, steady value z_ss = chi_i gamma_i u / kappa_i.

MAT_S: eta=1.2 s, kappa=1.0 1/s -> tau=1.200 s; u=0.15, gamma=1 -> z_ss=0.120000; initial slope dz/dt(0)=0.1000 1/s; at 5 ms z=4.989597786e-04 s (fraction 0.004158 of steady); 5 ms is 0.00417 of tau.
MAT_D: eta=0.6 s, kappa=2.0 1/s -> tau=0.300 s; u=0.15, gamma=1 -> z_ss=0.037500; initial slope dz/dt(0)=0.1250 1/s; at 5 ms z=6.198204817e-04 s (fraction 0.016529 of steady); 5 ms is 0.01667 of tau.

Short-time slope is larger for MAT_D (0.125 /s) than MAT_S (0.100 /s); long-time steady value is larger for MAT_S (0.12 vs 0.0375). Exact crossing at t=0.191157425 s (z=0.017670921). A 5 ms window sees only 0.4167 percent of tau_S and 1.6667 percent of tau_D, so 5 ms cannot establish long-time order, recovery or periodic steady state.

Consequences for T011 design (recorded before any new coupled run): use staged horizons; 5 ms is a contact-transient window; 0.3-0.6 s samples about 0.25-0.5 tau_S and 1-2 tau_D; 1.2 s samples 1 tau_S; no claim of steady state before several tau.
