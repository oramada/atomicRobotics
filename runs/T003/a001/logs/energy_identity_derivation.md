# Derivation made before implementation: Velocity Verlet step energy identity

Task T003, WB, attempt runs/T003/a001. Written before src/energy_accounting.py.

Let a be one particle with mass m, force F0 = F(x0), F1 = F(x1), x0, x1 start and end positions of step n to n+1, dt step size.

Velocity Verlet updates:
  v_half = v0 + (dt/2) * (F0/m)
  x1 = x0 + dt * v_half
  v1 = v_half + (dt/2) * (F1/m)

Kinetic energy change for this particle:
  dKE = (1/2) m (v1.v1 - v0.v0) = (1/2) m (v1 - v0).(v1 + v0)

Differences and sums:
  v1 - v0 = (dt/2) * (F0 + F1)/m
  v1 + v0 = 2*v_half + (dt/2) * (F1 - F0)/m

Substitute:
  dKE = (1/2) m * (dt/2) * ((F0+F1)/m) . (2*v_half + (dt/2)*(F1-F0)/m)
      = (dt/2) * (F0+F1) . v_half + (dt^2 / (8 m)) * (F0+F1).(F1-F0)
      = (dt*v_half) . (F0+F1)/2 + (dt^2 / (8 m)) * (|F1|^2 - |F0|^2)
      = (x1 - x0) . (F0 + F1)/2 + (dt^2 / (8 m)) * (|F1|^2 - |F0|^2).

Since (F0+F1).(F1-F0) = F1.F1 - F0.F0 - F0.F1 + F1.F0 = |F1|^2 - |F0|^2 because the dot product is symmetric.

Summing over both particles a in {i, j} adds the potential change U1 - U0:
  E1 - E0 = (U1 - U0) + sum_a (x1-x0).(F0+F1)/2 + dt^2 * sum_a (|F1|^2 - |F0|^2)/(8 m_a).

With equal masses m_i = m_j = m the last term is dt^2/(8m) * [|F_i1|^2 - |F_i0|^2 + |F_j1|^2 - |F_j0|^2].

Over a fixed-dt run the last term telescopes exactly:
  sum_{n=0}^{N-1} (dt^2/(8m)) sum_a (|F_a,n+1|^2 - |F_a,n|^2)
  = (dt^2/(8m)) sum_a (|F_a,N|^2 - |F_a,0|^2).
This is an endpoint boundary term, not work injected at every step.

No trajectory is changed by this accounting; the left side is read from the recorded E column and the right side is computed from recorded x, F, U, dt.
