"""T001/T002 regression checks for Appendix B.1, not a time integration test."""
import unittest
from pathlib import Path

import numpy as np

from atomlab import material, substrates
from atomlab.io import config


P = config(Path(__file__).resolve().parents[1] / 'protocol.json')['physics']
S = 2 * P['h']  # Sum of radii at fixed z = 0.
NORMAL = np.array([0.6, 0.8, 0.0])  # From particle i to particle j.
Z = np.zeros(2)
BONDS = ((1, 1), (0, 1))


def positions(q):
    return np.array([np.zeros(3), S * q * NORMAL])


def energy(x, b):
    return substrates.potential('dilation', x[1] - x[0], Z, b, P)


def static_pair(x, b):
    # Zero relative motion removes damping. Do not integrate the returned rate.
    c = np.ones((2, 4))  # b, chi, eta, kappa
    c[:, 0] = b
    return material.internal(x, np.zeros_like(x), np.zeros_like(x), Z, c,
                             u=0.0, gamma=1.0, p=P)


class PairPhysics(unittest.TestCase):
    def test_reference_energy_and_radial_force(self):
        # T001 reference values: (energy, signed force on i along NORMAL).
        # Compression retains the binding energy but not an extra adhesive force.
        cases = {
            0.9: ((0.0017727623456790123, -0.8573388203017833),
                  (0.0019290123456790123, -0.8573388203017833)),
            1.0: ((-0.00015625, 0.0), (0.0, 0.0)),
            1.1: ((-0.000087890625, 0.0234375), (0.0, 0.0)),
            1.2: ((0.0, 0.0), (0.0, 0.0)),
            1.3: ((0.0, 0.0), (0.0, 0.0)),
        }
        for q, expected in cases.items():
            x = positions(q)
            for b, (u, radial) in zip(BONDS, expected, strict=True):
                with self.subTest(q=q, b=b):
                    pair = substrates.conservative('dilation', x[1] - x[0], Z, b, P)
                    body = static_pair(x, b)
                    for actual in (energy(x, b), pair['energy'], body['energy']):
                        self.assertAlmostEqual(actual, u, delta=1e-12 + 1e-9 * abs(u))
                    for force in (pair['force_i'], body['force'][0]):
                        np.testing.assert_allclose(force, radial * NORMAL, atol=1e-12, rtol=1e-9)

    def test_balance_and_relabeling(self):
        for q in (0.9, 1.0, 1.1, 1.2, 1.3):
            x = positions(q)
            for b in BONDS:
                with self.subTest(q=q, b=b):
                    original = static_pair(x, b)
                    swapped = static_pair(x[::-1], b[::-1])
                    forces = original['force']
                    self.assertLessEqual(np.linalg.norm(forces.sum(axis=0)), 1e-10)
                    self.assertLessEqual(np.linalg.norm(swapped['force'][::-1] - forces), 1e-10)
                    self.assertAlmostEqual(swapped['energy'], original['energy'], delta=1e-12)
                    reverse = substrates.conservative('dilation', x[0] - x[1], Z, b[::-1], P)
                    self.assertLessEqual(np.linalg.norm(reverse['force_i'] - forces[1]), 1e-10)

    def test_force_is_negative_energy_gradient(self):
        # Two particles x three axes x two steps x three smooth q values x two bonds.
        for q in (0.9, 1.1, 1.3):
            x = positions(q)
            for b in BONDS:
                forces = static_pair(x, b)['force']
                for step in (S * 1e-5, S * 1e-6):
                    for point, axis in np.ndindex(2, 3):
                        with self.subTest(q=q, b=b, step=step, point=point, axis=axis):
                            offset = np.zeros_like(x)
                            offset[point, axis] = step
                            estimate = (energy(x - offset, b) - energy(x + offset, b)) / (2 * step)
                            force = forces[point, axis]
                            self.assertAlmostEqual(estimate, force, delta=1e-7 + 1e-5 * abs(force))

    def test_one_sided_limits(self):
        # At each join the slope is zero, but the curvature can jump.
        for q in (1.0, 1.2):
            for b in BONDS:
                center = energy(positions(q), b)
                for dq in (-1e-7, 1e-7):
                    with self.subTest(q=q, b=b, dq=dq):
                        x = positions(q + dq)
                        slope = (energy(x, b) - center) / dq
                        self.assertLessEqual(abs(slope), 1e-6)
                        # dU/dq = S * radial force. On either smooth side the
                        # endpoint derivative is twice the secant up to O(dq^2).
                        pair = substrates.conservative('dilation', x[1] - x[0], Z, b, P)
                        for force in (pair['force_i'], static_pair(x, b)['force'][0]):
                            self.assertAlmostEqual(S * (force @ NORMAL), 2 * slope, delta=1e-10)
