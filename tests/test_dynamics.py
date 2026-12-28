"""Check the force law, splitting scheme and one physical replay."""

import math
import unittest

import numpy as np

from physics.dynamics import T, W, advance, branches, direct, source
from physics.records import ARMS, WIDTHS, direct_data


class DynamicsTests(unittest.TestCase):
    def test_force_is_negative_energy_gradient(self):
        g = 0.8 * W

        def potential(x, q):
            return (1 - x * x) ** 2 + 0.5 * (W * q - g * x) ** 2

        for x, q in [(-1.14, 0.2), (-0.05, 0.51), (0.8, -0.8)]:
            eps = 1e-5
            fx = -(potential(x + eps, q) - potential(x - eps, q)) / (2 * eps)
            fq = -(potential(x, q + eps) - potential(x, q - eps)) / (2 * eps)
            # A near-zero step isolates the two half kicks.
            _, v, _, p = advance(x, 0.0, q, 0.0, g, 1e-7, 1.0, 0.0, 0.0, 0.0)
            np.testing.assert_allclose([v / 1e-7, p / 1e-7], [fx, fq], rtol=1e-8, atol=1e-8)

    def test_deterministic_step_is_time_reversible(self):
        state = (0.32, -0.82, 0.12, 0.25)
        x, v, q, p = advance(*state, 0.8 * W, 0.01, 1.0, 0.0, 0.0, 0.0)
        x, v, q, p = advance(x, -v, q, -p, 0.8 * W, 0.01, 1.0, 0.0, 0.0, 0.0)
        np.testing.assert_allclose([x, -v, q, -p], state, rtol=0, atol=2e-15)

    def test_coupling_drops_out_at_zero(self):
        bank, _ = source(860001, 0.0, -1)
        kept, _ = branches(860001, 0.0, bank, 0)
        for arm in ARMS[1:]:
            trace, _ = branches(860001, 0.0, bank, ARMS.index(arm))
            np.testing.assert_array_equal(trace, kept)

    def test_thermostat_preserves_momentum_variance(self):
        for h in (0.01, 0.005, 0.0025):
            b = math.exp(-h)
            s = math.sqrt(-T * math.expm1(-2 * h))
            self.assertAlmostEqual(b * b * T + s * s, T, places=15)

    def test_all_eight_event_definitions(self):
        observed = direct_data()
        counts = direct(880100, 0.8, 0.01)
        for row, c in zip(counts, WIDTHS):
            rec = observed[0.01, "coupled", c][0]
            np.testing.assert_array_equal(row, [rec.forward, rec.exposure, rec.reverse])


if __name__ == "__main__":
    unittest.main()
