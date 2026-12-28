"""Scientific and data integrity checks using only the standard library."""

import math
import unittest
from statistics import fmean

from physics.estimates import growth, points, verify
from physics.records import (
    ARMS,
    BLOCKS,
    WIDTHS,
    Observation,
    direct_data,
    flux_data,
    mean_rate,
    passage,
    pooled,
)


class RateTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.direct = direct_data()
        cls.sources = flux_data()
        cls.values = points(cls.direct, cls.sources)

    def test_independent_units(self):
        seen = set()
        for h in BLOCKS:
            for arm in ("free", "coupled"):
                sample = {r.seed for r in self.direct[h, arm, 0.8]}
                self.assertEqual(len(sample), 32)
                for c in WIDTHS:
                    self.assertEqual(sample, {r.seed for r in self.direct[h, arm, c]})
                self.assertTrue(sample.isdisjoint(seen))
                seen.update(sample)
        self.assertEqual(len(seen), 192)
        sources = [s.seed for group in self.sources.values() for s in group]
        self.assertEqual(len(set(sources)), 336)
        self.assertTrue(seen.isdisjoint(sources))

    def test_direct_weights_time_at_risk(self):
        runs = (Observation(1, 1, 10, 1), Observation(2, 1, 90, 1))
        self.assertAlmostEqual(pooled(runs, 0.01), 2.0)
        for arm, n, exposure in [("free", 1101, 47286543), ("coupled", 852, 47744192)]:
            runs = self.direct[0.01, arm, 0.8]
            self.assertEqual(sum(x.forward for x in runs), n)
            self.assertEqual(sum(x.exposure for x in runs), exposure)
        self.assertAlmostEqual(
            self.values["direct/h=0.01/c=0.8"], (852 / 47744192) / (1101 / 47286543), places=14
        )

    def test_passage_has_two_forward_crossings(self):
        times, x, crossings = passage()
        self.assertEqual(crossings, [262, 413])
        self.assertAlmostEqual(times[-1], 5.84)
        self.assertEqual(sum(x[i - 1] < 0.8 <= x[i] for i in range(1, len(x))), 1)

    def test_flux_uses_mean_of_source_products(self):
        for group in self.sources.values():
            manual = []
            for s in group:
                rate = s.exits / (0.01 * s.exposure)
                for stage in s.stages["keep"]:
                    rate *= stage.hits / 4096
                manual.append(rate)
            self.assertAlmostEqual(mean_rate(group), fmean(manual), places=15)
            product_of_means = fmean(s.flux for s in group) * fmean(
                s.probability() for s in group
            )
            self.assertGreater(abs(product_of_means - mean_rate(group)), 1e-12)

    def test_zero_coupling_is_a_negative_control(self):
        for source in self.sources["free"]:
            for arm in ARMS:
                self.assertEqual(source.stages[arm], source.stages["keep"])

    def test_redraw_directions_recur(self):
        for name in ("repeat", "fresh"):
            src = self.sources[name]
            self.assertGreater(mean_rate(src, "q"), mean_rate(src))
            self.assertLess(mean_rate(src, "p"), mean_rate(src))
            self.assertGreater(mean_rate(src, "both"), mean_rate(src))

    def test_saddle_growth_satisfies_characteristic_equation(self):
        for a in (0.0, 0.1, 0.8, 1.0):
            rate = growth(a)
            z = rate**2 + rate
            self.assertGreater(rate, 0.0)
            self.assertAlmostEqual(z - 4 + 8 * a * a * z / (z + 8), 0.0, places=13)

    def test_edition_estimates(self):
        self.assertEqual(len(self.values), 72)
        verify(self.values)


if __name__ == "__main__":
    unittest.main()
