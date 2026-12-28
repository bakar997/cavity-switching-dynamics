"""Independent spin-triplet construction and numerical checks for spectrum.py."""

import unittest

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar

from physics.spectrum import Cavity, EPSILON_SCALE, THETA, contrast, perturbation, response


def triplet_pair(omega_c, omega_q=1.0, n_max=10):
    """Assemble the symmetric-spin sector directly, including the probe operator.

    The antisymmetric spin state is uncoupled, with energies n*omega_c.
    It contributes one level below the pair. The target indices are therefore
    2 and 3 within the triplet sector. Couplings use the nominal parameters.
    """
    size = 3 * (n_max + 1)
    matrix = np.zeros((size, size))
    quadrature = np.zeros_like(matrix)
    flip = np.sqrt(1.5)  # sqrt(2) cos(pi/6)
    block = 0.1 * np.array([[-1, flip, 0], [flip, 0, flip], [0, flip, 1]])
    for n in range(n_max + 1):
        here = slice(3 * n, 3 * n + 3)
        matrix[here, here] = np.diag(n * omega_c + omega_q * np.arange(-1, 2))
        if n:
            previous = slice(3 * n - 3, 3 * n)
            matrix[here, previous] = matrix[previous, here] = np.sqrt(n) * block
            quadrature[here, previous] = quadrature[previous, here] = np.sqrt(n) * np.eye(3)
    energies, states = eigh(matrix, driver="evr", subset_by_index=(0, 3))
    weights = (states[:, 2:4].T @ quadrature @ states[:, 0]) ** 2
    return energies[2:4] - energies[0], weights


def independent_minimum():
    """Minimize the gap in the smaller sector directly, without derivatives."""

    def gap(offset):
        levels, _ = triplet_pair(1.98 + offset)
        return levels[1] - levels[0]

    fit = minimize_scalar(
        gap, method="bounded", bounds=(-0.08, 0.08), options={"xatol": 1e-13}
    )
    if not fit.success:
        raise RuntimeError(fit.message)
    return 1.98 + fit.x, fit.fun


class SpectrumChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model = Cavity()
        cls.center = cls.model.minimum()

    def test_free_oscillator_and_qubits(self):
        model = Cavity(coupling=0)
        for wc in (1.91, 2.04):
            pair = model.pair(wc)
            np.testing.assert_allclose([pair["lower"], pair["upper"]], sorted([wc, 2.0]))
            self.assertAlmostEqual(pair["weight_lower"], float(wc < 2))
            self.assertAlmostEqual(pair["weight_upper"], float(wc > 2))

    def test_virtual_path_formula(self):
        for coupling, angle in [(0.1, THETA), (0.04, 0.28), (0.06, 0.0)]:
            estimate = perturbation(Cavity(coupling=coupling, theta=angle))
            cos_sq = np.cos(angle) ** 2
            self.assertAlmostEqual(estimate["omega_c"], 2 - 8 * coupling**2 * cos_sq / 3)
            self.assertAlmostEqual(
                estimate["matrix_element"], -8 * coupling**3 * cos_sq * np.sin(angle) / 3
            )

    def test_weak_coupling_scaling(self):
        errors = []
        for coupling in (0.025, 0.05, 0.1):
            model = Cavity(coupling=coupling)
            numerical = model.pair(model.minimum())["gap"]
            errors.append(abs(numerical / (2 * coupling**3) - 1))
        self.assertLess(errors[0], 0.002)
        np.testing.assert_allclose(np.divide(errors[1:], errors[:-1]), 4, rtol=0.03)

    def test_controls(self):
        parity_model = Cavity(theta=0)
        rwa = Cavity(rwa=True)
        for model in (parity_model, rwa):
            self.assertLess(abs(model.parity_crossing()["gap"]), 1e-12)
        sectors = rwa.excitations[:, None] != rwa.excitations[None, :]
        self.assertFalse(np.any(rwa.interaction[sectors]))
        self.assertTrue(np.any(parity_model.interaction[sectors]))
        with self.assertRaises(ValueError):
            self.model.parity_crossing()

    def test_independent_triplet_minimization(self):
        location, gap = independent_minimum()
        self.assertAlmostEqual(location, self.center, delta=2e-8)
        self.assertAlmostEqual(gap, self.model.pair(self.center)["gap"], delta=1e-12)
        self.assertLess(self.model.gap_slope(self.center - 1e-6, 1, self.model.photons), 0)
        self.assertGreater(self.model.gap_slope(self.center + 1e-6, 1, self.model.photons), 0)

    def test_independent_triplet_weights_and_levels(self):
        for q in (0.994, 0.997, 1, 1.003, 1.006):
            pair = self.model.pair(self.center, q)
            levels, weights = triplet_pair(self.center, q)
            np.testing.assert_allclose(
                [pair["lower"], pair["upper"]], levels, rtol=0, atol=1e-12
            )
            np.testing.assert_allclose(
                [pair["weight_lower"], pair["weight_upper"]], weights, rtol=0, atol=1e-10
            )

    def test_photon_cutoffs(self):
        for n_max in (6, 8, 16):
            larger = Cavity(n_max)
            self.assertAlmostEqual(larger.minimum(), self.center, delta=1e-12)
            for q in (0.994, 0.997, 1, 1.003, 1.006):
                target = self.model.pair(self.center, q)
                pair = larger.pair(self.center, q)
                for key in target:
                    self.assertAlmostEqual(pair[key], target[key], delta=1e-10)

    def test_fixed_cavity_scan(self):
        rows = [response(self.model, self.center, i / 100000) for i in range(-600, 601)]
        self.assertTrue(np.all(np.diff([contrast(row) for row in rows]) > 0))
        self.assertEqual(np.argmin([row["gap"] for row in rows]), 600)
        self.assertAlmostEqual(
            rows[900]["lower"] - rows[300]["lower"], 0.00600253844933, delta=1e-11
        )
        self.assertEqual(rows[300]["epsilon"], -EPSILON_SCALE)
        self.assertEqual(rows[900]["epsilon"], EPSILON_SCALE)


if __name__ == "__main__":
    unittest.main()
