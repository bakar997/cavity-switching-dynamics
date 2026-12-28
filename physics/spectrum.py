"""Static two-qubit spectrum, in units of the *unshifted* qubit frequency.

Implements Garziano et al. (2016), doi:10.1103/PhysRevLett.117.043601,
Eq. (1), Fig. 2, and an illustrative fixed-cavity frequency perturbation.
Run with Python 3.10+, NumPy and SciPy. See METHODS.md for definitions.
"""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

COUPLING = 0.1
THETA = np.pi / 6
N_MAX = 12
WINDOW = (1.90, 2.06)
EPSILON_SCALE = 0.003
GG1, EE0 = 4, 3  # Photon index first, then gg, ge, eg, ee within each block.


class Cavity:
    """One oscillator truncated at photon n_max and two identical two-level systems."""

    def __init__(self, n_max=N_MAX, coupling=COUPLING, theta=THETA, rwa=False):
        if n_max < 1:
            raise ValueError("The basis must contain at least zero and one photon.")
        self.n_max = n_max
        n = np.arange(n_max + 1)
        a = np.diag(np.sqrt(n[1:]), 1)
        self.probe = np.kron(a + a.T, np.eye(4))
        self.photons = np.repeat(n, 4)
        self.spin = np.tile([-1, 0, 0, 1], n.size)  # (Z1 + Z2)/2
        self.excitations = self.photons + self.spin + 1
        self.parity = (-1) ** self.excitations
        raise_one = np.array([[0, 0], [1, 0]])
        raise_sum = np.kron(raise_one, np.eye(2)) + np.kron(np.eye(2), raise_one)
        if rwa:
            exchange = np.kron(a, raise_sum)
            self.interaction = coupling * np.cos(theta) * (exchange + exchange.T)
        else:
            transverse = np.cos(theta) * (raise_sum + raise_sum.T)
            longitudinal = np.sin(theta) * np.diag([-2, 0, 0, 2])
            self.interaction = coupling * np.kron(a + a.T, transverse + longitudinal)

    def hamiltonian(self, omega_c, omega_q=1.0):
        return self.interaction + np.diag(omega_c * self.photons + omega_q * self.spin)

    def pair(self, omega_c, omega_q=1.0):
        """Return levels 3 and 4 relative to the dressed ground, and their weights."""
        energies, vectors = np.linalg.eigh(self.hamiltonian(omega_c, omega_q))
        lower, upper = energies[3:5] - energies[0]
        states = vectors[:, 3:5]
        probe_weights = np.square(states.T @ self.probe @ vectors[:, 0])
        bare_weights = np.square(states[GG1])
        return dict(
            lower=lower,
            upper=upper,
            gap=energies[4] - energies[3],
            weight_lower=probe_weights[0],
            weight_upper=probe_weights[1],
            bare_lower=bare_weights[0],
            bare_upper=bare_weights[1],
        )

    def gap_slope(self, omega_c, omega_q, diagonal):
        """Hellmann-Feynman derivative for a diagonal change to H."""
        _, vectors = np.linalg.eigh(self.hamiltonian(omega_c, omega_q))
        return diagonal @ (vectors[:, 4] ** 2 - vectors[:, 3] ** 2)

    def minimum(self):
        """Locate the avoided crossing while scanning the cavity at omega_q=1."""
        return brentq(lambda w: self.gap_slope(w, 1, self.photons), *WINDOW, xtol=1e-14)

    def parity_crossing(self):
        """Find a true crossing using independent, opposite-parity subspaces."""
        if np.any(self.interaction[self.parity[:, None] != self.parity[None, :]]):
            raise ValueError("This Hamiltonian mixes the two parity sectors.")
        even = np.flatnonzero(self.parity == 1)
        odd = np.flatnonzero(self.parity == -1)

        def difference(omega_c):
            matrix = self.hamiltonian(omega_c)
            e_even = np.linalg.eigvalsh(matrix[np.ix_(even, even)])
            e_odd = np.linalg.eigvalsh(matrix[np.ix_(odd, odd)])
            return e_even[1] - e_odd[2]

        frequency = brentq(difference, *WINDOW, xtol=1e-14)
        return dict(omega_c=frequency, gap=self.pair(frequency)["gap"])


def perturbation(model):
    """Evaluate the virtual-state sums in the degenerate bare subspace."""
    if model.n_max < 2:
        raise ValueError("Second and third order require virtual two-photon states.")
    energy = 2 * model.photons + model.spin
    outside = energy != energy[GG1]
    denominator = energy[GG1] - energy[outside]
    v_i = model.interaction[outside, GG1]
    v_f = model.interaction[outside, EE0]
    delta_i = np.sum(v_i**2 / denominator)
    delta_f = np.sum(v_f**2 / denominator)
    third = (
        (v_f / denominator) @ model.interaction[np.ix_(outside, outside)] @ (v_i / denominator)
    )
    return dict(
        shift_gg1=delta_i,
        shift_ee0=delta_f,
        omega_c=2 + delta_f - delta_i,
        matrix_element=third,
        gap=2 * abs(third),
    )


def response(model, omega_c, epsilon):
    """No change to omega_c, coupling, angle or the reference unit in this scan."""
    return dict(
        epsilon=epsilon,
        x=epsilon / EPSILON_SCALE,
        omega_q=1 + epsilon,
        **model.pair(omega_c, 1 + epsilon)
    )


def contrast(row):
    low, high = row["weight_lower"], row["weight_upper"]
    return (low - high) / (low + high)


def scan_diagnostics(model, omega_c, rows):
    """Distinguish the second scan's minimum from the original cavity minimum."""

    def slope(x):
        return model.gap_slope(omega_c, 1 + EPSILON_SCALE * x, model.spin)

    def at_x(x):
        return response(model, omega_c, EPSILON_SCALE * x)

    x_min = brentq(slope, -2, 2, xtol=1e-13)
    x_equal = brentq(lambda x: contrast(at_x(x)), -2, 2, xtol=1e-13)
    contrasts = [contrast(row) for row in rows]
    return dict(
        minimum=at_x(x_min),
        x_equal_weight=x_equal,
        contrast_at_x_minus2_minus1_0_1_2=contrasts[::300],
        minimum_contrast_step=np.min(np.diff(contrasts)),
    )


def write_rows(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def calculate(directory):
    directory.mkdir(exist_ok=True, parents=True)
    model = Cavity()
    center = model.minimum()
    at_center = model.pair(center)
    perturbative = perturbation(model)
    cutoffs = []
    # n_max=1 discards required virtual paths and produces a degeneracy.
    # Individual weights of a degenerate pair depend on the basis chosen.
    for cutoff in [2, 3, 4, 5, 6, 8, 10, N_MAX, 16]:
        basis = Cavity(cutoff)
        location = basis.minimum()
        cutoffs.append(dict(n_max=cutoff, omega_c=location, **basis.pair(location)))
    write_rows(directory / "cutoffs.csv", cutoffs)

    # Include the stationary point explicitly as well as a uniform cavity grid.
    cavities = np.sort(np.append(np.linspace(*WINDOW, 801), center))
    scan = [dict(omega_c=w, **model.pair(w)) for w in cavities]
    write_rows(directory / "cavity.csv", scan)

    rows = [response(model, center, i / 100000) for i in range(-600, 601)]
    write_rows(directory / "response.csv", rows)
    minus, plus = rows[300], rows[900]
    printed_gap = 1.97e-3
    summary = dict(
        units="Angular frequencies divided by the unshifted qubit frequency",
        coupling=COUPLING,
        theta_radians=THETA,
        n_max=N_MAX,
        optimum=dict(omega_c=center, **at_center),
        perturbative=perturbative,
        gap_fractional_difference=(at_center["gap"] / perturbative["gap"]) - 1,
        paper_printed_gap=printed_gap,
        gap_fractional_difference_from_print=(at_center["gap"] / printed_gap) - 1,
        parity_control=Cavity(theta=0.0).parity_crossing(),
        rotating_wave_control=Cavity(rwa=True).parity_crossing(),
        eps_minus=minus,
        eps_plus=plus,
        lower_change_plus_minus=plus["lower"] - minus["lower"],
        upper_change_plus_minus=plus["upper"] - minus["upper"],
        fixed_cavity_scan=scan_diagnostics(model, center, rows),
    )
    report = json.dumps(summary, indent=2, allow_nan=False)
    (directory / "summary.json").write_text(report + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/optics"))
    args = parser.parse_args()
    print(json.dumps(calculate(args.out), indent=2))
