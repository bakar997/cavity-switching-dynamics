"""Closed-system transfer, independent of the classical simulations. No drive or dissipation."""

import argparse
import json
from pathlib import Path

import numpy as np

from .spectrum import Cavity, EE0, GG1


def propagate(model, w, t_star, grid):
    """Population of the two bare states under the complete truncated Hamiltonian."""
    eig, basis = np.linalg.eigh(model.hamiltonian(w))
    # <out|U(t)|gg,1> in a complete truncated basis. Work in chunks.
    ps = []
    norm_error = 0.0
    for u in np.array_split(grid, 24):
        coefficients = basis[GG1, :] * np.exp(-1j * np.outer(u * t_star, eig))
        pop = abs(coefficients @ basis.T) ** 2
        norm_error = max(norm_error, abs(pop.sum(axis=1) - 1).max())
        ps.append(pop[:, [GG1, EE0]])
    assert norm_error < 2.0e-13
    return np.concatenate(ps), float(norm_error)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/optics"))
    where = parser.parse_args().out
    where.mkdir(exist_ok=True, parents=True)
    model = Cavity()
    w = model.minimum()
    gap = model.pair(w)["gap"]
    t_star = np.pi / gap
    s = np.linspace(0.0, 2.0, 20001)
    pop, err = propagate(model, w, t_star, s)
    fine, _ = propagate(Cavity(n_max=16), w, t_star, s)
    rwa, _ = propagate(Cavity(rwa=True), w, t_star, s)
    sym, _ = propagate(Cavity(theta=0.0), w, t_star, s)
    approx = np.sin(s * np.pi / 2) ** 2
    assert np.max(rwa[:, 1]) < 1.0e-18 and np.max(sym[:, 1]) < 1.0e-18
    assert np.max(abs(pop - fine)) < 1.0e-5
    assert abs(pop[0, 0] - 1.0) < 1.0e-13 and pop[0, 1] < 1.0e-24
    i = int(np.argmax(pop[:, 1]))
    report = dict(
        omega_c=w,
        gap=gap,
        nominal_time=t_star,
        P_ee0_at_nominal=pop[len(s) // 2, 1],
        max_on_grid=pop[i, 1],
        peak_time_on_grid=s[i] * t_star,
        P_gg1_at_nominal=pop[len(s) // 2, 0],
        max_outside_pair=np.max(1 - pop.sum(axis=1)),
        max_norm_error=err,
        max_change_cutoff16=float(np.max(abs(fine - pop))),
        max_transfer_rwa=np.max(rwa[:, 1]),
        max_transfer_parity=np.max(sym[:, 1]),
    )
    np.savetxt(
        where / "transfer.csv",
        np.c_[s[::5], pop[::5], approx[::5]],
        header="relative_time,initial,target,two_level",
        comments="",
        delimiter=",",
    )
    txt = json.dumps(report, indent=2, allow_nan=False)
    print(txt)
    (where / "transfer.json").write_text(txt + "\n")
