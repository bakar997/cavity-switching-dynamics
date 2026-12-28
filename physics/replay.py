"""Reintegrate the classical model and compare with every selected count.

Run 'python -m physics.replay' for a small sample or add '--all --workers 3'
for all 528 independent trajectories. No input files are modified.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import astuple
from time import perf_counter

import numpy as np

from . import dynamics
from .records import (
    ARMS,
    BLOCKS,
    DATA,
    GROUPS,
    LEVELS,
    WIDTHS,
    Stage,
    direct_data,
    flux_data,
    rows,
)


def check_direct(seed, ratio, h, expected):
    observed = dynamics.direct(seed, ratio, h)
    np.testing.assert_array_equal(observed, expected, err_msg=f"Direct seed {seed}")


def check_flux(launch, ratio):
    seed = launch.seed
    bank, info = dynamics.source(seed, ratio, launch.start)
    np.testing.assert_array_equal(
        info,
        (
            launch.start,
            launch.initial,
            launch.final,
            launch.exposure,
            launch.forward,
            launch.reverse,
            launch.exits,
        ),
        err_msg=f"Source {seed}",
    )
    for arm, expected in launch.stages.items():
        trace, _ = dynamics.branches(seed, ratio, bank, ARMS.index(arm))
        if ratio == 0:
            if arm == "keep":
                retained = trace
            else:
                np.testing.assert_array_equal(trace, retained, err_msg=f"Control {seed}/{arm}")
        # Trace the successful children back to the original positive exits.
        roots = np.arange(len(bank))
        for i, (trial, ref) in enumerate(zip(trace, expected), 1):
            parent, cost, hit = trial.T
            pool = len(roots)
            roots = roots[parent[hit.astype(bool)]]
            stage = Stage(
                pool,
                len(roots),
                int(cost.sum()),
                int(cost.max()),
                int((cost == 0).sum()),
                len(np.unique(roots)),
            )
            if stage != ref:
                raise ValueError(f"Mismatch for {seed}, arm {arm}, stage {i}\n{stage}\n{ref}")


def check_passage():
    data = np.array(
        [
            [float(row[key]) for key in ("step", "x", "v", "q", "p")]
            for row in rows(DATA / "passage.csv")
        ]
    )
    generated, number, crossings = dynamics.extract()
    np.testing.assert_equal((number, crossings), (19, 2))
    np.testing.assert_allclose(generated, data, rtol=2e-15, atol=1e-15)


def jobs(full=False):
    """Cover every time step and source group, even for a sample replay."""
    direct = direct_data()
    for h, first in BLOCKS.items():
        for arm, ratio, offset in (("free", 0.0, 0), ("coupled", 0.8, 100)):
            for i in range(32 if full else 1):
                observed = [astuple(direct[h, arm, c][i])[1:] for c in WIDTHS]
                yield check_direct, (first + offset + i, ratio, h, observed)
    for name, sources in flux_data().items():
        for launch in sources if full else sources[:1]:
            yield check_flux, (launch, GROUPS[name][2])


def execute(job):
    fn, args = job
    fn(*args)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--all", action="store_true", help="include every direct and branching seed"
    )
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    if not __debug__:
        parser.error("Please run without -O to keep integration guards enabled")
    start = perf_counter()
    np.testing.assert_array_equal(dynamics.C, WIDTHS)
    np.testing.assert_array_equal(dynamics.L, LEVELS)
    check_passage()
    print("Matched all 585 phase-space samples of passage 19.", flush=True)
    work = list(jobs(args.all))
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for i, _ in enumerate(pool.map(execute, work), start=1):
            if i % 48 == 0 or i == len(work):
                print(
                    f"Matched {i}/{len(work)} trajectories in {perf_counter()-start:.1f} s",
                    flush=True,
                )


if __name__ == "__main__":
    main()
