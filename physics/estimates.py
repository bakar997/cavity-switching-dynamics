"""Compute point estimates and, optionally, paired percentile intervals."""

import math
from statistics import fmean

from .records import ARMS, BLOCKS, ROOT, WIDTHS, pooled, require, rows

REFERENCE = ROOT / "results" / "estimates.csv"
EXPERIMENTS = (
    ("initial", "initial_free", "initial_coupled", 551267),
    ("repeat", "free", "repeat", 551268),
)
DRAWS = 20_000


def growth(a):
    """Unstable eigenmode of the linearized saddle with unit damping."""
    w2 = 8.0
    trace = -4 + a * a * w2 + w2
    nu2 = (math.sqrt(trace**2 + 16 * w2) - trace) / 2
    return (math.sqrt(1 + 4 * nu2) - 1) / 2


def reference(path=REFERENCE):
    values = {}
    for row in rows(path):
        key = row["contrast"]
        require(key not in values, f"Duplicate reference {key}")
        values[key] = tuple(float(row[name]) for name in ("estimate", "lo", "hi"))
    return values


def launch_values(launches):
    """One observation per source, keeping all of its descendants together."""
    values = {
        "flux": [s.flux for s in launches],
        "commitment": [s.probability() for s in launches],
    }
    for arm in launches[0].stages:
        values[arm] = [s.rate(arm) for s in launches]
    return values


def contrasts(widths, means, internal):
    """Shared formulas for scalar estimates and vectors of bootstrap replicates."""
    ratios = {}
    for h in BLOCKS:
        core = widths[h, 0.8]
        for c in WIDTHS:
            label = f"h={h:g}/c={c:g}"
            ratios["direct/" + label] = widths[h, c]
            ratios["relative/" + label] = widths[h, c] / core
        if h != 0.01:
            ratios[f"refinement/h={h:g}"] = core / widths[0.01, 0.8]
    for experiment, free, coupled, _ in EXPERIMENTS:
        for metric in ("flux", "commitment", "keep"):
            name = "rate" if metric == "keep" else metric
            ratios[f"ffs/{experiment}/{name}"] = means[coupled][metric] / means[free][metric]
        for group in (free, coupled):
            ratios["internal/" + group] = means[group]["keep"] / internal[group]
    for group in ("free", "repeat", "fresh"):
        k = means[group]
        for arm in ARMS[1:]:
            ratios[f"redraw/{group}/{arm}"] = k[arm] / k["keep"]
        ratios[f"interaction/{group}"] = k["both"] * k["keep"] / (k["q"] * k["p"])
    return ratios


def points(direct, sources):
    widths = {}
    for h in BLOCKS:
        for c in WIDTHS:
            widths[h, c] = pooled(direct[h, "coupled", c], h) / pooled(direct[h, "free", c], h)
    means = {}
    internal = {}
    for group, launches in sources.items():
        means[group] = {name: fmean(v) for name, v in launch_values(launches).items()}
        internal[group] = pooled(launches, 0.01)
    return contrasts(widths, means, internal)


def intervals(direct, sources):
    """Replay edition 1.1 with NumPy's PCG64 and 20,000 launch resamples."""
    import numpy as np

    def rates(records, indices, h):
        events = np.array([r.forward for r in records])
        exposure = np.array([r.exposure for r in records])
        return events[indices].sum(axis=1) / (h * exposure[indices].sum(axis=1))

    widths = {}
    rng = np.random.default_rng(895)
    for h in BLOCKS:
        # Independent arms, but reuse each draw across the eight widths.
        i, j = rng.integers(32, size=(2, DRAWS, 32))
        for c in WIDTHS:
            free = rates(direct[h, "free", c], i, h)
            coupled = rates(direct[h, "coupled", c], j, h)
            widths[h, c] = coupled / free

    def draw_sources(group, indices):
        launches = sources[group]
        # The four interventions share a source and the same bootstrap indices.
        means[group] = {
            key: np.asarray(vals)[indices].mean(axis=1)
            for key, vals in launch_values(launches).items()
        }
        internal[group] = rates(launches, indices, 0.01)

    means = {}
    internal = {}
    for _, free, coupled, seed in EXPERIMENTS:
        n = len(sources[free])
        i, j = np.random.default_rng(seed).integers(n, size=(2, DRAWS, n))
        draw_sources(free, i)
        draw_sources(coupled, j)
    draw_sources("fresh", np.random.default_rng(7312026).integers(96, size=(DRAWS, 96)))
    draws = contrasts(widths, means, internal)
    return {name: tuple(np.percentile(sample, [2.5, 97.5])) for name, sample in draws.items()}


def verify(calculated, bounds=None, path=REFERENCE):
    """Compare with the saved manuscript values, rounded to 14 significant digits."""
    targets = reference(path)
    require(targets.keys() == calculated.keys(), "Unexpected set of contrasts")
    if bounds is not None:
        require(targets.keys() == bounds.keys(), "Unexpected set of intervals")
    for key, value in calculated.items():
        test = (value,) if bounds is None else (value, *bounds[key])
        for field, actual, expected in zip(("estimate", "lower", "upper"), test, targets[key]):
            require(
                math.isclose(actual, expected, rel_tol=0, abs_tol=2e-12),
                f"{key} {field} returned {actual}, expected {expected}",
            )
