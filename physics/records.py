"""Read the seed-level observations and check the experimental design.

All joins use explicit keys. Sorting here makes the Monte Carlo resampling
streams independent of the order of the CSV rows.
"""

import csv
import math
from dataclasses import dataclass
from pathlib import Path
from statistics import fmean

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
WIDTHS = (0.0, 0.1, 0.2, 0.4, 0.6, 0.7, 0.8, 1.0)
LEVELS = (-0.8, -0.65, -0.5, -0.34, -0.12, 0.8)
TRIALS = 4096
ARMS = ("keep", "q", "p", "both")
# A block has 32 free seeds and 32 coupled seeds starting 100 later.
BLOCKS = {0.01: 880000, 0.005: 880200, 0.0025: 994000}
# Group -> first seed, number of launches, g / sqrt(8), protocols
GROUPS = {
    "initial_free": (840001, 24, 0.0, ("keep",)),
    "initial_coupled": (850001, 24, 0.8, ("keep",)),
    "free": (860001, 96, 0.0, ARMS),
    "repeat": (870001, 96, 0.8, ARMS),
    "fresh": (910001, 96, 0.8, ARMS),
}


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream)


def require(valid, message):
    if not valid:
        raise ValueError(message)


@dataclass(frozen=True)
class Observation:
    seed: int
    forward: int
    exposure: int
    reverse: int


@dataclass(frozen=True)
class Stage:
    pool: int
    hits: int
    steps: int
    longest: int
    immediate: int
    distinct_roots: int


@dataclass(frozen=True)
class Launch:
    seed: int
    start: int
    initial: int
    final: int
    exposure: int
    forward: int
    reverse: int
    exits: int
    stages: dict[str, tuple[Stage, ...]]

    @property
    def flux(self):
        return self.exits / (0.01 * self.exposure)

    def probability(self, arm="keep"):
        return math.prod(stage.hits / TRIALS for stage in self.stages[arm])

    def rate(self, arm="keep"):
        return self.flux * self.probability(arm)


def direct_data(folder=DATA):
    """Index independent trajectories by step, coupling and core half-width."""
    raw = {}
    for row in rows(folder / "direct.csv"):
        h, c = float(row["step"]), float(row["threshold"])
        rec = Observation(
            *(int(row[k]) for k in ("seed", "arrivals", "exposuresteps", "reverse"))
        )
        key = h, rec.seed, c
        require(key not in raw, f"Duplicate direct observation {key}")
        require(
            h in BLOCKS and c in WIDTHS and 0 < rec.exposure < round(30000 / h),
            f"Invalid direct parameters or exposure {key}",
        )
        require(
            min(rec.forward, rec.reverse) >= 0 and abs(rec.forward - rec.reverse) <= 1,
            f"Forward and reverse counts disagree {key}",
        )
        raw[key] = rec
    grouped = {}
    for h, first in BLOCKS.items():
        for condition, offset in (("free", 0), ("coupled", 100)):
            for c in WIDTHS:
                group = []
                for seed in range(first + offset, first + offset + 32):
                    key = h, seed, c
                    require(key in raw, f"Missing direct observation {key}")
                    group.append(raw.pop(key))
                grouped[h, condition, c] = tuple(group)
    require(not raw, "Unexpected direct observations")
    return grouped


def flux_data(folder=DATA):
    """Link source trajectories with every stage of their branching experiments."""
    sources = {}
    stages = {}
    for row in rows(folder / "flux.csv"):
        key = row["group"], int(row["seed"])
        require(key not in sources, f"Duplicate flux record {key}")
        sources[key] = row

    for row in rows(folder / "stages.csv"):
        index = int(row["stage"])
        key = row["group"], int(row["seed"]), row["arm"], index
        require(key not in stages, f"Duplicate stage {key}")
        require(
            1 <= index <= 5
            and float(row["start"]) == LEVELS[index - 1]
            and float(row["target"]) == LEVELS[index],
            f"Invalid interface {key}",
        )
        stages[key] = Stage(*(int(row[k]) for k in Stage.__annotations__))

    result = {}
    for group, (first, n, coupling, arms) in GROUPS.items():
        launches = []
        for seed in range(first, first + n):
            key = group, seed
            require(key in sources, f"Missing source {key}")
            row = sources.pop(key)
            record = Launch(
                seed,
                *(
                    int(row[k])
                    for k in ("start", "initial", "final", "steps_A", "AB", "BA", "exits")
                ),
                {},
            )
            require(
                float(row["a"]) == coupling and record.start == (-1 if seed % 2 else 1),
                f"Wrong coupling or preparation {key}",
            )
            require(
                record.initial in (-1, 1)
                and record.final in (-1, 1)
                and min(record.forward, record.reverse) >= 0
                and 0 < record.exposure < 3_000_000
                and record.exits > 0
                and 2 * (record.forward - record.reverse) == record.final - record.initial,
                f"Invalid directed counts, exposure or history {key}",
            )
            for arm in arms:
                pool = roots = record.exits
                tree = []
                for index in range(1, 6):
                    branch = group, seed, arm, index
                    require(branch in stages, f"Missing stage {branch}")
                    stage = stages.pop(branch)
                    require(
                        stage.pool == pool
                        and 0 < stage.hits <= TRIALS
                        and 0 < stage.distinct_roots <= min(roots, stage.hits)
                        and 0 <= stage.immediate <= stage.hits
                        and 0 <= stage.longest <= stage.steps <= TRIALS * stage.longest,
                        f"Invalid ancestry, pool, steps or hits {branch}",
                    )
                    pool, roots = stage.hits, stage.distinct_roots
                    tree.append(stage)
                record.stages[arm] = tuple(tree)
                if coupling == 0:
                    require(
                        record.stages[arm] == record.stages["keep"],
                        f"Zero-coupling control failed for {key}, {arm}",
                    )
            launches.append(record)
        result[group] = tuple(launches)
    require(not sources and not stages, "Unexpected source or stage records")
    return result


def pooled(records, h):
    """Pool event counts and time at risk before division."""
    return sum(x.forward for x in records) / (h * sum(x.exposure for x in records))


def mean_rate(launches, arm="keep"):
    """Keep the dependence of flux and commitment within each source."""
    return fmean(source.rate(arm) for source in launches)


def passage(folder=DATA):
    data = list(rows(folder / "passage.csv"))
    steps = [int(row["step"]) for row in data]
    require(steps == list(range(2762997, 2763582)), "Missing or reordered passage steps")
    x = [float(row["x"]) for row in data]
    crossings = [i for i in range(1, len(x)) if x[i - 1] <= 0 < x[i]]
    require(
        x[0] <= -0.8 and max(x[:-1]) < 0.8 <= x[-1] and len(crossings) == 2,
        "Expected two positive saddle crossings and one completed switch",
    )
    return [(step - steps[0]) * 0.01 for step in steps], x, crossings
