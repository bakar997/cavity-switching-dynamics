# From trajectories to rates

[Overview](../README.md) · [Methods](../METHODS.md) · [Computed ratios](../results/estimates.csv)

These four CSV files contain the observations for the direct switching, forward flux and restart comparisons. Each seed identifies a physical trajectory. An interface trial and its descendants share a source. The many rows per seed are dependent.

## One launch by hand

Take [source 870001](flux.csv) in the coupled repeat and select its five `keep` rows in [stages.csv](stages.csv). This source spent 1,321,878 steps assigned to A and crossed out of A 2,987 times. Each step lasts 0.01 in reduced time units.

| Interface reached | Hits out of 4,096 trials |
| ---: | ---: |
| −0.65 | 1,426 |
| −0.50 | 1,282 |
| −0.34 | 1,312 |
| −0.12 | 1,404 |
| +0.80 | 2,509 |

```python
from math import prod

flux = 2987 / (0.01 * 1321878)
commitment = prod(hits / 4096 for hits in [1426, 1282, 1312, 1404, 2509])
print(flux, commitment, flux * commitment)
# 0.2259663902   0.0073284042   0.0016559730   (rounded)
```

The last number estimates a rate for this source. Average those products across the 96 sources in the repeat, then divide by the corresponding mean for the 96 uncoupled sources. The ratio is 0.764225. Multiplying two separately averaged factors loses their covariance.

## Independent units

| Experiment | Free seeds | Coupled seeds | Observations per seed |
| --- | --- | --- | --- |
| Direct, step 0.0100 | 880000–880031 | 880100–880131 | 8 core widths |
| Direct, step 0.0050 | 880200–880231 | 880300–880331 | 8 core widths |
| Direct, step 0.0025 | 994000–994031 | 994100–994131 | 8 core widths |
| Initial forward flux | 840001–840024 | 850001–850024 | 5 retained stages |
| Larger repeat | 860001–860096 | 870001–870096 | 4 protocols × 5 stages |
| Fresh restart comparison | — | 910001–910096 | 4 protocols × 5 stages |

The fresh comparison tests changes to a sampling protocol within each coupled source. It has no free arm. The source shown above is also the origin of the illustrated passage.

## File guide

### [direct.csv](direct.csv) · 1,536 observations

`step` is the time increment. `threshold` is the core half-width. `arrivals` counts A to B switches, `reverse` counts B to A switches and `exposuresteps` counts steps beginning in A under the last-visited-core rule. The [record loader](../physics/records.py) maps each seed to a coupling using the table above. A rate uses the total forward count divided by the total exposure in time units.

### [flux.csv](flux.csv) · 336 sources

`group` distinguishes `initial_free`, `initial_coupled`, `free`, `repeat` and `fresh`. The last three labels identify the four-protocol cohorts. `a` is the dimensionless coupling. `start` records the preparation side, and `initial` and `final` give the last visited core at the beginning and end of production. A is −1 and B is +1. `steps_A` gives the exposure. `AB` and `BA` count full switches. `exits` counts positive crossings out of the left core, including excursions that subsequently return.

### [stages.csv](stages.csv) · 6,000 stage records

Join on `group` and `seed`. `arm` is `keep`, `q`, `p` or `both`. The last three redraw the corresponding cavity variables. `stage` runs from 1 to 5. `start` and `target` are interface positions. `pool` counts available parents, `hits` counts successes, `steps` totals integration steps, `longest` is the maximum trial length and `immediate` counts trials already at the target. `distinct_roots` counts original exits represented among successful descendants. Every row summarizes 4,096 trials with replacement.

### [passage.csv](passage.csv) · 585 consecutive phase-space samples

The file records production step, molecular position and velocity (`x`, `v`) and oscillator position and momentum (`q`, `p`) for steps 2,762,997 through 2,763,581 of source 870001. The plot starts 80 steps before the last visit to A. Passage 19 was selected to show two forward saddle crossings before arrival in B. It contributes no extra statistical sample.

## How the files were selected

The direct and passage files are unchanged copies of `observations/direct/observations.csv` and `observations/passage.csv` in research edition 1.1. The other two files combine the retained paths from `experiments/pathcav/data` with the four protocols from `observations/restart`. Initial stages were renumbered from 0–4 to 1–5 and the columns were aligned. Per-trial ancestry arrays and phase-space moments are omitted. The [integrator](../physics/dynamics.py) reconstructs trial indices, durations and hit flags during a replay.

[Return to the study](../README.md)
