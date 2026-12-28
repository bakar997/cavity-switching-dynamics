# Cavity-modified molecular switching

**Muhammad Abubakar** · Independent extension of my 2021 BS Physics thesis

[Reproduce the result](#check-the-result) · [Methods](METHODS.md) · [Simulation records](data/) · [All estimates](results/estimates.csv)

**Can a cavity slow a molecular transition without raising the free-energy barrier?** In this classical double-well model, coupling to a cavity oscillator reduced the rate of completed switches by **23.4%**. The molecule left the starting well about as often, but fewer excursions reached the other well.

![A simulated trajectory crosses the saddle twice in the forward direction before completing one switch. On 64 direct trajectories the rate ratio falls from 0.966 for sign crossings to 0.766 for completed switches.](results/switching.png)

The orange dots mark two forward crossings of the saddle. Between them the molecule turns back. The green diamond marks its first arrival in the right-hand core. Counting the dots and counting the diamond answer different questions.

## Check the result

From the repository root, run this with Python 3.12. The first check uses only the standard library.

```bash
python reproduce.py
```

The script rebuilds 72 estimates from the CSV records. For the principal comparison, the [direct observations](data/direct.csv) give 1,101 switches in 472,865.43 time units at risk without coupling and 852 in 477,441.92 with coupling. Dividing those two rates gives **0.7664**.

| Event or estimator | Coupled / free | 95% interval |
| --- | ---: | ---: |
| Every forward crossing of the saddle | 0.9660 | 0.8881–1.0525 |
| Completed switch between cores | **0.7664** | **0.6967–0.8433** |
| Forward flux sampling, 96 sources per condition | **0.7642** | **0.7431–0.7863** |

The first two rows use the same 64 trajectories. The third uses a separate set of simulations. Each interval resamples entire trajectories or source launches, keeping their dependent observations together.

## What changes after an exit?

Forward flux sampling splits the rate into the frequency of exits and the probability of reaching the other well before returning. The exit flux changed by just **0.14%**. The estimated chance of success fell from **10.15 to 7.75 per 1,000 exits**.

The state carried across each sampling interface matters. On 96 fresh coupled launches, drawing a new cavity position raised the estimate by 8.4%, while drawing a new momentum lowered it by 9.6%. At zero coupling, every protocol gave identical molecular outcomes.

[Inspect the paired experiment](METHODS.md#restarting-the-cavity) · [View the effect sizes](results/restarts.png) · [Inspect a single launch](data/README.md#one-launch-by-hand)

## Connection to my BS thesis

My 2021 thesis, *Light matter interaction beyond the rotating wave approximation*, studied how one photon can excite two qubits. I revisit that question with [exact diagonalization](physics/spectrum.py), [time evolution](physics/transfer.py) and an [independent symmetry check](tests/test_spectrum.py). The extension asks a second question about how a cavity changes motion. The molecular rates come from a separate classical model.

[See the avoided crossing and transfer](METHODS.md#two-qubit-calculation)

## Reproduce the figures and simulations

In a clean Python 3.12 environment, run the following commands from the repository root.

```bash
python -m pip install -r requirements.txt
python reproduce.py --bootstrap
python -m unittest discover -v
python -m physics.figures
python -m physics.replay
```

The last command replays 11 trajectories spanning every condition. Use `python -m physics.replay --all --workers 3` to reintegrate all 528. [Reproduction details](METHODS.md#reproduction-guide) explain the checks, outputs and expected numerical tolerances.

**Scope.** The molecular calculation uses a reduced model with two thermal baths. The finer time steps support a lower rate, although the data do not establish convergence to within 5%. A measured rate for a specific molecule would require additional evidence.

Code and results · Version 1.1 · [Citation metadata](CITATION.cff) · [Background and references](METHODS.md#references)
