# Molecular switching in a cavity

**Muhammad Abubakar** · Independent extension of my 2021 BS Physics thesis

[Quantum optics](METHODS.md#two-qubit-calculation) · [Switching model](METHODS.md#a-fixed-equilibrium-barrier) · [Data](data/) · [Reproduce the results](#check-the-result)

In my thesis, *Light matter interaction beyond the rotating wave approximation*, I studied how one photon can excite two qubits together. I [revisit that process](METHODS.md#two-qubit-calculation) here by following the transfer of energy from the cavity field to the qubits. In the closed quantum model, the probability of exciting both qubits reaches 96.1%.

I then held the cavity frequency fixed and [compared two spectra](METHODS.md#two-qubit-spectra-at-a-fixed-cavity-frequency). Shifting both qubit frequencies down or up by 0.3% gave nearly the same line spacing, but the stronger line switched sides.

A cavity field can also exchange energy with a moving molecule. The field takes time to respond, so its force can change the path of a molecule crossing a barrier. That led me to a second question.

**Can a cavity slow molecular switching without raising the free-energy barrier?**

In a separate [classical model](METHODS.md#a-fixed-equilibrium-barrier), the barrier stays fixed by construction. Coupling the molecule to the field **reduced the rate of completed switches by 23.4%**. The molecule left its starting region about as often, but fewer excursions reached the other side.

![One simulated passage crosses the saddle twice in the forward direction. On 64 trajectories, the coupled-to-uncoupled rate ratio falls from 0.966 for saddle crossings to 0.766 for completed switches.](results/switching.png)

## When does a switch count?

The green regions in the left panel mark the neighborhoods of the two stable configurations, A and B. The molecule leaves A, crosses the barrier, turns back and tries again. The orange dots mark **two forward crossings** of the barrier. The green diamond marks **one completed switch** into B.

I counted events eight ways on the same 64 trajectories (right panel). At *c* = 0, every forward crossing of the barrier counts. As *c* increases, the molecule has to travel farther into the opposite well. Across all five boundaries tested from 0.4 to 1.0, the rate ratio stayed between 0.766 and 0.768.

| What I counted | Coupled rate / uncoupled rate | 95% bootstrap interval |
| --- | ---: | ---: |
| Forward crossings of the barrier | 0.9660 | 0.8881–1.0525 |
| Completed switches from A to B at *c* = 0.8 | **0.7664** | **0.6967–0.8433** |
| Completed switches estimated by forward flux sampling | **0.7642** | **0.7431–0.7863** |

A ratio of 1 means equal rates. Counting barrier crossings alone leaves equal rates plausible. Both methods for counting completed switches give intervals below 1. For direct counting, the 95% interval corresponds to a **15.7%–30.3% reduction**.

## What happens after the molecule leaves A?

I used [forward flux sampling](METHODS.md#separating-exits-from-successful-passages) on a separate set of 96 trajectories per condition. I measured how often the molecule left A and estimated the chance of reaching B before returning.

Coupling changed the estimated exit rate by only 0.14%. The expected number of completed switches per 1,000 exits fell from **10.15 to 7.75**. [Follow one calculation by hand](data/README.md#one-launch-by-hand).

## What must a simulation remember?

I tested whether a simulation could save just the molecular state and reconstruct the field when it restarted. In 96 fresh coupled runs, replacing the cavity oscillator’s position with a thermal sample raised the rate estimate by 8.4%. Replacing only its momentum lowered the estimate by 9.6%. The physical coupling stayed fixed. These shifts show why I retained both field variables when estimating the rate. [Compare all four restart rules](METHODS.md#restarting-the-cavity).

## Check the result

Download the source ZIP from the [latest release](https://github.com/bakar997/cavity-switching-dynamics/releases/latest), extract it and run this in the project folder with Python 3.12. The first check uses only the standard library.

```bash
python reproduce.py
```

The script recomputes [72 estimates](results/estimates.csv) from the simulation records. At the main time step it prints `0.766424` for completed switches. The larger forward flux experiment gives `0.764225`.

For the intervals, tests, figures and a sample simulation replay, use a clean Python 3.12 environment.

```bash
python -m pip install -r requirements.txt
python reproduce.py --bootstrap
python -m unittest discover -v
python -m physics.figures
python -m physics.replay
```

The [reproduction guide](METHODS.md#reproduction-guide) also covers the full replay of 528 trajectories and the separate quantum calculation.

**Scope.** These rates describe a classical double well at one temperature with matched molecular and cavity frequencies. Two finer time steps support the reduction. Agreement within 5% remains unresolved, and the model gives no rate for a specific chemical reaction.

[Methods and references](METHODS.md) · [Data dictionary](data/README.md) · [Cite this work](CITATION.cff)
