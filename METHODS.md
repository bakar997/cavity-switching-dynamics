# Methods and numerical checks

[Overview](README.md) · [Data dictionary](data/README.md) · [Reproduction guide](#reproduction-guide)

The extension studies two questions about light and matter. How can one photon excite two emitters? How does a cavity influence motion when the equilibrium barrier stays fixed? The quantum and classical calculations have separate Hamiltonians and observables.

## A fixed equilibrium barrier

With unit masses and reduced units, the molecular state is $(x,v)$ and the field state is $(q,p)$. The classical Hamiltonian is

$$
H = \frac{v^2+p^2}{2} + (1-x^2)^2 + \frac{(\omega q-gx)^2}{2}.
$$

At a fixed $x$, shifting the integration variable to $u=\omega q-gx$ removes $x$ from the oscillator integral.

$$
\int_{-\infty}^{\infty} \exp\left[-\frac{(\omega q-gx)^2}{2T}\right]dq
=\frac{\sqrt{2\pi T}}{\omega}.
$$

Consequently the equilibrium free-energy barrier along $x$ stays at 1. The molecular force still contains the instantaneous displacement $g(\omega q-gx)$. That term can change what happens after departure.

| Parameter | Setting |
| --- | --- |
| Temperature | $T=0.20$ |
| Bare molecular and cavity frequencies | $\omega_0=\omega=\sqrt{8}$ |
| Coupling $a=g/\omega_0$ | 0 and 0.8 |
| Independent Langevin baths | Friction 1 for each momentum |
| Integrator | [BAOAB](physics/dynamics.py), step 0.01 with two finer direct checks |
| Time per trajectory | 100 warm-up, then 30,000 production |

The deterministic force is $(4x(1-x^2)+g u,-\omega u)$. Each step applies a half kick, a half drift, an exact thermal velocity update, a half drift and a half kick. The thermal update multiplies each velocity by $\exp(-h)$ and adds an independent normal draw of variance $T(1-\exp(-2h))$.

Near the saddle the unstable mode grows at exponent $\lambda$. Writing $z=\lambda^2+\lambda$ gives

$$
z-4+\frac{g^2 z}{z+\omega^2}=0.
$$

The [positive root calculation](physics/estimates.py) gives a coupled-to-free growth ratio of **0.78081**. This local approximation neglects the nonlinear return dynamics outside the saddle region. It gives an independent scale for comparison with the measured switching ratio.

## What counts as a switch?

For half-width $c>0$, the left core A is $x\leq -c$ and the right core B is $x\geq c$. The label between them is the most recently visited core. At $c=0$, assign zero to A and count positive sign crossings. Each step contributes exposure according to its label at the start of the step.

For an arm with forward counts $N_i$ and A exposures of $m_i$ steps, pool the counts before dividing by time at risk.

$$
k_{AB}=\frac{\sum_i N_i}{h\sum_i m_i},
\qquad R=\frac{k_{AB,\mathrm{coupled}}}{k_{AB,\mathrm{free}}}.
$$

At $c=0.8$ and $h=0.01$ the rates are 0.00232836 (free) and 0.00178451 (coupled) per reduced time unit. On those same trajectories, the sign-counting ratio divided by the core ratio is 1.2605, with a paired 95% interval of 1.2136–1.3093. This is a direct test of the change in event definition.

| Step | Core ratio | 95% interval | Ratio to main step, 95% interval |
| ---: | ---: | ---: | ---: |
| 0.0100 | 0.7664 | 0.6967–0.8433 | Reference |
| 0.0050 | 0.7504 | 0.6919–0.8117 | 0.8623–1.1069 |
| 0.0025 | 0.7539 | 0.6843–0.8278 | 0.8592–1.1253 |

Both refinement intervals extend beyond 0.95–1.05. The measurements support a reduction across all three steps, while the size of the discretization error remains uncertain.

## Separating exits from successful passages

An outward crossing of −0.8 deposits the complete state in a source pool. At each stage, sample a parent uniformly with replacement. Integrate until return to A or arrival at the next interface. Retain the successful endpoints as the next pool. The targets are −0.65, −0.50, −0.34, −0.12 and +0.80.

With $E_s$ exits, $m_s$ exposure steps and $H_{sj}$ successful trials at stage $j$, the forward flux estimate is

$$
k_{\mathrm{FFS}}=\frac{1}{n}\sum_{s=1}^{n}
\frac{E_s}{0.01\,m_s}\prod_{j=1}^{5}\frac{H_{sj}}{4096}.
$$

[Work through source 870001](data/README.md#one-launch-by-hand) to see how a row of flux observations and five rows of stage counts produce one rate.

| Larger repeat, 96 sources per arm | Free | Coupled | Coupled / free with 95% interval |
| --- | ---: | ---: | ---: |
| Exit flux | 0.222879 | 0.223188 | 1.0014 [0.9978, 1.0050] |
| Probability of commitment per exit | 0.010152 | 0.007749 | 0.7633 [0.7421, 0.7854] |
| Mean rate | 0.002263 | 0.001729 | 0.7642 [0.7431, 0.7863] |

The initial experiment with 24 sources per arm gave 0.7409 [0.6944, 0.7915]. An internal check compared each forward flux estimate with the direct count on the same source trajectories. The initial free ratio was 0.9277 [0.8753, 0.9837]. That discrepancy did not recur in the larger free repeat, 1.0174 [0.9839, 1.0519]. The two experiments remain separate in the [results](results/estimates.csv).

## Restarting the cavity

The preceding estimate propagates the full state. To test how sensitive it is to the restart procedure, hold $x$ and $v$ fixed on each selected parent. Either keep both field variables, redraw $q$ only, redraw $p$ only, or redraw both. Redraws follow the conditional thermal distributions

$$
q'=\frac{gx+\sqrt T\,Z_1}{\omega},
\qquad p'=\sqrt T\,Z_2,\qquad Z_1,Z_2\sim\mathcal N(0,1)
$$

with independent normal variates. States selected by a first crossing can retain correlations with their incoming motion. Thermal redraws disturb those correlations. The changes below measure sensitivity to the sampling procedure.

![Rate changes for redraws of position, momentum and both variables. Position increases the estimate and momentum decreases it in both coupled cohorts.](results/restarts.png)

The repeat reuses the 96 coupled sources from the flux comparison. A second set of 96 fresh coupled launches tests whether the directions recur. These exploratory contrasts were specified after the earlier two-protocol comparison. There is no fresh uncoupled arm. For the 96 free sources, the checks compare the parent indices, step counts and hit flags of every trial under all four protocols.

For each coupled cohort, the ratio $k_{\mathrm{both}} k_{\mathrm{keep}}/(k_q k_p)$ tests whether the two single replacements combine multiplicatively. It is 1.0788 [1.0550, 1.1039] in the repeat and 1.0647 [1.0378, 1.0921] in the fresh cohort. A simple product of the two single-variable ratios misses the joint effect.

## Uncertainty and random streams

The [analysis](physics/estimates.py) uses 20,000 percentile bootstrap draws. Each interval is pointwise. Resample 32 independent trajectories per arm at each direct time step. Use the same indices across the eight boundaries on a given trajectory. For forward flux sampling, resample whole source launches, including their descendants. The two coupling conditions are independent. Protocols within a source and internal comparisons with direct counts stay paired.

| Operation | Stream |
| --- | --- |
| Direct bootstrap | NumPy `default_rng(895)`, step order 0.01, 0.005, 0.0025 |
| Initial and larger flux bootstraps | 551267 and 551268, free draws before coupled draws |
| Fresh paired bootstrap | 7312026 |
| Physical direct trajectory | Its [seed](data/README.md#independent-units) |
| Physical source with seed $s$ | $1000s+1$ |
| Stage $i=0,\ldots,4$ | Add $10+i$, $20+i$ and $30+i$ to $1000s$ for parent selection, propagation and redraws |

The [simulation engine](physics/dynamics.py) uses the 64-bit Mersenne Twister and polar normal draws. Protocols share the selection and redraw streams. Propagation draws can diverge when the trial lengths change. Statistical precision comes from independent sources. The 4,096 trials per stage share ancestors.

## Two-qubit calculation

My BS Physics thesis at COMSATS University Islamabad, Lahore Campus (2021), studied light–matter interaction beyond the rotating wave approximation. This independent extension revisits that problem in a truncated photon basis before exploring the separate classical switching question.

The [spectral calculation](physics/spectrum.py) uses the mixed longitudinal and transverse interaction of [Garziano et al., Eq. 1](https://arxiv.org/abs/1601.00886). The qubit frequency sets the unit, the coupling is 0.1, the mixing angle is $\pi/6$ and the default photon cutoff is 12. The code locates the minimum splitting between the two levels connected to one photon with both qubits in their ground states and zero photons with both qubits excited.

![The computed avoided crossing and the time-dependent populations of the initial and target states near resonance.](results/optics.png)

| Quantity | Computed result |
| --- | ---: |
| Cavity frequency at minimum | 1.97978905 |
| Minimum normalized gap | 0.00205638 |
| Third-order approximation | 0.00200000 |
| Peak target population on the closed-system time grid | 0.960994 |

The computed gap is **4.38% above** the value 0.00197 printed alongside [Figure 2 in the open manuscript](https://arxiv.org/abs/1601.00886). The difference remains unresolved. The [tests](tests/test_spectrum.py) independently construct the symmetric triplet sector, minimize its gap, vary the photon cutoff and check the parity and rotating wave limits. The [time evolution](physics/transfer.py) checks normalization and sensitivity to a cutoff of 16. These are closed-system calculations without driving or dissipation.

## Reproduction guide

Run from the repository root. The tested environment is CPython 3.12 on Windows x64. The basic CSV check requires no packages. The [requirements file](requirements.txt) pins the additional numerical libraries.

| Objective | Command | Result |
| --- | --- | --- |
| Check the CSV evidence | `python reproduce.py` | Recomputes all 72 point estimates and checks the illustrated passage |
| Run the standard-library tests | `python -m unittest tests.test_rates` | Verifies counts, denominators, controls and aggregation |
| Install optional dependencies | `python -m pip install -r requirements.txt` | Enables the remaining commands |
| Recompute uncertainty | `python reproduce.py --bootstrap --export build/estimates.csv` | Writes a new file and checks every interval |
| Run the full test suite | `python -m unittest discover -v` | Runs 21 tests on rates, dynamics and quantum optics |
| Draw all figures | `python -m physics.figures` | Recreates three PNGs in `build/figures/` |
| Sample physical replay | `python -m physics.replay` | Reintegrates 6 direct and 5 branching trajectories, plus the plotted passage |
| Complete physical replay | `python -m physics.replay --all --workers 3` | Reintegrates 192 direct and 336 branching trajectories |
| Recalculate the spectrum | `python -m physics.spectrum` | Writes cavity, perturbation and cutoff scans and a summary to `build/optics/` |
| Propagate the quantum states | `python -m physics.transfer` | Writes `transfer.csv` and `transfer.json` to `build/optics/` |

The export command requires a new filename. A first replay also compiles the numerical functions locally. The 585 samples in the passage come from one of the 336 sources. The sample command covers that same source as part of its 11 trajectories.

The CSV check compares with [edition 1.1 values](results/estimates.csv) to absolute tolerance $2\times10^{-12}$. Physical replay checks each directed count, exposure, exit count and recorded stage quantity exactly. The illustrative state vectors use a tight floating-point tolerance. Different math libraries or processor optimizations can cause long stochastic paths to depart from the saved stream. A mismatch reports the relevant seed or stage.

## References

- M. Abubakar (2021). *Light matter interaction beyond the rotating wave approximation*. BS Physics thesis, COMSATS University Islamabad, Lahore Campus.
- L. Garziano et al. (2016). [One photon exciting two or more atoms](https://doi.org/10.1103/PhysRevLett.117.043601). *Physical Review Letters* 117, 043601.
- X. Li, A. Mandal and P. Huo (2021). [Cavity frequency dependence in vibrational polariton chemistry](https://doi.org/10.1038/s41467-021-21610-9). *Nature Communications* 12, 1315.
- R. J. Allen, C. Valeriani and P. R. ten Wolde (2009). [Forward flux sampling for rare event simulations](https://doi.org/10.1088/0953-8984/21/46/463102). *Journal of Physics: Condensed Matter* 21, 463102.
- B. Leimkuhler and C. Matthews (2013). [Langevin integration and configurational sampling](https://doi.org/10.1063/1.4802990). *Journal of Chemical Physics* 138, 174102.

[Return to the study](README.md)
