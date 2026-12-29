# Methods and numerical checks

[Overview](README.md) · [Quantum optics](#two-qubit-calculation) · [Molecular model](#a-fixed-equilibrium-barrier) · [Rate estimates](#separating-exits-from-successful-passages) · [Reproduction guide](#reproduction-guide)

## From a quantum spectrum to a molecular transition

My 2021 BS Physics thesis at COMSATS University Islamabad, Lahore Campus, was *Light matter interaction beyond the rotating wave approximation*. It examined how two qubits can absorb the energy of one photon in a cavity. In this independent extension, I first check what the energy spectrum predicts about the transfer of that excitation. I then ask how much an equilibrium energy profile tells us about a molecule moving between two stable configurations.

Both calculations treat a single mode of the confined electromagnetic field as an oscillator that can exchange energy with matter. Each question calls for a different measurement.

| Question | What I calculate | How I check it |
| --- | --- | --- |
| Can one photon excite both qubits? | Separation of the energy levels and probability of joint excitation | Independent matrix construction, symmetry controls and time evolution |
| Can coupling change the rate of molecular switching at a fixed barrier? | Completed passages per unit time in the starting state | Direct counting and a separate forward flux calculation |
| What happens when a simulation discards part of the field state? | Change in the estimated rate under four restart rules | Paired trajectories, a zero-coupling control and a fresh set of runs |

The qubit calculation describes coherent quantum evolution. The switching calculation describes classical motion subject to thermal fluctuations. All molecular rates below come from the classical trajectories.

## Two-qubit calculation

Start with both qubits in their ground states and one photon in the cavity. The target has two excited qubits and no photon. Close to resonance, the photon has enough energy to excite both qubits. The usual rotating wave approximation conserves the total number of excitations. It therefore forbids this change from one excitation to two.

I used the interaction in [Garziano et al., Eq. 1](https://arxiv.org/abs/1601.00886) to test how that restriction is lifted. The full model includes terms that change the excitation count and a longitudinal coupling that breaks the parity symmetry. I checked both ingredients by restoring the rotating wave approximation in one control and setting the longitudinal coupling to zero in another. The joint excitation probability vanishes to numerical precision in both controls.

In the [spectrum calculation](physics/spectrum.py), the unshifted qubit frequency is the unit, the coupling is 0.1 and the mixing angle is $\pi/6$. I used photon numbers 0 through 12, giving 52 basis states. As I tune the cavity frequency, the two relevant energy levels approach and then separate. The minimum distance between them is the **avoided-crossing gap**.

![Left, two levels approach and separate as the cavity frequency changes. Right, at the smallest gap the population transfers from one photon with both qubits in the ground state to zero photons with both qubits excited.](results/optics.png)

The gap sets a time scale. To find the probability of actually reaching the target, I evolved the initial state using all 52 eigenstates in [the time calculation](physics/transfer.py). At the gap minimum the target probability reached **96.1%** on the sampled time grid.

| Quantity | Result |
| --- | ---: |
| Cavity frequency at minimum | 1.97978905 |
| Minimum normalized gap | 0.00205638 |
| Third-order approximation | 0.00200000 |
| Peak target probability on the time grid | 0.960994 |

The [independent tests](tests/test_spectrum.py) construct the symmetric spin states directly, minimize the gap and vary the photon cutoff. The computed gap is **4.38% above** the value 0.00197 reported with [Figure 2 of the reference paper](https://arxiv.org/abs/1601.00886). That discrepancy remains unresolved.

### Two-qubit spectra at a fixed cavity frequency

Can the spacing between two spectral lines tell us which way the qubit frequencies shifted? I fixed the cavity frequency at 1.97978905, the value that minimized the gap for the unshifted qubits, then shifted both qubit frequencies together.

| Shift of both qubit frequencies | Normalized line spacing | Lower line’s share of the pair’s weight |
| --- | ---: | ---: |
| −0.3% | 0.006250026 | 2.8% |
| +0.3% | 0.006241172 | 97.2% |

The spacings differ by only **0.14%** relative to the downward shift. The relative strengths give a clearer answer. The upper line dominates when both qubit frequencies decrease, and the lower line dominates when they increase.

The spacing is the difference between the two transition frequencies in units of the unshifted qubit frequency. Each weight is the squared magnitude of the transition matrix element from the dressed ground state for the cavity probe $a + a^\dagger$. The last column gives `weight_lower / (weight_lower + weight_upper)` as a percentage.

To reproduce the table, [install the dependencies](#reproduction-guide) and run `python -m physics.spectrum` from the repository root. Compare `eps_minus` and `eps_plus` in `build/optics/summary.json`. The [calculation](physics/spectrum.py) also writes the full frequency sweep to `build/optics/response.csv`.

## A fixed equilibrium barrier

The quantum calculation illustrates why I checked the dynamics directly. In the molecular problem, knowing the energy cost of reaching the middle leaves a further question. Once a molecule gets there, how likely is it to keep moving into the other well?

[Li, Mandal and Huo](https://doi.org/10.1038/s41467-021-21610-9) studied how coupling to a cavity can slow a reaction through the dynamics. I used a simple double well to separate the frequency of leaving one state from the chance of completing the passage. I varied the boundary used to count a switch and tested how the sampled field state affected the estimate.

Let $x$ describe motion between configurations centered at $-1$ and $+1$. The barrier lies at $x=0$. The molecular velocity is $v$. The cavity mode has oscillator coordinate $q$ and momentum $p$. With unit masses and reduced units, the Hamiltonian is

$$
H = \frac{v^2+p^2}{2} + (1-x^2)^2 + \frac{(\omega q-gx)^2}{2}.
$$

At a fixed $x$, the preferred field position shifts to $q=gx/\omega$. The width of its thermal distribution stays the same. Integrating over all field positions with $u=\omega q-gx$ gives

$$
\int_{-\infty}^{\infty} \exp\left[-\frac{(\omega q-gx)^2}{2T}\right]dq
=\frac{\sqrt{2\pi T}}{\omega}.
$$

The integral is independent of $x$. The molecular free energy is therefore $(1-x^2)^2$ plus a constant, with a barrier of 1 in both conditions. **During a crossing, the field takes time to respond.** Its instantaneous displacement contributes a force $g(\omega q-gx)$ on the molecule. That force can affect whether the molecule continues forward or turns back, even though the equilibrium barrier is unchanged.

| Parameter | Setting |
| --- | --- |
| Temperature | $T=0.20$ |
| Bare molecular and cavity frequencies | $\omega_0=\omega=\sqrt{8}$ |
| Coupling $a=g/\omega_0$ | 0 uncoupled, 0.8 coupled |
| Independent Langevin baths | Friction 1 for each momentum |
| Integrator | [BAOAB](physics/dynamics.py), step 0.01 with two finer direct checks |
| Time per trajectory | 100 warm-up, then 30,000 production |

The uncoupled reference retains the thermally driven oscillator with $g=0$. Both conditions use the same temperatures, friction coefficients, integration rule and event definitions.

The deterministic force is $(4x(1-x^2)+g u,-\omega u)$. Each [BAOAB step](https://doi.org/10.1063/1.4802990) applies a half kick, a half drift, an exact thermal velocity update, a half drift and a half kick. The thermal update multiplies each velocity by $\exp(-h)$ and adds an independent normal draw of variance $T(1-\exp(-2h))$.

### A local prediction

Close to the saddle, a small displacement along the unstable direction grows as $\exp(\lambda t)$. For unit friction, writing $z=\lambda^2+\lambda$ gives

$$
z-4+\frac{g^2 z}{z+\omega^2}=0.
$$

The [positive root calculation](physics/estimates.py) gives growth exponents of 1.56155 without coupling and 1.21928 with coupling. Their ratio, **0.78081**, estimates the scale of the rate change in a local parabolic approximation. The approximation leaves out nonlinear motion and returns from farther away. I used the trajectories to measure those effects.

## What counts as a switch?

The left **core** A is the region $x\leq -c$. The right core B is $x\geq c$. Between them the trajectory keeps the label of the core it visited most recently. At $c=0$, assign zero to A and count forward sign changes. The main comparison uses $c=0.8$ and step $h=0.01$.

| Event in the main comparison | What the trajectory does | Why it matters |
| --- | --- | --- |
| Exit | Crosses −0.8 to the right | Begins an excursion that can still return to A |
| Forward saddle crossing | Crosses 0 to the right | Can happen several times in one excursion |
| Completed switch | Reaches +0.8 with A as the last core visited | Increments the A to B count once |

In the [illustrated passage](results/switching.png), the molecule crosses zero toward the right at 2.62, returns to the left and crosses toward the right again at 4.13. It first reaches B at 5.84. Times are measured from the beginning of the plotted segment. I selected this segment of [source 870001](data/passage.csv) to illustrate a return across the saddle. The direct comparison below uses its own 64 trajectories.

### Reconstructing the 23.4% reduction

Each integration step adds time to the state assigned at its start. With $N_i$ forward switches and $m_i$ steps assigned to A in run $i$, the rate is the total count divided by total time at risk.

$$
k_{AB}=\frac{\sum_i N_i}{h\sum_i m_i},
\qquad R=\frac{k_{AB,\mathrm{coupled}}}{k_{AB,\mathrm{free}}}.
$$

| Condition | Forward saddle crossings | Completed switches | Time assigned to A at $c=0.8$ | Completed switches per unit time |
| --- | ---: | ---: | ---: | ---: |
| Uncoupled | 1,423 | 1,101 | 472,865.43 | 0.00232836 |
| Coupled | 1,388 | 852 | 477,441.92 | 0.00178451 |

The [direct records](data/direct.csv) give $R=(852/477441.92)/(1101/472865.43)=0.766424$. The percentage reduction is $100(1-R)=23.36$ percent. Transforming the ratio interval of 0.6967–0.8433 reverses the endpoints and gives a reduction of 15.7%–30.3%.

### Sensitivity to the boundary and time step

I counted events at eight core widths on each trajectory. The sign-crossing ratio at $c=0$ was 0.9660. At $c=0.4$ the ratio was 0.7675, and moving the boundary farther into either well changed it very little. To quantify the difference, I divided the sign-crossing ratio by the main core ratio on the same resampled trajectories. The result was 1.2605 with a paired 95% interval of 1.2136–1.3093.

I then repeated the comparison at two smaller steps with independent runs.

| Step | Core ratio | 95% interval | Ratio to main step, 95% interval |
| ---: | ---: | ---: | ---: |
| 0.0100 | 0.7664 | 0.6967–0.8433 | Reference |
| 0.0050 | 0.7504 | 0.6919–0.8117 | 0.8623–1.1069 |
| 0.0025 | 0.7539 | 0.6843–0.8278 | 0.8592–1.1253 |

The three intervals for the core ratio lie below 1. Establishing five-percent agreement would require each interval in the last column to lie entirely between 0.95 and 1.05. Both intervals extend beyond that range.

## Separating exits from successful passages

A direct count gives the total switching rate. [Forward flux sampling](https://doi.org/10.1088/0953-8984/21/46/463102) also estimates the chance that a particular excursion succeeds. Each independent **source** is a long trajectory that supplies a collection of starting states.

1. Save the complete state $(x,v,q,p)$ whenever a trajectory crosses −0.8 to the right. Divide the exit count by time assigned to A to get the exit flux.
2. Pick a saved state uniformly with replacement and propagate it until the molecule returns to A or reaches the next boundary. Repeat for 4,096 trials.
3. Use successful endpoints as the starting pool for the next stage. The five targets are −0.65, −0.50, −0.34, −0.12 and +0.80.
4. Multiply the five success fractions to estimate **commitment**, the probability of reaching B before returning to A. Multiply by the exit flux for that source, then average the resulting rates.

With $E_s$ exits, $m_s$ exposure steps and $H_{sj}$ successful trials at stage $j$ of source $s$, this gives

$$
k_{\mathrm{FFS}}=\frac{1}{n}\sum_{s=1}^{n}
\frac{E_s}{0.01\,m_s}\prod_{j=1}^{5}\frac{H_{sj}}{4096}.
$$

Averaging each source's product preserves the relationship between its flux and its chance of success. [Work through the numbers for source 870001](data/README.md#one-launch-by-hand).

| Larger repeat, 96 sources per condition | Uncoupled | Coupled | Coupled / uncoupled with 95% interval |
| --- | ---: | ---: | ---: |
| Exit flux | 0.222879 | 0.223188 | 1.0014 [0.9978, 1.0050] |
| Commitment per exit | 0.010152 | 0.007749 | 0.7633 [0.7421, 0.7854] |
| Mean rate | 0.002263 | 0.001729 | 0.7642 [0.7431, 0.7863] |

The interval for the exit flux ratio includes 1. The commitment estimate falls by about 2.40 completed passages per 1,000 exits. This locates the reduction in what happens **after departure**. These probabilities start at −0.8, so dividing completed switches by the number of saddle crossings at zero would answer a different question.

### Comparing the two estimators on the same trajectories

The initial experiment with 24 sources per condition gave a coupled-to-uncoupled ratio of 0.7409 [0.6944, 0.7915]. I also compared forward flux sampling with direct counting on the very same source trajectories. In the initial uncoupled group, the ratio of these two estimators was 0.9277 [0.8753, 0.9837]. The discrepancy did not recur in the larger uncoupled group, 1.0174 [0.9839, 1.0519]. I report the two experiments separately in the [results](results/estimates.csv).

## Restarting the cavity

Suppose a simulation saves the molecular position and velocity at an interface but discards the cavity state. Can it safely draw a replacement from the equilibrium distribution?

A trajectory that **just reached** an interface has a history. Its field position and momentum can still reflect the motion that brought it there. An equilibrium sample at the same molecular position can erase that information. To measure the effect, I kept $x$ and $v$ fixed at each selected starting point and tested four ways to continue it.

| Restart rule | What changes at each trial | Rate change on 96 fresh coupled sources, 95% interval |
| --- | --- | ---: |
| `keep` | Keep both field variables | Reference |
| `q` | Redraw oscillator position | +8.4% [+6.4%, +10.5%] |
| `p` | Redraw oscillator momentum | −9.6% [−11.7%, −7.4%] |
| `both` | Redraw both | +4.3% [+1.9%, +6.9%] |

I drew each replacement from its conditional thermal law, using independent standard normal variates $Z_1$ and $Z_2$.

$$
q'=\frac{gx+\sqrt T\,Z_1}{\omega},
\qquad p'=\sqrt T\,Z_2.
$$

![Position replacement raises the rate estimate while momentum replacement lowers it in both the repeat and the fresh cohort. Replacing both raises the estimate by a smaller amount than replacing position alone.](results/restarts.png)

The two single-variable changes shift the estimate in opposite directions. **All four rules use the same physical coupling.** Their differences measure the effect of changing the starting states for the sampled paths. Saving both field variables alongside the molecular state preserves the correlations present at arrival.

The repeat uses the 96 coupled sources from the larger flux experiment. I tested the four rules again on 96 fresh coupled sources. These exploratory comparisons followed an earlier two-rule experiment. The fresh cohort has no uncoupled arm. As a control, I applied all four rules to the original 96 uncoupled sources. Every trial retained the same parent index, step count and success flag, as expected when the field exerts no force on the molecule.

### Do the two changes combine independently?

If the two replacements combined multiplicatively, the ratio $k_{\mathrm{both}} k_{\mathrm{keep}}/(k_q k_p)$ would equal 1. It was 1.0788 [1.0550, 1.1039] in the repeat and 1.0647 [1.0378, 1.0921] in the fresh cohort. Each stage changes which paths survive to the next one, so the two individual effects alone do not predict the joint result.

## Uncertainty and random streams

The [analysis](physics/estimates.py) uses 20,000 bootstrap draws. I take the 2.5th and 97.5th percentiles for each comparison. To avoid treating related observations as independent, I resample complete trajectories or sources.

- **Direct trajectories.** Resample 32 trajectories per condition at each time step. Reuse each draw across all eight definitions of a switch.
- **Forward flux sampling.** Resample whole sources, including all stages and descendants. The 4,096 trials at a stage can share ancestors.
- **Paired comparisons.** Keep all restart protocols and the direct count for a given source together. Draw the two coupling conditions independently.

| Operation | Stream |
| --- | --- |
| Direct bootstrap | NumPy `default_rng(895)`, step order 0.01, 0.005, 0.0025 |
| Initial and larger flux bootstraps | 551267 and 551268, uncoupled draws before coupled draws |
| Fresh paired bootstrap | 7312026 |
| Physical direct trajectory | Its [seed](data/README.md#independent-units) |
| Physical source with seed $s$ | $1000s+1$ |
| Stage $i=0,\ldots,4$ | Add $10+i$, $20+i$ and $30+i$ to $1000s$ for parent selection, propagation and redraws |

The [simulation engine](physics/dynamics.py) uses the 64-bit Mersenne Twister and polar normal draws. Protocols share the selection and redraw streams. Propagation draws can diverge when the trial lengths change.

## Reading the results file

Every row of [estimates.csv](results/estimates.csv) contains a ratio and its lower and upper 95% bounds. The prefix of `contrast` identifies the denominator. In the files, `free` means uncoupled.

| Prefix | Numerator | Denominator | Rows |
| --- | --- | --- | ---: |
| `direct/` | Coupled rate for the given step and width | Uncoupled rate for the same settings | 24 |
| `relative/` | Direct ratio at the given width | Direct ratio at width 0.8 and the same step | 24 |
| `refinement/` | Main core ratio at a finer step | Main core ratio at step 0.01 | 2 |
| `ffs/` | Coupled exit flux, commitment or rate | Corresponding uncoupled quantity | 6 |
| `internal/` | Forward flux rate | Direct rate on the same sources | 4 |
| `redraw/` | Rate after the specified replacement | Rate retaining the full state | 9 |
| `interaction/` | Product of the joint replacement and retained rates | Product of the two single replacement rates | 3 |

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

Version 1.1.1 updates the explanation and retains the numerical results of version 1.1. The CSV check compares with [those results](results/estimates.csv) to absolute tolerance $2\times10^{-12}$. Physical replay checks each directed count, exposure, exit count and recorded stage quantity exactly. The illustrative state vectors use a tight floating-point tolerance. Different math libraries or processor optimizations can cause long stochastic paths to depart from the saved stream. A mismatch reports the relevant seed or stage.

## References

- M. Abubakar (2021). *Light matter interaction beyond the rotating wave approximation*. BS Physics thesis, COMSATS University Islamabad, Lahore Campus.
- L. Garziano et al. (2016). [One photon exciting two or more atoms](https://doi.org/10.1103/PhysRevLett.117.043601). *Physical Review Letters* 117, 043601.
- X. Li, A. Mandal and P. Huo (2021). [Cavity frequency dependence in vibrational polariton chemistry](https://doi.org/10.1038/s41467-021-21610-9). *Nature Communications* 12, 1315.
- R. J. Allen, C. Valeriani and P. R. ten Wolde (2009). [Forward flux sampling for rare event simulations](https://doi.org/10.1088/0953-8984/21/46/463102). *Journal of Physics: Condensed Matter* 21, 463102.
- B. Leimkuhler and C. Matthews (2013). [Langevin integration and configurational sampling](https://doi.org/10.1063/1.4802990). *Journal of Chemical Physics* 138, 174102.

[Return to the study](README.md)
