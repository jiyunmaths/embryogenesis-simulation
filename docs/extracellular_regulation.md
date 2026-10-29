# Finite extracellular signaling and population regulation

## Question and prospective decision

Does the stage-dependent population regulation seen with an algebraic exposure
average survive when secreted signal has a finite capacity, a finite response
time and conservative exchange? Separately, does assuming fast intracellular
regulation determine the result? This is a frozen-geometry comparator, not a
new developmental cohort or a replacement for the production GPU model.

The [first regulatory comparator](regulatory_comparator_assessment.md) has only
partial numerical acceptance. This experiment does not repair its excluded
trajectory. Both studies independently read the accepted compact geometries
from the [population assay](population_regulation_assessment.md), histories
1101–1103, feedback-off t=258, at both source clocks. All regulatory states are
newly initialized. No mature GM chemical pattern is imported.

## Equations and physical interpretation

Each cell has continuously evolving intracellular activities $N_i$ and $G_i$.
Its associated extracellular compartment has concentration $F_i$ and fixed
capacity $E_i=\eta V_i$, with $\eta=0.1$ and measured cell volume $V_i$.
The genes read **local extracellular concentration** $S_i=F_i$:

$$
\begin{aligned}
\dot N_i &= \frac{\alpha}{1+(F_iG_i/K^2)^2}-N_i,\\
\tau_G\dot G_i &= \frac{F_i}{1+N_i^2}-G_i,\\
\tau_F E_i\dot F_i &= E_iN_i-E_iF_i
  +\ell^2\sum_j g_{ij}(F_j-F_i).
\end{aligned}
$$

$N$ promotes signal production; signal promotes $G$; $N$ inhibits $G$;
signal together with $G$ inhibits $N$. The intracellular regulatory form is
adapted from [Saiz et al. (2020), Appendix A1–A3](https://doi.org/10.7554/eLife.56079).
The finite-volume extracellular balance is an additional modeling assumption,
not that paper's neighborhood average. $N$, $G$ and $F$ are dimensionless
NANOG-like, GATA6-like and FGF-like activities, not fitted measurements.

| Quantity | Meaning and reason for the choice |
| --- | --- |
| $\alpha=10$, $K=0.9$ | Same production and regulatory scale as the preceding comparator; held fixed to isolate transport and timing. |
| $\tau_G$ | Response time of the intracellular regulator relative to the unit decay time of $N$. |
| $\tau_F$ | Response time of the entire extracellular balance, including production, decay and exchange. |
| $E_i$ | Explicit extracellular capacity assigned to a cell. A fixed fraction of cell volume is a coarse closure, not a measured extracellular porosity. |
| $g_{ij}=g_{ji}\geq0$ | Inherited contact-area/distance conductance, reinterpreted as an extracellular exchange proxy. No external bath or flux through the outer boundary. |
| $\ell^2$ | Diffusion-to-decay ratio, with squared-length units relative to the dimensionless geometry. Effective diffusivity is $\ell^2/\tau_F$. |

The secretion rate per cell volume is $\eta N_i/\tau_F$. This choice makes a
uniform stationary signal equal to uniform $N$; it is not a measured secretion
rate. With $\Delta_E=-\operatorname{diag}(E)^{-1}K_g$ and
$K_g=\operatorname{diag}(g\mathbf1)-g$, exchange obeys
$\Delta_E\mathbf1=0$ and $E^T\Delta_E=0$. Consequently,

$$
\frac{\mathrm d}{\mathrm dt}\sum_iE_iF_i
=\frac{1}{\tau_F}\sum_iE_i(N_i-F_i).
$$

Only exchange conserves amount; production and degradation do not. At a
fixed $N$, the stationary signal is
$F=(I-\ell^2\Delta_E)^{-1}N$. Its strongly mixed limit is the
**capacity-weighted** mean of $N$, unlike the preceding arithmetic global
average. Changing $\tau_F$ at fixed $\ell^2$ changes response time without
changing this stationary kernel. This test varies physical diffusion and decay
together; it does not isolate degradation with diffusivity held fixed.

These compartments still inherit cell-contact topology. They do not resolve
intercellular gaps, receptor binding, uptake, a surrounding medium, or changing
extracellular channels. Conservative bookkeeping does not validate this
geometric closure. The purpose is to remove instantaneous exposure averaging
before deciding whether a spatial extracellular field is needed.

## Frozen design, before examining outcomes

The [configuration](extracellular_regulation_config.json) registers 24 families:
three existing histories, two transport scales and four timing settings.
Let $\lambda_{\rm ref}$ be the pooled median of the 45 positive eigenvalues of
$-\Delta_E$ from the three fine-clock starting graphs. Set
$\ell^2\lambda_{\rm ref}=1$ (local) or 10 (extended). These are dimensionless
smoothing regimes, not measured ligand ranges or an exactly global limit.
Calibration uses geometry only and is frozen across both source clocks,
interventions and histories; it is never recalculated after adding/removing
cells. The arbitrary capacity fraction and this calibration do not separately
identify a physical porosity and diffusivity.

The four $(\tau_G,\tau_F)$ pairs are $(0.1,0.1)$, $(1,0.1)$, $(0.1,1)$ and
$(1,1)$. A zero-exchange autocrine control accompanies each family. Before
formation, compute the uniform-state growth rate for every discrete mode:
the intracellular/extracellular local 3-by-3 Jacobian has its $F,F$ entry
shifted by $-\ell^2\lambda_k/\tau_F$. Compare the maximum against the full
Jacobian in unit tests. Do not select or discard families using the spectrum.

Initial $N_i=3\exp(0.01z_i)$ uses the same centered Gaussian draw and seed rule
as the preceding comparator; $G_i=N_i/(1+N_i^2)$ and $F_i=N_i$. This is a
declared transient preparation, not an equilibrated signal field. Formation
lasts 120 units with samples every 0.25. There is no imposed fate locking.

Reuse the earlier observation thresholds, stage-selection rule, deterministic
pair-selection seed, graph surgery, intervention horizon and sham
counterfactual without adjustment:

- **Early:** first fine-clock sample with at least two N-high cells, two G-high
  cells and two progenitor-like profiles. Both source clocks and solvers must
  agree on all primary labels at that sample.
- **Mature:** t=120, fully resolved mixed profiles and a stable stationary
  endpoint at both clocks and with both solvers. Missing early windows or
  nonstationary mature states are reported as ineligible, not rescued by
  changing the sampling time or horizon.
- Up to four deterministic pairs per high, low and mixed class; remove or
  duplicate each pair, alongside a sham. Post-intervention duration 240,
  samples every 0.5, late window 24. The nearest attainable composition is
  measured relative to the matched sham. Surviving cells and donor copies
  receive their own sham final roles in the no-response counterfactual, so
  normal differentiation of progenitors is not counted as compensation.
- Deletion removes the selected cell **and its assigned extracellular
  compartment and signal amount**. Addition duplicates intracellular state,
  extracellular concentration and capacity, and the donor's incident edges;
  it creates no new–new edge. Rebuild diagonal flux balances. This is abstract
  compartment surgery, not physical laser ablation or insertion into a fixed
  extracellular volume. Account separately for $V_iN_i$, $V_iG_i$ and $E_iF_i$.

Primary N-high requires $N>0.8x_M$ and $G<G_*$; G-high requires $N<0.2x_M$
and $G>G_*$, where $x_M=\alpha/[1+(2K)^{-4}]$ and $G_*$ is the uniform
equilibrium's G level. Intermediate profiles are unassigned; progenitor-like
requires $0.2x_M\leq N\leq0.8x_M$ and $G\geq G_*/2$. These labels never enter
the equations. Repeat outcome scoring with 0.15/0.85 and 0.25/0.75 thresholds.
“Improvement” means a smaller final composition error than the sham-derived
counterfactual; it does not imply full restoration or irreversible identity.

No further opposing-signal challenge is included: the present questions are
transport and timing. Pair identities can differ between variants because
their early profiles can differ. Thus intervention panels are stage-matched
by a fixed rule, not identical cell pairs across all variants.

## Numerical gates, reporting and reproduction

Radau and BDF independently integrate every path at rtol $10^{-10}$ and atol
$10^{-12}$. Require positive finite states, maximum sampled log discrepancy
below $10^{-5}$ between solvers and below 0.01 between source clocks, and
identical primary outcomes and final labels. Stationarity requires maximum
absolute RHS below $10^{-6}$ and largest Jacobian real part below $-10^{-8}$.
An unsettled endpoint is a scientific nonresolution, separate from solver
agreement. Keep failed comparisons excluded and visible; do not relax gates
or retune coefficients after seeing results. A separate saved-data audit
reconstructs equations, flux balances, graph surgery and composition outcomes.

Report outcomes **by history**, with nested intervention counts and explicit
denominators. These are three reused geometries, not 24 independent embryos.
Success would support population regulation under the tested conservative
signaling closure; failure would limit the earlier averaging-based inference.
Neither outcome establishes identity inheritance, developmental allocation,
biological FGF transport, or shape organization.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m embryo.frozen_assays prepare --config docs/extracellular_regulation_config.json --root /mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/extracellular-regulation
python -m embryo.frozen_assays run --root /mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/extracellular-regulation
```

Choose a fresh root when reproducing. Existing outputs are never overwritten.
The shared adapter's preceding version is preserved under
`archive/study-source-snapshots/2026-10-28-before-extracellular-regulation/`;
earlier protocols retain their original source snapshots and qualifications.
