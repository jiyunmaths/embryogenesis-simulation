# Draft: formation while the number of cells increases

**Not registered and not launched.** Timing, source/partition choices, seeds,
solver settings, numerical gates and decision thresholds remain undecided and
must be registered before outcomes. There is no automatic follow-up job.

## Next question

Can initially equivalent coexpressing cells develop different regulatory
profiles while undergoing one 16→32 cleavage during the fluctuation phase?
This moves beyond interventions on already mature allocations. It does not
claim development from a zygote, complete two-lineage resolution, physiological
noise, biological inheritance or a calibrated experimental prediction.

Use unchanged reference kinetics, full G/N/R/E and finite ligand dynamics.
Compare all paired preparations in an undivided control and one declared
cleavage arm, with the same fluctuation exposure and subsequent noise-free
observation period. Division timing must be chosen independently of whether a
particular preparation has formed a desired profile; do not divide only
successful cells or select opposing-pattern preparations. This is a growth
in cell number at fixed total capacity, not net tissue-volume growth.

## Capacity, amounts and ligand

Let mother capacity V split into fV and (1−f)V. Declare whether G/N/R amount
proxies partition proportionally to capacity, retaining concentrations, or by
another fixed conservative rule. Copying E concerns an activity fraction,
not an ERK molecule count. All per-mother amounts, capacities, ancestry and
cumulative ligand counters must be audited at the event. No clipping at
G/N/R production-bound normalizers is permitted.

Start with the shared finite pool to isolate cleavage from transport-network
remapping. Preserve total ligand amount Q and total capacity across division:

$$
F=Q/V_{\mathrm{total}},\qquad
\dot Q=\sum_i V_i q(N_i)-k_F Q.
$$

Preserve the original budget origin and inherited production/loss counters;
new marker quadratures may restart explicitly. Never replace total capacity
by the new cell count or double ligand/secretion merely by duplicating cells.
The shared-pool capacity and the volume surrogate weighting intracellular
amounts are model assumptions, not resolved extracellular/cytoplasmic geometry.

## Noise must scale with the declared volume surrogate

For gene concentration/activity x in a compartment of fixed capacity V between
events, use the declared chemical-Langevin relation

$$
dx=(p-d)\,dt+
\sqrt{\frac{p+d}{\Omega V}}\,dW,
$$

where p and d are production and loss per unit capacity and Omega refers to
the unit-capacity noise scale. Equivalently, the amount proxy A=Vx has noise
amplitude sqrt[V(p+d)/Omega]. Smaller daughters therefore have larger
concentration fluctuations without changing the reference Omega to rescue an
outcome. This remains uncalibrated until model activities and capacities are
linked to molecular counts. If continuous capacity growth is introduced later,
amount dynamics and the corresponding concentration-dilution term must be stated.

A useful pairing preserves the undivided mother's Gaussian draw xi and adds
an independent branch draw eta:

$$
\xi_0=\sqrt f\,\xi+\sqrt{1-f}\,\eta,\qquad
\xi_1=\sqrt{1-f}\,\xi-\sqrt f\,\eta.
$$

The daughter draws are independent standard Gaussians, while
sqrt(f) xi_0 + sqrt(1−f) xi_1 equals xi mathematically. Thus copied daughters'
capacity-weighted aggregate noise agrees with the mother's at the instant
when their rates agree. Nonlinear subsequent paths need not coincide.
Declare branch streams and timestep Brownian pairing in advance; do not
recover a replay draw by summing transformed floats when exact replay matters.
Division must align with both numerical clocks or use an explicitly qualified
event treatment. Projection rates and every timestep outcome mismatch remain
visible.

## Readouts, qualification and stopping

Track continuous profiles, N/G/coexpressing fractions, their formation times
under an explicitly defined observation rule, and mother/daughter outcomes.
Keep maternal-family denominators alongside daughter counts; two copied
daughters must not manufacture two independent lineage observations.
Differentiate new differentiation after cleavage from persistence of differences
already present at the event. Include noise-free copy/amount checks and
appropriate timestep qualification before interpreting stochastic effects.
No extra pulse grid or mature-state challenge series is proposed.

A growing local graph is a separate extension. It requires a conservative
mass matrix, declared edge-conductance and ligand mapping at division, gap/
medium law and controls separating transport remapping from partition. Merely
changing a ring from 16 to 32 nodes is not 3D embryogenesis.

After one registered bounded experiment, assess its failure or null effect
without stronger noise, another division time, added cohorts, longer runs or
new division rounds chosen to obtain resolution. Fresh zygotes, realistic
cell-cycle mechanics and an experimental observation model remain separate
milestones.
