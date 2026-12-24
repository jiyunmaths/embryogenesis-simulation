# Formation from a stable coexpressing progenitor

Registered before new integrations on 13 November 2026.
[Protocol](progenitor_formation_protocol.json). The qualified
[state map](identity_state_map_assessment.md) establishes stable differentiated
alternatives and a stable endogenous coexpressing equilibrium at the same
reference coefficients. This study asks how the latter can be left.

Twenty-four random preparations of sixteen cells start at that coexpressing
root, with a crossed initial-heterogeneity/fluctuation design. Here G,N,R,E
are the published circuit's GATA6-, NANOG-, FGFR2-associated and active-ERK
model activities. They are not calibrated protein measurements.
 They are model
preparations, not developmental histories. All kinetics, source and loss rates
are unchanged. There are no prescribed cell identities, expression motifs,
reception cues, geometry changes, divisions or fitted targets.

## Mean-preserving initial heterogeneity

For G,N,R separately, draw independent uniform values across cells, subtract
the cell mean, and divide by the largest absolute centered value. Call the
result z_ij. Then

$$
x_{ij}(0)=x_j^*+\alpha\,d_j z_{ij},\qquad
 d_j=\min(x_j^*,B_j-x_j^*),\qquad \alpha\in\{0,0.25,0.75\}.
$$

Here x* is the reference equilibrium, B_j is the deterministic production
bound, and alpha is a fraction of the distance to the nearest bound. It is
not a percentage of experimental variation. Every preparation has exactly the
same initial mean for each gene. No clipping is needed. ERK E and ligand start
at the root. This supplies the uniform-mean control without a mean-expression
confound. All three amplitudes share the same random directions. The maximum normalized
initial deviations allowed by this construction are:

| alpha | max absolute change in g | max absolute change in n | max absolute change in R/B_R |
|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 |
| 0.25 | 0.10904 | 0.04786 | 0.11344 |
| 0.75 | 0.32711 | 0.14357 | 0.34033 |

These are bounds, not experimental standard deviations. Even at alpha=0.75,
g initially lies between approximately 0.109 and 0.763, so no cell is put
into either strict N/G band at the start. This is checked explicitly.


## Fluctuations and transport

Cross each amplitude with expression noise off, Omega=300, or Omega=100.
The same chemical-Langevin law as the previous formation study acts on G,N,R;
these noise scales remain uncalibrated. Noise stops exactly at time 100.
Full intracellular and finite ligand dynamics continue without noise to 200.
Negative gene-state corrections and ERK-bound corrections are measured;
gene activities are not capped at their deterministic production bounds.

Compare a finite shared pool, a ring, and a degree-six circulant. The local
graphs have the same total outgoing conductance per cell. Every context uses
identical initial profiles and paired noise. No chemistry is frozen or replaced
by a prescribed reservoir. Conservative production/loss budgets are recorded
throughout. The initial cohort and Brownian batch seeds are fixed in the protocol.

## Readouts and interpretation

Use the original activity bands on ten-unit G/N means at 50,100,150,200.
An opposing-profile pattern has at least two N-band and two G-band cells.
Also report the stricter nearly-resolved condition: at least twelve cells in
those two bands. A retained pattern is observed at all three post-exposure
readouts 100,150,200. It need not involve unchanged individual cells; report
cell transition matrices and continuous G/N changes separately.

Each condition reports population counts/fractions and Wilson intervals.
Six of twenty-four retained preparations is the fixed condition-level effect
floor, not a biological validation threshold. Paired contrasts additionally
require magnitude at least 0.25 and greater than two paired standard errors.
Both timestep decisions must agree. Absence of a resolved effect at these
finite settings is not a general impossibility result.

## Numerical gates and stopping

Pair h=0.00125 with 2h using summed Brownian increments. Four workers each
advance a fixed six-preparation batch. Record complete sampled cell/ligand
states, exact one-unit G/N averages, sampled last-step inputs/noise, integrated
production/loss, projection statistics and all-step conservation diagnostics.
An independent reader reconstructs last updates, window means, budgets,
profiles, transitions, paired decisions and provenance without producer imports.
BDF/Radau compare the first two predetermined noise-off preparations at all
amplitudes/contexts. Manufactured tests check the drift, exchange conservation,
Brownian pairing, positive two-profile stationary control, initial mean,
noise switch, readout accounting and correction instrumentation.

No new amplitudes, coefficients, seeds, horizons or refinement after outcomes.
A failed gate is reported. No empirical datasets are opened. This is formation
and finite-window retention of model profiles; autonomous identity and division
remain separate milestones.

## Causal limits of the controls

Matching initial gene means does not match every nonlinear reaction rate.
In particular, q(N) is nonlinear, so initial N heterogeneity can change the
mean secretion even when mean N is identical. That is part of the coupled
response to the declared perturbation, not a separately isolated secretion
mechanism. Future mean expression and ligand are free to change. Ongoing-noise
contrasts likewise include induced changes in means, covariances and boundary
corrections; they do not isolate variance while holding the signal path fixed.
Neither random initial heterogeneity nor the noise scale is experimentally
calibrated. A successful condition demonstrates a conditional model mechanism,
not spontaneous embryonic differentiation or a physiological trigger.

## Completed assessment

[Results, limits and next decision](progenitor_formation_assessment.md).
The fixed study qualifies numerically; partial profile differentiation is
transport-dependent, and complete two-band resolution remains rare.
