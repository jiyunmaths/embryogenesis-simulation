# Fixed-kinetic network formation: amplification without sustained contrast

**Decision, 11 November 2026:** the completed theoretical assay passes its
numerical checks but does **not** produce sustained opposing regulatory
profiles. Replacing the shared pool with finite local exchange at the declared
rate does not restore formation from the tested microscopic receptor seeds.
Do not proceed automatically to identity challenges, growing graphs or division
from this preparation. No separated profiles were generated to challenge or
inherit.

This is a different question from the still-blocked experimental circuit
comparison. It reads simulated activities directly, uses no fluorescence map,
fits no experimental outcomes and changes none of the earlier measurement
failures. It adds no claim of biological identity or embryo validation.

## Fixed preparation

The [pre-outcome protocol](regulatory_network_formation_protocol.json) fixes
sixteen identical source circuits on one periodic ring, unit effective
signal-pool capacities, edge conductance 0.0825 and source ligand turnover.
The comparator has an exactly shared but fully evolving pool of total capacity
16. Uniform means, initial ligand amount, intracellular parameters and
secretion/loss laws match. The local exchange rate is an uncalibrated
theoretical choice, not a measured permeability.

All cells start with G=N=0, R=2.8, E=0.25 and F=0.066, following the existing
source preparation. These are not mapped experimental ICM or zygote states.
Three balanced receptor profiles, each tested with both signs, have relative
amplitude 1e-6: long wavelength, alternating and broad-spectrum. An exactly
uniform control is also run in each preparation. There is no maintained
cell-specific instruction, biochemical parameter heterogeneity or continuous
noise. No identities or target proportions are supplied.

## Nonlinear result

Values below are box-normalized gene ranges in the tighter-Radau primary
solutions. Numerical variants and perturbation signs are controls, not
independent developmental histories.

| Preparation, six seeded conditions | Largest G range at any time | Largest N range at any time | Sustained opposing contrast |
| --- | ---: | ---: | --- |
| Local exchange | 1.5501e-6 | 1.4490e-6 | None of six |
| Evolving shared pool | 1.5522e-6 | 1.4530e-6 | None of six |

The registered screen requires both ranges above 0.001 with negative centered
G/N covariance at every saved observation in time 80–100. Neither preparation
approaches that size at any time. The largest primary endpoint ranges are
below 5e-10; these tiny residuals are below the maximum solver path-comparison
scale and must not be interpreted as retained distinct states. Both exact-
uniform controls preserve symmetry.

The common endpoint has approximately G=0.96038, N=1.50072, R=2.54111,
E=0.21148 and F=0.058544 in model units. It remains slightly time-dependent:
the box-scaled uniform RHS is 5.01e-6. No equilibrium solve was performed, so
this is an approaching common profile, not a verified attractor or a mapped
experimental double-positive class.

## Mechanistic result: a short growth window followed by contraction

The time-dependent variational calculation follows the actual common trajectory
instead of treating development as one frozen equilibrium. All nine distinct
ring Laplacian modes and the well-mixed transverse block were integrated.

| Perturbation block | Largest finite-time normalized gain | Peak time | Gain from time zero to 100 |
| --- | ---: | ---: | ---: |
| Local lowest nonuniform mode, lambda=0.012560 | 6.3834 | 2.75 | 0.00031991 |
| Local alternating mode, lambda=0.330000 | 5.7409 | 2.50 | 3.31e-11 |
| Shared-pool transverse block | 4.6210 | 2.50 | 0.00120365 |

Every other nonuniform local mode also ends with a gain below one. The uniform
mode's peak is 6.4212; it changes the common trajectory and is not spatial
symmetry breaking. Gains are singular values of propagators normalized by fixed
activity bounds. They optimize over mathematical directions, some outside the
initial nonnegative box; they are not measured biological gains or probabilities
that noise creates a fate.

Instantaneous frozen growth rates become positive early, reaching about 1.17,
but are negative at the endpoint. Combined with the propagators, this shows
why an early positive eigenvalue is insufficient to predict persistent
differentiation: available amplification is transient, and the tested feasible
perturbations subsequently contract. Because the common endpoint is not a
verified equilibrium, its frozen negative eigenvalues do not establish an
asymptotic stability theorem.

Local communication changes the dynamics: its early optimized gain is larger
than the shared-pool gain, while its eventual contraction is stronger. That
effect does not create a self-sustaining opposing program at this setting.
The feasible nonlinear receptor responses agree with the linear predictions,
including the broad profile that excites every nonuniform Fourier mode.

## Numerical verification

All **100 registered integrations** complete in **146.7 seconds** with two
one-thread CPU workers: four common references, forty variational trajectories
and fifty-six nonlinear trajectories. There are zero roots, fits, new
developmental histories, experimental scores or GPU jobs.

| Check | Maximum discrepancy | Registered limit |
| --- | ---: | ---: |
| Normalized solver path | 1.115e-9 | 1e-7 |
| Eligible positive-log path | 2.571e-9 | 1e-5 |
| Relative propagator comparison | 1.177e-9 | 1e-7 |
| Seed-scaled linear-response comparison | 4.787e-7 | 0.01 |
| Relative total ligand budget | 4.021e-15 | 1e-9 |
| Exact-uniform symmetry | 5.551e-16 | 1e-8 |
| Sign-pair rotation comparison | 4.786e-13 | 1e-7 |
| Common uniform trajectory | 1.091e-9 | 1e-7 |

All accepted internal states remain inside the declared physical box. The
analysis passes **376 numerical checks**. Sixty-two manufactured and source
regression tests pass, including independent equations, complex-step
Jacobians, graph-mode projection, conservative exchange and budget identities.

A separate reader passes **1,583 checks**, independently reconstructing all
376 registered numerical checks and the scientific outcome. It uses source
equations, complex-step spectra, Gram-matrix gains and real orthogonal graph
eigenvectors instead of the runner's Fourier reconstruction. It imports no
assay analysis helper and performs no additional integrations. Figure residuals
below twice the maximum path-comparison discrepancy are explicitly shaded as
unresolved at that comparison scale.

## Consequence for the identity study

Together with the earlier cue-withdrawal result, this supports a scoped
distinction: the chosen published circuit can maintain an established split
under one preparation, but its endogenous communication does not initiate a
resolved split from these small temporary differences in this assay.
Maintenance capacity alone is not a formation mechanism.

This does not show that all local networks, signal-exchange rates, preparations,
transient cues or stochastic versions fail. Nor does it show that cell identity
must be autonomous or irreversible. The next missing mechanism is how a
population acquires a differentiation trigger. A source-matched test of initial
or transient extracellular FGF heterogeneity would address that question; it
should be registered separately and remain a theoretical study until the
experimental measurement dependencies are supplied. No larger seed,
conductance sweep, continuous-noise forcing or longer horizon was added to
rescue this result.

## Artifacts and reproduction

Full accepted states, observations, registration, source copies, independent
auditor and PNG/SVG figures are stored under:

`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/regulatory-network-formation-v1/`.

The source-pinned result SHA-256 is
`4596037ce06eb152b1fa6e5949a6d6d428423058a6671c9e8edfdaf07f83d725`.
The accepted raw artifact set occupies about 60 MB on data4. The manuscript
and production GPU/developmental backends are unchanged.

```bash
python -m pytest -q tests/test_network_formation.py tests/test_spatial_ligand.py tests/test_tristable.py
python -m embryo.network_formation --output /tmp/regulatory-network-formation --execute
```

[Method](regulatory_network_formation.md),
[protocol](regulatory_network_formation_protocol.json),
[implementation](../embryo/network_formation.py).
