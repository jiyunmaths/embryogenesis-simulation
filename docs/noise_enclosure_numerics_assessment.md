# Enclosure response passes the conditional numerical check

Completed and reviewed 12 November 2026. All **37 registered gates** and **718
independent reconstruction checks** pass. The study took **848.28 seconds
(14.1 minutes)** on one CPU thread. This qualifies the tested enclosure response
from common saved states; it does not qualify stochastic formation or calibrate
the noise law. [Fixed method](noise_enclosure_numerics.md),
[protocol](noise_enclosure_numerics_protocol.json).

## What was compared

The first 24 original populations eligible at both noise scales 300 and 100 were
selected using only their pre-intervention sites. All executions reuse their
exact time-100 intracellular states, local ligand, intervention sites and graph
rules. Four matched branches remain: untouched, host N-dominant copies on both
sides, one copy beside/one apart, and coactive copies on both sides.

The historical clipped Euler–Maruyama rule runs at steps 0.0025, 0.00125 and
0.000625 on Brownian-bridge-coupled paths. Reflection of negative G/N/R proposals
at 0.000625 is a separately declared boundary-policy sensitivity, not another
solver for an independently validated molecular model. ERK projection remains
unchanged. No kinetics, noise levels, windows, subset or gates changed after
outcomes. Preparations are not reintegrated or refined.

## Outcome at model time 300

| Execution | Noise scale | Enclosed host leaves N band | One-sided control | Untouched | Coactive on both sides |
|---|---:|---:|---:|---:|---:|
| Clip, step 0.0025 | 300 | 17/24 | 0/24 | 0/24 | 0/24 |
| Clip, step 0.00125 | 300 | 17/24 | 0/24 | 0/24 | 0/24 |
| Clip, step 0.000625 | 300 | 17/24 | 0/24 | 0/24 | 0/24 |
| Reflect, step 0.000625 | 300 | 17/24 | 0/24 | 0/24 | 0/24 |
| Clip, step 0.0025 | 100 | 23/24 | 0/24 | 0/24 | 0/24 |
| Clip, step 0.00125 | 100 | 23/24 | 0/24 | 0/24 | 0/24 |
| Clip, step 0.000625 | 100 | 23/24 | 0/24 | 0/24 | 0/24 |
| Reflect, step 0.000625 | 100 | 23/24 | 0/24 | 0/24 | 0/24 |

All four executions agree on the individual hosts' final activity-band labels,
not merely the total number leaving the N-dominant band. The enclosed hosts'
four-band mixtures are **7 N-dominant, 1 G-dominant, 15 coactive, 1 other** at
noise scale 300 and **1 N-dominant, 4 G-dominant, 18 coactive, 1 other** at 100.
Most changes therefore restore coactivity rather than produce an opposing
G-dominant profile. These are ten-unit window-average activity bands, not
permanent identity changes or an experimental lineage classifier.

![Conditional enclosure response](images/noise-enclosure-numerics.png)

The bars show the same 24 paired preparations, with levels, executions and
branches nested. These are zero new developmental histories. The selected
subset's fractions do not replace the full parent cohort's 56/93 and 88/95
estimates. No new general population rate is inferred.

## Numerical evidence and boundary diagnostics

| Diagnostic | Observed | Registered limit |
|---|---:|---:|
| Historical-step replay of parent states, ligand and window means | Exactly equal | 1e-12 |
| Finest two clipped runs: maximum readout fraction difference | 0.002315 | 0.125 |
| Finest two clipped runs: maximum mean normalized host G/N difference | 0.000321 | 0.05 |
| Reflection versus clipping: maximum readout fraction difference | 0.002315 | 0.125 |
| Reflection versus clipping: maximum mean normalized host G/N difference | 0.0000721 | 0.05 |
| Maximum recorded relative ligand-budget residual | 3.38e-14 | 1e-10 |
| Maximum recorded active-cell transport-sum residual | 1.78e-17 | 1e-12 |

The fraction differences include whole-population bands as well as host loss,
across both observation windows and every branch. A difference of 0.002315 is
about 0.23 percentage points. Finest-step comparisons show zero individual host
loss-status disagreements at both times 200 and 300 in every branch.
As an additional saved-data diagnostic, the maximum paired individual host
G/N window discrepancy is 0.004205 between the finest clipped runs and 0.001923
under reflection, after bound normalization. These are not additional gates.

Boundary corrections do occur. In the enclosed branch at the finest clipped
step, G proposals are negative in about **0.0207%** of active-cell steps at
noise scale 300 and **0.2338%** at 100. N has very rare corrections at 100;
R and ERK have none in this branch. Smaller timesteps reduce per-step hit rates,
but the accumulated corrections do not disappear. Reflection changes these
corrections while leaving every host's final band unchanged in this subset.
The supported conclusion is limited sensitivity of the tested response to
these choices, not that positivity corrections are absent or physically correct.

The 20 focused preflight tests passed before execution. The independent reader
imports no producer/model analysis and performs no new integration. It checks
parent/source/array hashes, original-cell mapping, initial copies, graph
reciprocity, all saved activity counts, boundary-summary arithmetic, sampled
ligand balances and every registered decision. Recorded internal maxima are
also checked against their limits; saved samples do not reconstruct every
unsaved substep. Live/snapshot sources and all **21 manifested files** were
rehashed during review, with no mismatch. The independent audit was rerun
read-only and again passed all 718 checks.

The figure was visually inspected and copied unchanged into this document.
The immutable automatic verification file predates this inspection and keeps
its false visual-review flag; no scientific output or receipt was rewritten.

## Interpretation and next decision

The loss of N dominance under two-sided N-dominant signaling context survives
this bounded timestep and boundary-policy check. It cannot be explained simply
by the original timestep or choosing clipping rather than the tested reflection
rule. This establishes conditional numerical support for the enclosure effect,
not proof of asymptotic convergence, a calibrated switching rate, biological
commitment, proportion homeostasis or generality beyond the ring.

Close this matrix. The next mechanism experiment should start from the same
prepared states and distinguish **deterministic destabilization from
noise-assisted escape**, with ongoing noise versus withdrawal and matched
ligand-input controls. Full endogenous ligand remains the reference. This
assessment launches no new simulation. Higher-degree graphs, fresh noise
families and division follow a mechanistic interpretation rather than another
automatic numerical sweep.

**Subsequent action, 12 November:** the user authorized the next test. The
[noise-withdrawal and reciprocal host-input study](noise_enclosure_mechanism.md)
has now completed separately. Its [qualified result](noise_enclosure_mechanism_assessment.md)
supports dependence on ongoing system noise and transfers the response through
host-input replay. This does not expand the numerical matrix above.

## Saved evidence

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noise-enclosure-numerics-v1`.

- Result SHA-256: `238f7e7dace47ef7d1e73bfec6d18eac229fd2b5f0e31ce4f0ecac63f8346b4d`.
- Independent audit SHA-256: `d64f7553f92acd611f2ef2fc3f1ec902ed981e5c1899b03fae828b21223ecde3`.
- Sources: `benchmarks/stage_response/noise_enclosure_numerics*.py`.
- Tests: `tests/test_noise_enclosure_numerics.py`, with the historical noise
  formation and enclosure test suites in the 20-test preflight.
