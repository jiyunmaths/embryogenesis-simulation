# Single-condition refinement qualifies the formation matrix

11 November 2026. Protocol: `formation-refinement-v1`.

**The composed random-heterogeneity formation matrix now passes all numerical
gates.** Refining one shared-pool condition resolves the transient cross-method
discrepancy without changing any formation classification, descriptive profile
count, formation frequency or paired transport summary. The original failed
matrix remains unchanged and remains unqualified in its own receipts.

## Bounded correction

Only shared transport, sigma=2.5%, seed 11005 is reintegrated: BDF and Radau,
each with its own cue (0–10) and post-cue (10–100) segments. Both use rtol=1e-13
and atol=1e-16. Every physical input, saved random gain, kinetic coefficient,
maximum step and observation spacing (0.25), time window and acceptance limit
is unchanged. Neither original method is taken as exact truth.

Four new segment integrations, or two full trajectories, complete in 42.76
seconds with two single-thread workers. The other 580 segments / 290
trajectories are reused through hash-verified references. All 584 segments /
292 trajectories are evaluated; this is not 584 new runs. The base protocol
continues to describe original settings, and explicit per-segment
`solver_overrides` identify the four higher-accuracy segments.

See the [fixed numerical method](formation_refinement.md) and
[protocol](formation_refinement_protocol.json).

## Convergence and acceptance

| Comparison | Maximum bound-normalized path difference |
|---|---:|
| Original BDF versus original Radau, affected condition | 7.65923e-7 |
| Refined BDF versus refined Radau, affected condition | **2.63043e-8** |
| Original BDF versus refined BDF | 7.39663e-7 |
| Original Radau versus refined Radau | 4.39712e-11 |

The unchanged cross-method limit is 1e-7. The affected pair's discrepancy is
about 29 times smaller after refinement. The much larger original-to-refined
BDF change localizes the original mismatch primarily to BDF transient accuracy;
this is convergence evidence, not an exact analytic reference. Both methods'
original-to-refined peak changes occur at time 39.25 in cell-5 G. Late changes
are 6.76e-10 for BDF and 1.97e-13 for Radau.

All **92 targeted tests**, **4,388 recomputed numerical gates** and **24,417
independent saved-array checks** pass. The independent reader imports no assay
analysis functions and performs no new integrations. It reconstructs all gates,
readouts, population summaries and convergence diagnostics, checks the exact
four tolerance overrides and verifies every reused NPZ/JSON link and preserved
parent artifact.

The maximum cross-method path difference over the entire composed matrix is
3.60e-8, now in a different already-accepted condition. Maximum positive-log
difference is 3.98e-7 (limit 1e-5), internal ligand-budget residual is 7.75e-15,
and common uniform transport-reference difference is 9.85e-12. No threshold,
log-eligibility floor, cue, seed or horizon was adjusted to obtain acceptance.

![Original and refined trajectory discrepancy](images/formation-refinement.png)

## Qualified outcome-level findings

Every original formation classification and final/late descriptive activity-band
readout is unchanged. All population and paired transport summaries are exactly
the same as before refinement. Formation is sustained opposing G/N contrast
throughout 80–100 after the random reception cue ends at 10.

| Nominal Gaussian amplitude | Local ring formed | Shared pool formed |
|---|---:|---:|
| 1% | 0/12 | 1/12 |
| 2% | 0/12 | 10/12 |
| 2.5% | 1/12 | 12/12 |
| 3% | 2/12 | 12/12 |
| 5% | 10/12 | 12/12 |
| 10% | 12/12 | 12/12 |

Zero-cue controls remain uniform. At 3%, the shared endpoints average 18.75%
N-dominant and 81.25% coactive cells, with no G-dominant cells. Composition
varies with amplitude; this is not a regulated 18.75% set point or an assigned
50:50 fate split. Wilson intervals, every seed/cell value and the stronger-cue
G-dominant minority remain available in the composed results and CSV exports.

![Qualified formation frequencies and descriptive composition](images/qualified-formation-summary.png)

The scope remains one fixed 16-cell preparation and twelve prospective random
perturbation draws. Cells, amplitudes, transports and numerical methods are
nested or paired; they are not new independent embryos or developmental
histories. Input amplitudes and activity bands lack a biological observation
map. Numerical acceptance does not establish biological lineages, proportion
regulation, linear instability, asymptotic attractors or 3D development.

## Decision

Close the numerical correction here. The next scientific question is whether
formation and the selected population mixture persist across cell numbers,
with fixed kinetics and a declared noise law. That would test scale dependence;
proportion regulation would additionally require a separate composition-
perturbation/recovery experiment. Do not return to the imposed-split maintenance
chain or retune kinetics to force a desired profile proportion. No further
scientific integrations were launched in this correction.

[Original failed matrix assessment](random_formation_assessment.md) is preserved
as historical evidence. The accepted composed artifacts are at:

`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/formation-refinement-v1/`.
