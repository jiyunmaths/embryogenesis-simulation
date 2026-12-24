# Completed daughter-response experiment

The recovery finished at **22:02:31 America/New_York on 29 October 2026**, after
19.2 minutes. All four no-division GPU controls, their independent reference
checks, and both frozen response screens are complete. The study has bounded
numerical acceptance; its primary behavioral comparisons are negative under
the registered size criterion. The [failed original attempt](daughter_response_review.md)
remains preserved.

There are **144 frozen cases / 576 adaptive integrations**, four GPU control
paths, and sixteen independent control-reference integrations. They reuse
**one developmental history, 1101**. Families 30 and 23, daughter side zero,
were fixed before responses were examined. Cells, branches, pulses, clocks and
solver variants are nested observations, not additional histories.

## Primary response result

Each recipient receives native intracellular N/G, a native-copy sham, or the
contrasting cell's N/G concentrations. The recipient's geometry, neighbors,
ligand and capacities initially match within each context. Chemistry subsequently
evolves throughout the finite network; geometry is frozen for twelve assay units.
The perturbation adds or removes 20% of the recipient's native ligand amount.

The primary response is the first-unit mean change in log(N/G) relative to the
same intracellular state's own unpulsed trajectory. This removes the relaxation
caused by state transfer from the measured pulse effect.

| Comparison | Absolute effects, refined source clock | Passing comparisons |
| --- | ---: | ---: |
| Crossed minus native intracellular state, daughters | 0.00168–0.00229 | 0/8 |
| Crossed minus native intracellular state, undivided mothers | 0.00405–0.00641 | 0/8 |
| Native daughter minus native undivided-mother response | 0.00332–0.00658 | 0/8 |

Every comparison has the same sign at both source clocks, and discrepancies
between numerical repeats are much smaller than the effects. Nonetheless,
all effects fall below the unchanged **0.01** minimum. These are small,
reproducible response differences, not numerical noise, but none qualifies as
a resolved behavioral distinction under this protocol. A failed size criterion
does not establish equivalence of the states. No threshold, dose or observation
window was adjusted after seeing the results.

## Retained profiles depend on developmental context

The unpulsed transfers reveal a separate, prespecified state-retention result:

- **Daughters:** both transferred profile classes persist in both reciprocal
  recipient contexts and both mechanics branches, at every saved time through
  twelve units, across all three classification thresholds.
- **Undivided mothers:** a transferred G-high state persists in the N-high
  recipient. In the reverse transfer, the N-high state relaxes below the primary
  high-N cutoff in the G-high recipient. It remains intermediate, rather than
  returning to the native G-high state.

For that reverse transfer, refined endpoints are:

| Recipient context | Feedback off: final N | Combined feedback: final N |
| --- | ---: | ---: |
| Daughter, initially G-high | 8.229 | 8.342 |
| Undivided mother, initially G-high | 6.777 | 6.991 |

The primary high-N cutoff is about 7.30, together with the required low-G
condition. The feedback-off mother is intermediate at all three thresholds.
The combined-feedback mother is intermediate at the primary and higher high-N
cutoffs, but remains N-high at the lower 0.75 cutoff. Both source clocks and
all solver/tolerance variants agree. Intermediate states are retained explicitly;
this is not evidence of a complete switch back to G-high.

Thus initial intracellular state contributes to persistent expression differences,
while their magnitude and classification depend on the surrounding developmental
context. This does **not** isolate division as the cause: the 16-cell mother and
32-cell daughter tissues differ in geometry, transport, neighboring chemistry,
and ligand conditions. Their pulse rule is the same fractional rule, but absolute
doses can differ. Nor does persistence establish autonomous identity: extracellular
signals and neighboring cells remain active throughout the assay.

## Verification and scope

The separate [final review script](../archive/study-reviews/2026-10-29-daughter-response/review_final.py)
verified all **346 pinned inputs/sources and 465 unique file hashes**. It
recomputed interventions, sampled ligand balances, response integrals, effect
decisions, and threshold classifications for both screens without calling the
production response/evaluation helpers. It also checked complete control
observations, absence of divisions, stored physical diagnostics, and reference
solver/tolerance discrepancies from saved native arrays.

| Numerical check | Maximum observed | Limit |
| --- | ---: | ---: |
| Frozen response solver/tolerance log discrepancy | 1.10 × 10⁻⁸ | 10⁻⁵ |
| Daughter source-clock log discrepancy | 1.38 × 10⁻⁴ | 0.01 |
| Mother source-clock log discrepancy | 4.99 × 10⁻⁷ | 0.01 |
| Recomputed sampled frozen ligand-budget residual | 2.32 × 10⁻¹⁵ | 10⁻⁸ |
| Control reference Radau/BDF log discrepancy | 5.94 × 10⁻⁸ | 10⁻⁵ |
| Control reference tolerance discrepancy | 5.37 × 10⁻⁸ | 10⁻⁵ |
| Online control/reference log discrepancy | 5.26 × 10⁻⁷ | 0.001 |

Native-copy shams are exact, and endpoint classifications agree across numerical
repeats. Internal adaptive states and exact GPU restart checks are supported by
execution records; this saved-array review does not repeat integration or GPU
mechanics. Numerical acceptance does not validate the extracellular transport
interpretation or establish generality beyond the selected history and families.

## Decision

Close this bounded pulse assay with the negative primary outcome and the
context-dependent profile-retention result. These data do not justify an automatic
moving challenge, stronger pulse or extended horizon. A small, separately
specified common-ligand-input control could distinguish intracellular persistence
from the effect of changing extracellular input in the mother–daughter comparison.
Fresh-zygote regulatory development and independent histories remain necessary
before general claims about developmental identity or inheritance.

[Machine-readable review](daughter_response_final_review.json) ·
[Registered protocol](daughter_response.md) ·
[Complete production summary](daughter_response_assessment.json)
