# Contact weights explain the endpoint organization effect

**The positive feedback-by-division interaction is dominated by changes in
normalized contact conductances in both tested histories.** Changes in family
chemical values contribute a small opposing term to that interaction. Most
of the weight contribution lies on modeled connections present in both ON
and OFF graphs. This is an accepted endpoint arithmetic explanation; it does
not establish physical sorting or a dynamical causal mechanism.

[Analysis protocol and equations](contact_organization_decomposition.md) ·
[Accepted result](../archive/study-reviews/2026-11-06-contact-organization/assessment.json) ·
[Full calculations](../archive/study-reviews/2026-11-06-contact-organization/report.json) ·
[Independent audit](../archive/study-reviews/2026-11-06-contact-organization/audit.json).

## What was held fixed and exchanged

Use the accepted t=24 endpoints in histories 1202 and 1203, both timesteps
and all four feedback-by-division arms. For each division condition, calculate
Moran's I with ON or OFF contact weights crossed with ON or OFF family N
concentrations. Retain the same 32 maternal families, volume-weighted family
concentrations and original sister-family exclusions used in the parent test.
Average the two substitution orders to split the total change exactly between
the weight and chemical-value factors. Then subtract the no-division split
from the division-wave split to recover the registered interaction.

These synthetic combinations are metric calculations, not new trajectories.
Every cell stays at its recorded endpoint; chemistry is not reintegrated on
the exchanged graph. The chemical-values factor includes changes in daughter
volume weighting. The contact factor includes the constitutive conductance
law, contact support and normalization.

## Main result

| Contribution to feedback-by-division interaction | History 1202 | History 1203 |
| --- | ---: | ---: |
| Total, refined timestep | +0.07934040 | +0.06005250 |
| Contact weights | **+0.07954504** | **+0.06041806** |
| Family chemical values | -0.00020464 | -0.00036557 |
| Contact weights, fine timestep | +0.07942346 | +0.06019103 |
| Family chemical values, fine timestep | -0.00020601 | -0.00036552 |

The weight and chemical-value terms sum to the total at each clock. The
refined weight terms are 100.26% and 100.61% of the corresponding net effects;
small negative chemical-value terms offset the excess. Those are signed
arithmetic fractions, not probabilities or estimates of causal mediation.

The weight interaction exceeds the declared 0.01 reporting floor at both
clocks in both histories. The chemical-value interactions remain below that
floor and are descriptive. Thus the increase in this association metric is
not primarily explained by larger differences in family chemical values.

Moran's I normalizes by total weight, so uniformly strengthening all contacts
cannot change it. This result concerns the distribution of relative connection
strengths across chemically similar and contrasting families. It cannot be
explained by a change in total conductance alone.

## Shared contacts dominate the arithmetic partition

Normalize each graph by its total conductance and partition the exact weight
contribution into connections present in both endpoints, only ON, or only OFF.

| Weight-interaction partition, refined timestep | History 1202 | History 1203 |
| --- | ---: | ---: |
| Shared modeled connections | **+0.08253644** | **+0.05930683** |
| ON-only connections | -0.00247811 | +0.00167006 |
| OFF-only connections | -0.00051329 | -0.00055884 |
| Sum: contact-weight interaction | +0.07954504 | +0.06041806 |

Only the shared-connection interaction clears the 0.01 floor in either history.
Gained/lost contributions are small at both clocks. Shared connections comprise
94.7–96.9% of the union of modeled eligible family edges across the four
ON/OFF comparisons; their counts agree exactly between timesteps.

| Endpoint family-edge support | Shared | ON only | OFF only |
| --- | ---: | ---: | ---: |
| 1202, no division | 102 | 5 | 0 |
| 1202, division wave | 162 | 0 | 9 |
| 1203, no division | 94 | 0 | 3 |
| 1203, division wave | 167 | 5 | 4 |

The shared-edge term also includes renormalization caused by support changes
elsewhere. This partition therefore does not isolate a causal intervention
on shared-edge strengths or show that topology has no influence. Edges are
defined by the stored conductance and source cutoff; changing a modeled edge
does not by itself demonstrate a physical neighbor exchange. Family aggregation
also hides some individual-cell contact changes.

![Endpoint organization decomposition](../archive/study-reviews/2026-11-06-contact-organization/decomposition.png)

[PDF figure](../archive/study-reviews/2026-11-06-contact-organization/decomposition.pdf).
Bars use the refined timestep; circles show both clocks. Counts are undirected
family edges after the same original sister exclusions.

## Validation and scope

Eleven synthetic tests pass, including explicit double sums, exact partitions,
uniform-scaling invariance, family permutation and ON/OFF reversal. All 174
pinned inputs are unchanged. The independent implementation imports no project
helpers: it rebuilds the family sums from the raw endpoints and reconstructs
all 16 endpoints and 128 accepted-reference pairings. Its 950 checked scalar
outputs agree within 1.42e-14, below the 1e-12 reconstruction limit.

| Weight-interaction numerical bound | History 1202 | History 1203 |
| --- | ---: | ---: |
| Conservative timestep uncertainty | 0.00013673 | 0.00026400 |
| Conservative solver uncertainty | 6.00458e-9 | 5.90634e-10 |
| Reporting threshold | 0.01 | 0.01 |

Both clocks retain a resolved positive weight interaction after the declared
five-times-uncertainty screen. This analysis adds no forward simulation or
new developmental history; families, branches, clocks and solver variants
remain nested within two existing histories. Parent individual-cell trajectory
failures remain failed. The result identifies neither the separate tension
and adhesion contributions nor polarity necessity: polarity tension contrast
was zero. Biological identity, physical sorting, a new axis and causal mediation
during development remain unestablished.

Close this endpoint decomposition. The next identity-focused question is how
profiles respond to a genuinely instructive signal while neighborhoods move
and cells divide, with the new assay's cell-level numerical gates checked
before interpreting individual inheritance or switching.
