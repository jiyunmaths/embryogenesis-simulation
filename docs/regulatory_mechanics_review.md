# Review: regulatory feedback remodels contacts while profiles persist

**Accept this bounded comparison within its registered numerical limits.**
All twelve GPU trajectories, six mechanical-timestep pairs and sixty-four
independent amount-reference trajectories pass. The run finished on 29 October
2026 at 13:23 America/New_York, after 3 h 31 min. This is one reused history
(1101), physical time 258–270, with sixteen scheduled mother-cell divisions.
Chemical preparations, branches, daughters and numerical repeats do not add
independent histories.

The central result is a separation of effects: continuous regulatory feedback
changes the contact network without changing endpoint profile assignments.
Chemical differences form and survive division even without this feedback.
Feedback makes contact-weighted organization less alternating, including after
excluding sister contacts, but does not establish tissue sorting or an
additional axis over this short window.

## Evidence and numerical scope

The saved-data review verifies all 246 registered source/input pins and 463
consumed file hashes. It independently reconstructs conductances and all four
organization scores at every saved observation, reproducing the recorded
values exactly. All sixty-four independent Radau/BDF reference endpoints agree
cellwise with online profile labels at all three registered threshold pairs.
The original one-way trajectory is reproduced exactly in its required fields;
the changed diagnostic polarity is explicitly excluded by the protocol.

| Check | Maximum discrepancy | Registered limit |
| --- | ---: | ---: |
| Native-geometry amount Radau/BDF | 8.42e-7 | 1e-5 |
| Reference tolerance refinement | 7.85e-7 | 1e-5 |
| Online half-step versus reference | 9.19e-6 | 0.001 |
| Online full/half chemistry | 2.62e-5 | 0.001 |
| Reference ligand budget | 1.33e-14 | 1e-8 |
| Division amount/capacity accounting | 6.10e-16 | 1e-10 |
| Birth concentration/volume adjustment | 3.50e-9 | 1e-7 |
| Coupled mechanical-clock log concentration | 0.007180 | 0.01 |
| Coupled mechanical-clock relative transport | 0.004520 | 0.01 |
| Effective endpoint phase | 0.000731 | 0.02 |
| Relative axis ratio across clocks | 2.88e-5 | 0.01 |
| Organization scores across clocks | 0.001612 | 0.005 |

All branches reach 32 cells; no lineage is censored and no observation is
excluded for unmatched ancestry. These are acceptance at two specified clocks
and one spatial resolution, not a general convergence proof. The independently
integrated references test chemistry along recorded geometry, while paired
mechanical clocks test the complete coupling.

## Formation and retention

| Preparation | Every branch's endpoint | Maternal-profile retention |
| --- | --- | --- |
| Near-uniform, with small initial differences | 16 N-high, 16 G-high, no intermediate profiles | Initial mothers are unresolved, so this is formation, not retention |
| Patterned: 9 N-high and 7 G-high mothers | 18 N-high, 14 G-high, no intermediate profiles | 32/32 daughters retain the initial maternal profile |

These statements hold for all four branches, both clocks and threshold pairs
0.15/0.85, 0.20/0.80 and 0.25/0.75. After matching by original mother and daughter
side, **the same individual daughters receive the same endpoint labels in every
branch**, not merely the same population counts. Continuous concentrations are
not identical. Refined endpoint SD(log N) ranges from 2.917 to 2.928 for formation
and 3.161 to 3.175 for patterned starts.

Each sister pair has matching endpoint profiles. In refined runs, first and
last births occur at elapsed 1.20094 and 3.45094, leaving approximately 8.55–10.80
units of post-birth observation. Conservative partitioning copies the maternal
concentration at birth, and daughters remain embedded in the evolving signal
network. Retention therefore does not by itself establish autonomous memory,
irreversible commitment or a distinct biological function.

## Mechanics changes contacts more than overall shape

Refined endpoints are shown below. Family Moran I groups daughters by their
original mother and removes within-family edges. Positive cell-level Moran I
can arise from like-profile sister contacts even in the no-feedback control.
Negative family I here denotes an alternating weighted association around the
mean; its sign alone is not a statistical test of sorting.

| Branch | Cell I, near-uniform / patterned | Family I, near-uniform / patterned | Axis ratio, near-uniform / patterned |
| --- | ---: | ---: | ---: |
| Control | 0.159 / 0.111 | -0.178 / -0.259 | 1.36623 / 1.36623 |
| Polarity only | 0.161 / 0.114 | -0.183 / -0.263 | 1.36104 / 1.36104 |
| Regulatory tension/adhesion | 0.224 / 0.190 | -0.112 / -0.176 | 1.36669 / 1.36218 |
| Combined | 0.226 / 0.192 | -0.116 / -0.181 | 1.36150 / 1.35696 |

Regulatory material feedback raises family I by 0.066–0.083 relative to its
matched control, with or without polarity. Fixing scores to initial maternal
chemistry still gives increases of 0.048–0.082. Thus the effect is not solely a
consequence of changing chemical scores or adding sister contacts. These
endpoint effects are reproducible between clocks: their family-I discrepancies
are below 1.5e-5. This comparison is numerical repeatability, not a confidence
interval across embryos.

An explicitly exploratory endpoint contact-support check finds only small
changes. For near-uniform starts, material feedback changes one or two
cell-level edges relative to its matched control and leaves all 49 family
connections intact. For patterned starts it changes two or three cell-level
edges and removes one family connection (49 to 48), with no gained family
connection. Changed edge identities agree across clocks. These are positive
conductances under the existing contact cutoff, not calibrated membrane
contacts. The evidence supports contact reweighting and limited local remodeling;
it does not establish spatial segregation of cell types.

Polarity lowers total endpoint conductance by approximately 6.8–7.0% relative
to the corresponding branch without polarity. Material feedback changes total
conductance by about +2% from near-uniform starts and -0.8 to -0.9% from patterned
starts. Despite these differences, formation and retention outcomes are unchanged.
The polarity term lowers modeled apical tension; its sign and magnitude remain
phenomenological.

All branches become **less elongated**: initial axis ratio is 1.43124, versus
1.35696–1.36669 at the endpoint. At fixed polarity, material feedback changes
axis ratio by about +0.034% for near-uniform starts and -0.30% for patterned
starts. These small effects exceed their endpoint clock discrepancies, but
provide no evidence of a large additional tissue axis. The factorial interaction
in family I is small (about +0.00019 and -0.00083 for the two preparations), with
no categorical profile interaction. No new sorting/shape acceptance threshold
has been introduced after inspecting the results.

## Decision and next experiment

The opt-in coupling is numerically supported for this bounded division window.
It is an illustrative N-dependent material law, not a fitted Nanog/Gata6 law or
experimental validation of extracellular geometry. The current regulatory
circuit, division schedule and constant chemical drive of polarity differ from
earlier GM mature-initiation experiments; this result does not overturn their
scoped polarity-suppression findings.

Do not automatically extend the horizon or increase coupling. First verify a
checkpoint round trip containing regulatory amounts, corrections, budgets,
inherited secretion/uptake capacities and division state. Then register a
bounded post-division challenge with matched no-division and common-context
controls, asking whether daughters retain a distinct response after the
immediate concentration inheritance has been separated from their surroundings.
Fresh-zygote regulatory development and independent histories remain necessary
before developmental or population-level claims.

No new simulation was launched during this review.

[Registered design](regulatory_mechanics.md) ·
[Automated assessment](regulatory_mechanics_assessment.md) ·
[Saved-data review and hashes](regulatory_mechanics_review.json) ·
[Exploratory contact-support comparison](regulatory_mechanics_contact_review.json).
