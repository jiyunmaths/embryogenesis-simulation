# Sampling robustness of the identity-observation target

**Decision, 11 November 2026:** the pooled NANOG-up/GATA6-down marker bias
survives removal of any one embryo. However, the weakest litter's NANOG direction
does not. Keep this as an exploratory experimental target with limited
across-litter evidence, not a qualified observation-error model or a circuit
comparison pass. Close this sampling analysis; further reuse of these four
litters does not supply the missing measurement inputs.

## Fixed question and method

The [protocol](identity_sampling_protocol.json) was saved before calculating
deletion or randomization results. The parent marker response was already known;
this is exploratory follow-up, not independent experimental validation. Only
the parent analysis's hashed early calibration export was opened: 26 endpoint
embryos nested in four litters, 941 ICM rows including one identical duplicate.
Late Saiz and reserved reporter outcomes remain closed.

The target remains the same two-component ordinal response: superiority of
treated NANOG and inferiority of treated GATA6 relative to control, half credit
for ties, with equal embryo-pair weights inside each litter and equal weights
across litters. We do not create a favorable composite score or change the
observation target.

Three diagnostics were fixed:

1. Delete each embryo once and recompute the affected litter and equal-litter
   mean. Retain unavailable cases if an arm becomes empty.
2. Enumerate all embryo treatment-label assignments within each litter while
   preserving the observed arm sizes. There are 20, 20, 70 and 20 possibilities,
   giving **560,000 global assignments per representation**. Cells, cell pairs
   and the two markers are never separately permuted.
3. Reverse the centered response of each entire litter, keeping its markers
   together. Four litters give **16 sign assignments**, not 256 assignments
   obtained by falsely treating eight marker responses as independent.

The runner uses exact rational weights and inclusive integer tail counts, with
a meet-in-the-middle calculation of the global tails. It retains all local
assignment values and deletion outcomes for independent reconstruction. Primary,
raw-marker and duplicate-removal variants are reported separately.

## Result: pooled direction survives, one local direction is fragile

| Corrected-marker component | Original equal-litter value | Range after deleting one embryo | Overall direction lost? |
| --- | ---: | ---: | --- |
| NANOG higher under treatment | 0.676688 | 0.652968–0.705988 | No, 0/26 deletions |
| GATA6 lower under treatment | 0.730434 | 0.705486–0.747917 | No, 0/26 deletions |

Every deletion is evaluable. The pooled direction persists in all 26 cases for
both markers and all four registered representations.

There is a real qualification to the earlier statement that all four litters
have the proposed direction. Removing the treated embryo `032514_R4_P1` changes
that litter's **corrected NANOG** superiority from **0.554378 to 0.478039**.
That local direction therefore depends on this embryo. Corrected GATA6 retains
the proposed direction for every deletion. On raw intensity, the same embryo's
removal instead changes the weakest litter's GATA6 value to **0.497575**; raw
NANOG stays positive throughout. Exact duplicate removal preserves these
conclusions. Raw/corrected agreement in the original direction did not imply
identical sampling robustness.

## Conditional randomization diagnostics

| Marker representation | NANOG one-sided embryo-label tail | GATA6 one-sided embryo-label tail |
| --- | ---: | ---: |
| Corrected, published rows | 466/560000 = 0.00083214 | 125/560000 = 0.00022321 |
| Raw, published rows | 1/560000 = 0.00000179 | 1489/560000 = 0.00265893 |
| Corrected, duplicate removed | 463/560000 = 0.00082679 | 125/560000 = 0.00022321 |
| Raw, duplicate removed | 1/560000 = 0.00000179 | 1476/560000 = 0.00263571 |

These are exact inclusive tails **conditional on exchangeability of embryo
treatment labels within litter under the no-effect hypothesis**. Random
allocation is not verified by the prepared export, so they are not automatically
causal randomization p-values. This was an adaptively reused cohort and target;
small tails do not turn it into a prospective validation result. No significance
threshold was used to promote or rescue an assay.

At the four-litter level, each component and representation has a **one-sided
sign-reversal tail of 1/16 = 0.0625**, and a two-sided tail of **2/16 = 0.125**.
This calculation additionally assumes a symmetric null for centered litter
effects. It is not a confidence interval. The embryo-label and litter-level
diagnostics have different reference distributions and address different
questions: a within-preparation treatment association versus consistency across
only four experimental litters. Neither supplies additional independent litters
or establishes reproducibility in a fresh cohort.

## Consequence for the circuit comparison

The defensible conclusion is a pooled experimental marker bias with one
locally fragile direction. It is not an estimate of imaging noise, an absolute
activity calibration, an initialization map or an identity transition rate.
Do not use the small embryo-label tails to infer any of those quantities.

The current-versus-De-Mot full-ligand comparison remains blocked on a justified
readout/error law, starting ensemble, physical clock and drug-to-signaling
intervention. Existing source audits already checked the lack of directly
transferable calibration; repeating that search or refining these same
four-litter statistics is not the next scientific experiment. Obtain new
preparation-linked calibration/annotations, or explicitly register a separate
assumption-based theoretical question. Do not present the latter as a matched
experimental comparison. Growing graphs and division remain deferred.

## Verification and storage

Thirteen new manufactured tests and the 24 parent-observation tests pass:
**37 tests** in total. They check rational tails against full enumeration,
tie handling, equal embryo/litter weights, missing-arm retention, budget
guards and the four-litter replication limit.

The registered calculation takes about **0.13 seconds**. An independent
saved-data reader passes **2,863 checks**, using direct cell-pair counts and
exhaustively enumerating all 560,000 global assignments rather than using the
runner's meet-in-the-middle algorithm. It separately reconstructs every
deletion, sign-reversal tail and source hash. Its first invocation failed on
the archive's numbered filenames; the reader was corrected before a successful
audit. The scientific calculation and saved results were unchanged.

There are zero integrations, parameter fits, new simulated histories or GPU
jobs. Parent evidence and all earlier scientific acceptance decisions remain
unchanged. Sources, results and the independent auditor are saved under:

`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-sampling-v1/`.

Result SHA-256:
`d524e33e883c46871f39d7b3ad02999d9995b527fc16cc8a16dd1b45d5373473`.

[Runner](../benchmarks/stage_response/identity_sampling.py),
[manufactured tests](../tests/test_identity_sampling.py),
[parent observation model](identity_observation.md).
