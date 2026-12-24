# Identity observation milestone: measured response, comparison still conditional

**Decision, 11 November 2026:** retain the two-marker ordinal treatment response
as a defensible descriptive experimental observable. Do not yet launch or score
the current-versus-De-Mot circuit comparison. The observable's computation is
qualified; its link to model initial states, experimental time, inhibition and
measurement uncertainty is not. No growing graph or division study follows
from this result.

## Measurement result

The registered analysis uses the already prepared early Saiz calibration data:
26 endpoint embryos, 941 ICM rows and four experimental litters. Cells and
embryo pairs are nested observations, not additional independent litters.
Starting samples and closed late/reporter outcomes are not scored.

| Experimental litter | P(treated NANOG > control), half ties | P(treated GATA6 < control), half ties |
| --- | ---: | ---: |
| 032514_R4 | 0.554378 | 0.714030 |
| 041114_R5 | 0.757608 | 0.926600 |
| 051514_R3 | 0.657951 | 0.638016 |
| 072814_R3P | 0.736814 | 0.643092 |
| Equal-litter mean | **0.676688** | **0.730434** |

Within each litter, treated/control embryo pairs receive equal weight and cells
within each embryo receive equal weight. Values above 0.5 indicate the proposed
NANOG-up/GATA6-down marker bias. All eight litter/marker directions agree with
that bias. These probabilities do not mean that 67.7% or 73.0% of cells changed
identity, and they are not EPI fractions or same-cell longitudinal responses.

Directions survive both registered sensitivities:

| Readout/sensitivity | Equal-litter NANOG probability | Equal-litter GATA6 probability |
| --- | ---: | ---: |
| Corrected-log marker, published rows | 0.676688 | 0.730434 |
| Raw mean intensity, published rows | 0.795360 | 0.668208 |
| Corrected-log marker, exact duplicate removed | 0.676810 | 0.730470 |
| Raw mean intensity, exact duplicate removed | 0.795005 | 0.668338 |

Removing the one identical duplicate changes no direction. Raw/corrected
differences are appreciable: preprocessing changes the quantitative effect
size. Agreement in direction does not estimate technical error or prove a
common latent-to-fluorescence map. The smallest corrected-log half-mass margin
is 0.223129 for NANOG and 0.202184 for GATA6, in different litters. These describe
susceptibility to an adverse additive offset; they are not independently
measured bounds on such offsets.

The candidate is useful because it avoids arbitrary EPI/PRE/DP/DN cuts,
channel-unit ratios and the uncalibrated assumption that a model intermediate
state is an author-classified double-positive cell. It does not repair the old
four-class mismatch or relabel an earlier failed fit. Selection of the ICM
still uses the source membership annotation.

## What the observation model does and does not identify

A common increasing transformation within each litter/marker preserves the
ordinal probability exactly in the absence of residual offsets/error. Thus
absolute activity units are unnecessary for that conditional readout. Neither
the unknown transformation nor the initial state distribution is learned by
this invariance. In particular, the corrected intensities do not identify
initial receptor, ERK or ligand states in the published circuit.

The author preprocessing was checked at the existing pinned commit. It removes
an embryo-specific depth slope from log intensity; it does not center each
embryo. However, those corrections are estimated from biological observations,
with pooled regime/panel shrinkage. We use the published processed values
without reopening source outcomes or refitting correction. A shared
arm-independent biological measurement law remains conditional. The full
error/offset distribution, physical time conversion and effective inhibition
at PD03_1 remain unidentified.

**Consequently, neither circuit receives an empirical score here.** We have a
computed observable and an explicit partial observation model, not a completed
experimental circuit validation. Fitting noise, selecting native model starts
or declaring an arbitrary model duration equivalent to culture time would not
resolve the remaining dependencies.

## Concrete next input and bounded comparison

The next useful input is a preparation-linked measurement specification:
shared readout/error estimates or defensible uncertainty bounds; a mapped
starting ensemble; a physical time conversion; and a measured or independently
justified drug-to-signaling intervention. Some can come from published assay
calibration or matched imaging controls. Marker-class labels alone cannot
provide them, and a noise estimate from another imaging assay should not be
silently transferred to these fixed-embryo measurements.

Once supplied, the comparison is capped at sixteen integrations: two fixed
circuit packages, matched control/intervention, BDF/Radau at two tolerances.
Retain full endogenous ligand dynamics and source kinetics; no clock, cut,
noise, receptor or ligand-rate search. A concrete executable registration must
pin these inputs and numerical gates before simulation. Model differences
would concern the complete architectures, not self-activation in isolation.
If both circuits reproduce the marker direction, this observable may be too
weak to distinguish them; agreement alone does not justify growing graphs or
claims of identity.

## Verification and artifacts

Forty-nine focused tests pass, comprising 24 new manufactured observation tests
and 25 existing coexpression/four-class guard tests. The new analysis completes
in about 0.9 seconds using the standard library. An independent reader that
directly enumerates cell pairs, rather than importing the scoring routines,
passes **213 checks**. It reconstructs exact rational weights, probabilities,
half-mass intervals and omitted-litter summaries and verifies saved hashes.

There are **zero new integrations, fits, simulated histories or GPU jobs**.
All previous scientific gates and the signaling-only manuscript remain
unchanged. Late Saiz and reserved reporter outcomes remain closed.

Source-pinned data and audit:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-ordinal-observation-v1/`.
Result SHA-256:
`190b53c1f709c4c513d39ea51c67538d95169f26a0eeff106e8fe5305384f1c7`.

[Method and observation assumptions](identity_observation.md),
[pre-outcome protocol](identity_observation_protocol.json),
[runner](../benchmarks/stage_response/identity_observation.py),
[independent audit](../benchmarks/stage_response/audit_identity_observation.py).
