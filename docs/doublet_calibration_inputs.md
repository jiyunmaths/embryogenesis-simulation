# Experimental target and contact preflight

This records input calibration and manufactured-fixture checks for the
[prospective mechanical/transport study](doublet_calibration.md). It does not
report the outcome of its four new moving runs.

## Experimental target

The publisher's [source data](https://www.nature.com/articles/s41586-024-07351-x#Sec10)
for Firmin et al., *Mechanics of human embryo compaction*, Nature 629, 646–651
(2024), contain 44 matched measurement sessions from 14 human embryos in
ExtendedDataFig1f/g. The 44 free-surface and 44 contact-tension session means
were independently reconstructed from their raw rows and agree within the
registered parsing tolerance. Downloaded workbooks and hashes are preserved on
data4; no spreadsheet formulas were executed.

Use the last shared session for each embryo, with equal embryo weights:

| Derived quantity | Estimate | Embryo-bootstrap 95% interval |
| --- | ---: | ---: |
| Median ratio alpha = (gamma_cc/2) / gamma_cm | 0.338878 | 0.256580–0.457921 |
| Prototype gain f = 0.75 / alpha | 2.213187 | 1.637838–2.923065 |
| Symmetric sharp-interface angle 2 acos(alpha) | 140.383 degrees | Not used as an independent validation target |

The gain **is not a measured 2.21-fold biological tension increase**. It maps an
experimental tension ratio onto the prototype's arbitrary reference coefficients
(k_cell=1.5, k_medium=2f−1.5). There is no fitted time, length or absolute energy
scale. All new paths use this one point estimate, with no outcome-dependent tuning.
The bootstrap resamples embryos, not cells/contacts; it does not account for
shared experimental batches, donor relationships or measurement-error models.

The median of the last-session mean external angles is 139.285 degrees.
Contact tensions are inferred using geometric force balance, so this is not an
independent test of angle prediction. Moreover, the free/contact-tension means
use different sets of measurements, the cells can have unequal tensions, and a
ratio of means differs from a mean of contactwise ratios. The symmetric model
is a reduced constitutive comparison, not a fit of every human contact.

First-to-last embryo-level median free-surface and contact-tension fold changes
are 2.796 and 1.490 respectively. These sessions cover different stages and
durations. They are distinct estimands from the paper's pooled early/late time
bins and should not be used to confirm or refute its reported population trend.
The source table also contains mouse summaries; they are retained separately
and are not used to fit this human target.

**Physical volume units require clarification.** ExtendedDataFig3e labels its
volume column as x10^5 micrometres cubed, but the smallest numeric entry is
1.88509. Taken literally, every listed cell would exceed the article's 49,850
micrometres-cubed size-class threshold, despite the table including both classes.
We retain the literal header and values and do not silently substitute a factor
of ten. A stage-matched physical length scale is therefore not assigned here.

Full derived records and source hashes:
[experimental target](../archive/study-runs/2026-11-08-doublet-calibration/experimental_target.json).

## Contact-estimator preflight

An exactly complementary planar interface passes the overlap normalization
check, with error 7.77e-16. That does not validate curved rims or positive gaps.
On the manufactured radius-0.2 circular contact, at spacing 0.0105 and interface
width 0.0425, the existing overlap estimate has **33.47% area error**. The
medium=0.5 rim has **0.0423% error**; the phase-dominance rim has **19.91% error**.
These are different operational interfaces at finite width.

For a positive sharp gap, all physical direct-contact reference areas are zero.
The table shows inferred area as a fraction of each estimator's own zero-gap
value, not as a fraction of the exact area:

| Gap / interface width | Shell overlap | Medium=0.5 rim | Phase-dominance rim |
| --- | ---: | ---: | ---: |
| 0.25 | 91.63% | 94.26% | 90.02% |
| 1 | 64.69% | 68.95% | 0% |
| 4 | 4.91% | 0% | 0% |

Every tested estimator fails at least one registered sharp-gap gate. A segmented
rim helps for sufficiently wide gaps but cannot resolve a sub-interface gap in
this fixture. None is promoted to a physically validated direct-contact area.
The automatic saved-field audit will measure their mesh/timestep reproducibility
and differences on relaxed doublets; numerical reproducibility cannot erase
these manufactured sharp-contact failures.

Conservative two-compartment exchange passes its unequal-volume analytic checks
for both g/P=A and g/D=A/ell. This confirms amount-conserving algebra, not a
biological permeability or the interpretation of extracellular ligand signaling.
The membrane and bulk laws have different parameter units and are reported
separately. Full ligand dynamics in developmental runs remain unchanged.

[Manufactured-fixture results](../archive/study-runs/2026-11-08-doublet-calibration/contact_preflight.json).
