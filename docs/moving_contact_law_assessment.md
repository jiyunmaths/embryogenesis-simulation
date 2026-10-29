# Moving transport comparison: the onset window closes, inherited patterns survive

**In one selected mature history, membrane-limited exchange restores initiation
on frozen geometry but does not restore it during continued mechanics. Both
transport laws preserve an inherited pattern through the same moving window.**
All eight paths and four same-start timestep pairs pass the registered gates
and the separate saved-data review.

[Design](moving_contact_law.md) · [Assessment data](moving_contact_law_assessment.json) ·
[Saved-data audit](../archive/study-reviews/2026-10-27-moving-contact-law/review.json) ·
[Reporting recovery](moving_contact_law_recovery.md)

## What was compared

Use history 1103's polarity-only geometry at physical t=258, developed under the
original area/distance law. Continue to t=498 with either area/distance or
membrane-limited transport, starting from the inherited chemical pattern or
the same amount-normalized 0.1% near-uniform probe. Each of the four conditions
starts from the identical checkpoint at dt=0.001875 and 0.0009375. Eight numerical
paths constitute **one selected history**, not eight independent histories.

The fixed reference length remains 0.6292316671875782. Species coefficients,
contact mask, diffuse area estimator, polarity alignment, dilution and the
optimized mechanical step are unchanged. Polarity contrast is 0.35; direct
activity-dependent isotropic tension/adhesion contrasts are zero. Passive
mechanics and activity-dependent polarity evolution both remain active.

## Outcome: changing transport does not rescue moving initiation here

Contrast means equal-cell SD(log activator). Onset requires a full 24 consecutive
model-time units above threshold 0.1. Retention requires contrast above threshold
throughout elapsed 216–240. The same classifications hold at 0.05 and 0.2 and at
both timesteps. Values below are from the refined moving timestep; frozen
references are the already accepted same-source comparisons.

| Transport law | Frozen probe onset | Moving probe onset | Moving probe final contrast | Moving inherited final contrast |
| --- | ---: | --- | ---: | ---: |
| Area / distance | None by 240 | None by 240 | 4.530e-09 | 1.809568 |
| Membrane-limited | 137.5 | None by 240 | 5.534e-09 | 1.663900 |

The membrane probe rises slightly, from 0.000690 to a maximum 0.000866 at
elapsed 40.5, then decays. It never approaches the smallest pattern threshold.
The inherited membrane pattern initially relaxes to contrast 1.513 before
increasing to 1.664. The distance-law inherited pattern increases from 1.635
to 1.810. Every sampled inherited state remains above all three thresholds.
This is finite-window retention; ongoing geometry prevents treating the moving
endpoints as independently demonstrated stationary attractors.

## Why the frozen prediction changes during motion

The membrane graph initially supports one growing uniform-state mode, with
maximum growth 0.03909. In the near-uniform moving run, that mode is first absent
at elapsed 40.5 and remains absent through 240. This precedes the matched frozen
onset at 137.5. In the inherited-pattern membrane run, the last growing
uniform-state mode disappears at 49.5, yet the existing pattern persists.
Both times agree at the two timesteps, at the 0.75-unit observation resolution.
Distance-law graphs have no growing uniform-state mode from the start.

| Law | Chemical start | First saved time with no growing mode | Total conductance change | Final frozen-uniform growth |
| --- | --- | ---: | ---: | ---: |
| membrane | uniform probe | 40.5 | -30.78% | -0.169022 |
| membrane | inherited | 49.5 | -26.42% | -0.136223 |
| distance | uniform probe | 0.0 | -34.11% | -0.419522 |
| distance | inherited | 0.0 | -29.11% | -0.357106 |

The membrane law removes the center-distance penalty but retains contact-area
dependence. Its 30.8% conductance decline in the probe run therefore reflects
changes in the retained area surrogate/contact support. In this matched
preparation, **distance-dependent resistance is not required for moving
nonformation**. The result is consistent with contact remodeling closing the
onset window before a pattern develops.

This does not isolate passive relaxation, polarity-driven remodeling or
volume-dilution effects. The spectra are instantaneous linearizations of
chemistry on frozen graphs; they omit dilution dynamics and the full coupled
mechanical Jacobian. They support the proposed explanation but are not a
stability theorem for the moving tissue. Resetting chemistry on an inherited
mature geometry may itself induce relaxation. All geometries here originated
under the old transport law, so this is not membrane-law development from a
zygote.

![Moving versus frozen chemistry, growth rates and contact conductance](../archive/study-reviews/2026-10-27-moving-contact-law/moving-contact-law.png)

The figure uses the refined moving timestep and accepted frozen trajectories.
Solid curves in A–C are moving runs, dashed curves are frozen references;
C shows the near-uniform preparations. D distinguishes near-uniform and
inherited starts. The vertical line marks the first saved loss of growing
membrane modes. [Exportable PDF](../archive/study-reviews/2026-10-27-moving-contact-law/moving-contact-law.pdf).

## What this adds, and what it does not

The formation/maintenance distinction survives this contact-law change in the
selected moving preparation. It narrows the earlier frozen sensitivity result:
membrane transport does reopen the initial frozen instability, but that alone
does not predict formation when geometry continues changing. Both frozen and
moving evidence must be reported; neither supersedes the other.

There is no new large-scale shape result. The inherited axis ratio 1.4128 ends
between 1.3978 and 1.3985, a decrease of approximately 1.01–1.06%, across the four
conditions. This is relaxation of existing anisotropy, not the demonstration
of an additional chemical-feedback-driven axis. Strong chemical contrast is
also not sufficient evidence for autonomous cell identity, commitment or
inheritance through later divisions.

## Numerical acceptance and provenance

The largest paired-clock discrepancies are:

| Measurement | Maximum | Registered limit |
| --- | ---: | ---: |
| Chemical log concentration | 1.069e-06 | 0.01 |
| Polarity | 1.428e-06 | 0.01 |
| Relative volume | 4.784e-09 | 0.005 |
| Relative transport | 5.790e-07 | 0.01 |
| Final effective phase | 5.277e-07 | 0.02 |

No unmatched observations, clipping, lineage changes or boundary failures are
reported. Maximum volume error is 1.0523%, below 5%; dilution-amount error is
4.441e-16, below 2e-14. All 8 actual-start CPU/GPU
prefixes and all 8 midrun exact-replay checks pass as recorded.

The separate audit imports no simulation code. It checks input/source/output
hashes, exact preparation/carry ancestry, law-specific checkpoint tags and
clock metadata; reconstructs all trajectory spectra, conservation and
classifications; recalculates all four timestep pairs; and rebuilds geometry
and transport directly from the 24 prepared/restart/final phase-field checkpoints.
Maximum independent checkpoint transport discrepancy is
6.671e-07, below the existing 1e-5 CPU/GPU gate.
Trajectory spectral error is 4.663e-14; conservative
residual is 7.772e-16. These are implementation
checks, not validation of the physical contact-area approximation.

Full mechanics and exact-replay trajectories were not independently rerun in
this saved-data audit. Their recorded checks are distinguished from independent
geometry, spectral and outcome reconstruction. Frozen reference arrays are
reused only after checking their accepted result/array hashes. The audit's
initial summary-index lookup was corrected without changing data or limits;
[original audit and correction note](../archive/study-reviews/2026-10-27-moving-contact-law/review-index-fix.md) are retained.

The original coordinator's pre-step reporting failure remains preserved. The
separately registered recovery changed only an audit accumulator, reused the
eight qualified preparations, and finished at **2026-10-27 03:30 EDT**.
The recovered run took **15.79 hours**; the completed
saved-data audit took 113.7s. No scientific default was switched.

## Next decision

This bounded transport comparison is complete. Return to the planned
**mechanics/shape tests**: qualify a cheaper mechanical surrogate, then test
whether stronger permitted couplings produce chemical clustering, neighbor
sorting or a persistent additional axis, with matched feedback-off controls
and selected 120-cubed audits. Large chemical differences and modest shape
relaxation here do not answer that question. No new simulation is launched by
this assessment; broader transport replication belongs with the later cohort.
