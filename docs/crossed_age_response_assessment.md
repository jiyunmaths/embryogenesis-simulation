# Late chemical states retain distinct short-window responses in early environments

**Accepted within the frozen-assay scope.** Twenty targeted software tests pass. Seventy-two new cross-age trajectories and 72 reused same-age frozen trajectories pass DOP853/Radau checks and a separate BDF audit. All 216 registered waveform classifications agree; a below-threshold contrast is a valid outcome. The replication unit is three existing histories, not the nested trajectories or classifications.

## Decision answered

The late developmental environment is **not required for a detectable short-window distinction between the selected late chemical states in this intervention**. Placing those states in the early frozen environment preserves resolved response differences in every tested history, recipient position and pulse direction. Conversely, placing the selected near-uniform early states in the late environment does not generate a resolved short-window distinction.

| Donor-state age | Environment age | Early state-effect RMS range | Resolved contrasts |
| --- | --- | ---: | ---: |
| 18 | 18 | 0.000738–0.011190 | 2/12 |
| 78 | 18 | 0.507454–0.563246 | 12/12 |
| 18 | 78 | 0.000136–0.005735 | 0/12 |
| 78 | 78 | 0.449807–0.554517 | 12/12 |

The ranges cover three histories, two selected recipient positions and both pulse signs over elapsed 0–6. These are dimensionless dose-normalized waveform distances, not percentages or population estimates. The only early/early exception is history 1102's high recipient, for both signs. The two donor states are defined by t78 cell ranks; no types or later outcomes were used to reselect cells.

![Crossed state-age and environment-age responses.](../archive/study-reviews/2026-10-23-crossed-age-response/crossed-age-responses.png)

## Environment still changes the response

The result does not make the environment irrelevant. Changing environment age while holding the late donor-state pair fixed changes the signed state-contrast waveform by RMS 0.049–0.451 over the first six units. The age interaction also resolves in all 12 comparisons, with RMS 0.048–0.451. These are contrasts of waveforms, not differences or ratios of scalar RMS magnitudes. They cannot be read as percentages of causal mediation.

An older environment is neither required for the tested late-state response distinction nor sufficient to make the selected early states distinct in this frozen assay. It nevertheless changes how the late states respond. This localizes the presence of the short-window distinction to the supplied late chemical states under both tested environments, while retaining context modulation. It does not isolate geometry from neighbor chemistry or establish their roles during the original development.

## Longer windows and moving geometry

Over elapsed 0–24, early states in the early environment resolve in all 12 comparisons, with RMS 0.079–91.344; early states in the late environment remain unresolved (0.000068–0.003778). Late states resolve in both environments. Large normalized differences can arise during a challenge from tiny starting differences and small doses; they do not demonstrate identities already established at its start.

The same-age controls reuse **frozen** trajectories from the accepted timing experiment. Their concentrations and effect sizes differ from that experiment's moving trajectories, especially in the long early-age window. They must not be reported as new moving-geometry results. The short-window same-age classifications agree with the moving assays, but that agreement does not qualify the two new cross-age interventions under motion.

## Numerical review and efficiency

The production screen took 82.18 seconds; the independent BDF audit took 25.80 seconds. The study output occupies approximately 12.34 MB (decimal), with no new phase-field checkpoint copies or GPU runs. Reusing accepted same-age controls halved the number of newly computed primary trajectories. These costs describe this small frozen-chemistry screen, not a speedup for an equivalent 3D simulation.

The independent audit reconstructs source ages, lineage/cell correspondence, target-only state copies, external transfer and pulse amounts, conservative volume-weighted transport, reused arrays, and all nine contrasts per history/position/sign/window. It verifies source/output hashes and independently integrates all 144 trajectories. Maximum BDF chemical log discrepancy is 2.14e-9; maximum normalized response discrepancy is 1.124e-7, below the unchanged 1e-5 limit. Maximum DOP853/Radau normalized response discrepancy is 1.024e-7.

[Machine-readable acceptance](crossed_age_response_assessment.json) and [full audit](../archive/study-reviews/2026-10-23-crossed-age-response/review.json) preserve the evidence. The design's age contrasts comprise two state-age contrasts, two environment-age contrasts and one interaction, in addition to four state-separation contrasts (nine total).

## Limits and next decision

This is an immediate challenge of externally copied concentrations, with fixed geometry and evolving finite neighbors. Nonlinear kinetics already predicts state-dependent responses. The result therefore supports a chemical-state contribution with environmental modulation; it does not establish durable memory, commitment, biological function, polarity necessity or irreversible identity. The original three histories and retrospectively selected cells remain the only cohort.

**Do not expand the onset-time grid on the basis of this result.** If the manuscript needs the cross-age causal statement under motion, the next focused test is a small predeclared moving confirmation of the two crossed-age preparations, preferentially the high-recipient position where environment modulation is largest. Keep the tested histories and scope explicit. If the frozen result is reported as a bounded mechanistic screen, prioritize an independent-history confirmation of the established developmental claims instead. No moving job or parameter sweep is automatically launched here.
