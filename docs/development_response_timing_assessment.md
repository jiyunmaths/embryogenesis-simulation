# Developmental age changes the short-window response distinction

**Accepted within the registered scope.** Independent saved-data/BDF audits pass for both stages, including all 144 paths, 72 timestep pairs and 48 response classifications. Unresolved effects are valid scientific outcomes, not failed checks. All 144 registered paths completed, with 72 recorded timestep comparisons and 48 response classifications. The simulation finished at 06:25 EDT on 23 October 2026, within the relaunch forecast. Recorded coordinator time totals about 32 h 36 min, excluding the downtime and the discarded partial path. The interrupted path was preserved and rerun from its original preparation; it contributes only one completed result.

## Main result

At the earlier t=18 checkpoint, the selected chemical states usually do not produce a resolved difference over the first six units after challenge. At t=78, they do so in all three histories, both recipient positions and both pulse directions. The accepted t=258 assay also resolves all these short-window comparisons.

| Challenge age | History 1101: low / high recipient | History 1102: low / high recipient | History 1103: low / high recipient |
| --- | --- | --- | --- |
| t=18 | 0.000747–0.000759 / 0.001183–0.001206 | 0.008563–0.008708 / **0.012433–0.012707** | 0.004761–0.004858 / 0.005907–0.006120 |
| t=78 | **0.528617–0.529478 / 0.457473–0.457720** | **0.523427–0.524272 / 0.455841–0.456125** | **0.552055–0.553618 / 0.450354–0.450947** |
| t=258, previously accepted | **0.528857–0.529532 / 0.496974–0.497144** | **0.525387–0.526131 / 0.495276–0.495453** | **0.544293–0.545286 / 0.489640–0.489810** |

Values are dimensionless state-effect RMS over elapsed 0–6; ranges span negative and positive pulses at the refined timestep. Bold entries exceed the registered threshold (0.01 here). Both clocks agree on every classification. There are 2/12 resolved early contrasts at t=18, 12/12 at t=78 and 12/12 at t=258. These counts describe nested contrasts, not independent replication; the cohort remains **three histories**.

At t=18 the selected native activator values are all near one (approximately 0.9991–1.0029), rather than mature high/low concentrations. Labels refer to the t=78 selection ranks: in history 1101, the future high cell actually has slightly lower activator than the future low cell at t=18. This label reversal is retained, not corrected by reselection.

The same cells and the same absolute per-history dose are used at all three ages. Within each recipient position, starting geometry, polarity and neighbor chemistry are matched between copied donor states. The source states are taken directly from development. This supports a developmental change in state-dependent chemical response behavior under the tested conditions.

![Short-window response distinctions across the sampled developmental ages.](../archive/study-reviews/2026-10-23-development-response-timing/developmental-response-timing.png)

Connecting lines only guide the eye between sampled ages; they do not establish an interpolated trajectory or monotonic change.

## Why the longer t=18 result needs a different interpretation

Over the full elapsed 0–24 window, all 12 t=18 contrasts resolve. Their effect sizes range from approximately 0.027 to 21.25. In particular, the high-recipient preparations have large later response differences. These quantities are chemical amount responses divided by a small applied dose; values above one are not probabilities or percentages and do not imply additional identities.

Development continues during the challenge: t=18 challenges cover physical t=18–42. Large integrated differences can therefore arise during the assay. They do not establish strong, stable behavioral differences at the starting instant. Nor do they by themselves establish lasting chemical memory, a switch between attractors, or a specific mechanism of amplification. Those possibilities require separate trajectory and intervention analyses.

The early exception must be retained: history 1102's high-recipient contrast already resolves over t=18–24, though only modestly above the floor. It would be incorrect to claim that all histories lack early distinctions or that differentiation begins at a common time between 18 and 78.

## Numerical evidence and scope

Recorded maximum chemical log timestep errors are 7.4445e-5 at t=18 and 1.1416e-5 at t=78. Maximum normalized waveform discrepancies are 0.007106 and 5.8527e-6 respectively, both below the unchanged 0.01 gate. The t=18 full-window waveform check is substantially closer to its limit than t=78 and should be reported rather than hidden by the agreeing classifications.

The independent review checks all pinned inputs and saved outputs, every lossless source-wrapper array, the copied chemical states and numerical corrections, unchanged physical preparation arrays, dose accounting, lineage correspondence, physical/conservation records, all 72 timestep pairs and all 48 outcome classifications. It also integrates separate BDF frozen-network references. Recorded CPU/GPU prefixes and exact replays are checked as execution evidence; this is not an independent full-mechanics rerun.



The completed independent BDF audit has maximum normalized frozen-response discrepancies 1.12377e-07 at t=18, 3.34703e-08 at t=78, below the 1e-5 limit. [Machine-readable acceptance](development_response_timing_assessment.json) records the numerical maxima and evidence hashes. Full audits: [t=18](../archive/study-reviews/2026-10-23-development-response-timing/t18/review.json), [t=78](../archive/study-reviews/2026-10-23-development-response-timing/t78/review.json).

## What this adds, and what remains open

The selected developmental states exhibit much larger short-window response distinctions at the later sampled ages. This extends the native-state endpoint result into a coarse developmental time comparison. It does not identify an exact onset, establish monotonic maturation, or demonstrate irreversible commitment.

Selection uses t=78 activity extrema; at t=18 these are cells chosen by a later outcome. This is retrospective sampling of known contrasting cells, not a prospective prediction or a survey of all cells. All three histories use the polarity branch. Chemistry and geometry both change across ages, so the temporal comparison does not isolate their separate causes or demonstrate polarity-specific necessity.

Next scientific step: narrow the temporal comparison with predeclared intermediate formation snapshots (available at t=30, 42, 54 and 66), retaining the same IDs, dose and short response window. Select a limited common set before examining new response outcomes; do not choose a different time for each history to force a shared onset. A separate crossed-age state/context experiment would then distinguish changes in native chemistry from changes in the tissue environment. No new simulation is launched by this review.
