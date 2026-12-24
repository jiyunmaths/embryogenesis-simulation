# Can a single first-cleavage cue change which descendants become N-high or G-high?

In each of three developmental histories, reversing a one-time transfer of N changed the marker profiles of all 32 descendants by t = 24 at every tested cue size from 0.0001 to 0.3. The 16 descendants of the daughter that received N were N-high. The 16 descendants of the daughter that donated N were G-high. The two cue directions produced identical group sizes and opposite lineage maps.

**Reference validation complete.** All 108 BDF/Radau replays passed the registered checks. The BDF lineage maps agree with the native-knot classifications at both scoring times. The largest absolute log concentration discrepancy against the supplemental native-knot replay was 1.97e-05. The independent review lists 1 supplemental comparison outside tolerance. [Independent final review](../archive/study-reviews/2026-11-26-entry-cue/final-reference-review.json)

## When the lineage map becomes visible

Here ε is the amount transferred as a fraction of the two first daughters’ mean N amount. The last cleavage occurs at approximately t = 15.35, 15.15 and 15.28 in histories 1201, 1202 and 1203. At each event the observation includes both newborn daughters immediately after their mother's amounts have been divided. Each number below counts a matched descendant once in its history.

| ε | Immediately after the last cleavage | At t = 24 |
|---:|---|---|
| 0 | All 32 intermediate in all three histories. | The N-high/G-high counts are 16/16, 15/17 and 16/16, respectively. |
| 0.000001 | All 32 intermediate on either side in all three histories. | Reversal changes 0, 1 and 1 descendants, respectively. |
| 0.0001 | All 32 intermediate on either side in all three histories. | All 32 swap N-high ↔ G-high in every history. |
| 0.001 | All 32 change their classification in every history. For either direction, eight of the receiving lineage are N-high, eight are intermediate, and all 16 of the donating lineage are G-high. | All 32 swap N-high ↔ G-high in every history. |
| 0.01, 0.03, 0.1, 0.3 | All 32 swap N-high ↔ G-high in every history. | The same complete lineage map is visible in every history. |

At the smallest cue, these are the only primary-rule changes when going from daughter 1 receiving N to daughter 0 receiving N.

| History | Descendant | Daughter 1 receives | Daughter 0 receives |
|---|---|---|---|
| 1201 | — | No change | No change |
| 1202 | `10001` | N-high | Intermediate |
| 1203 | `10100` | N-high | G-high |

Both developmental clocks give the same primary-rule classifications at every address, dose and time. One secondary classification is clock-sensitive. With the loose rule, history 1202 descendant `10001` at t = 24 in the positive 0.000001 arm is N-high on the fine clock and intermediate on the refined clock. The smallest tested dose yielding a **complete N-high/G-high reversal** is 0.01 at cleavage and 0.0001 at t = 24. The resolution of the dose ladder limits how precisely either transition can be placed.

![Individual descendant marker profiles for the zero and signed cues across the three histories](../archive/study-reviews/2026-11-26-entry-cue/lineage-maps.png)

## What the experiment establishes

The fixed equations can amplify a small, transient difference across the first two daughters into opposing profiles in their descendants. The zero-cue controls also form both groups in all three histories. The early cue can therefore select *which lineages* occupy the two profiles even where it has little effect on the population proportions. With ε = 0.0001 the final map is completely reversed despite the absence of any classified N-high or G-high cell at the end of cleavage. The timing of observation matters.

The cue is an imposed redistribution at first cleavage. Every arm within a history reuses the same asymmetric 3D contact and volume trajectory, division times and conservative daughter transfers. Each runs the N/G/ligand equations with feedback to mechanics switched off. The three histories are the units of evidence. The readout does not locate the sperm-entry site in a physical embryo. A chemical profile at t = 24 measures specified marker dominance. Its persistence after a new environment or a challenge remains a separate question.

## Numerical evidence and reproducibility

- The full native-knot calculation covers 90 history/clock/arm combinations. It follows every recorded geometry interval with fourth-order Runge–Kutta, conservatively transfers amounts at all 31 births, and checks positive amounts. The zero-cue trajectories reproduce the 161 stored online observations to a worst absolute log concentration difference of 0.00000205, against a limit of 0.001.
- A separate scorer reconstructs the markers from the saved concentrations and the lineage addresses. At both exact observations, its labels also agree with 16 previously saved BDF/Radau references covering zero cue across all histories and both solvers’ positive tiny-cue controls in history 1201. Across those references the largest log discrepancy is 0.00000234. [Saved cross-check](../archive/study-reviews/2026-11-26-entry-cue/cross-check.json)
- The newly registered 108-replay campaign runs BDF over the full ladder and Radau at zero and ±0.1. Its coordinator records completed arms and failures in [live status](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-v1/status.json) and writes the full validation decision to `result.json` in the same directory at completion. The address-level BDF/Radau gate covers both observations.
- The independent forecast scorer now serializes clock-discordant items as unresolved and excludes them from its forecast score, as specified before the run. This reporting correction leaves the marker thresholds, lineage comparisons and forecast rules unchanged.
- [Protocol](entry_cue_protocol_DRAFT.md) · [Registration and input digests](entry_cue_two_anchor_registration.json) · [Primary counts by history and clock](../archive/study-reviews/2026-11-26-entry-cue/primary-counts.csv) · [All addresses, cue directions and thresholds](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-two-anchor-check-v1/native-descendants.csv)
