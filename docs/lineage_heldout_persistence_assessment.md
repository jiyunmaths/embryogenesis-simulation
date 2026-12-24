# Four-hour persistence on NG-2’s own reporter scale

In one long mouse embryo movie, **0 of 3 newly single-marker branches at hour 16** held the same NANOG/GATA6 profile at all four subsequent hourly readings. At the later, exploratory landmark, **0 of 1 branch at hour 20** met that persistence rule. The hour-20 cell belonged to a lineage already observed at hour 16. Both windows had complete follow-up. [Registered design](lineage_heldout_persistence_protocol.md) · [Scored lineages and references](../archive/study-reviews/2026-11-24-lineage-heldout-persistence/result.json)

## What happened in the individual lineages?

At each landmark a joint call required one scaled reporter to be at least 0.6 and the other at most 0.4, using the average of the three most recent hourly readings. Persistence required the same call at all four *subsequent* readings. Eight 32-cell-stage founders had descendants exclusively in the final inner cell mass. Two founder units already had a single-marker profile at entry and were ineligible for a new call. None of the eight began with both markers in the high range. Thus the cohort provides evidence about reporter continuity in previously non-single-marker cells. It provides no measured transition rate from a confirmed double-positive starting population.

| Landmark | Cell at landmark | Joint profile | First contrary reading | What followed |
|---|---|---|---|---|
| Hour 16 | 160_025 | GATA6-high, NANOG-low | Hour 19, intermediate | Both low by hour 20. Terminal label EPI-1. |
| Hour 16 | 160_021 | GATA6-high, NANOG-low | Hour 17, intermediate | NANOG-high, GATA6-low by hour 20. Terminal label EPI-1. The individual hour-16 reading was intermediate despite the three-reading mean. |
| Hour 16 | 160_004 | NANOG-high, GATA6-low | Hour 17, both low in both daughters | Both daughters returned to NANOG-high, GATA6-low by hour 20. Both had terminal EPI-2 labels. |
| Hour 20 | 176_046, a daughter in the preceding lineage | NANOG-high, GATA6-low | Hour 21, both high | NANOG-high, GATA6-low again at hours 22, 23 and 24. Terminal label EPI-2. |

The three hour-16 branches came from two founders and represented 2.0 founder units. The hour-20 cell represented 0.5 founder unit. Requiring the actual landmark reading to agree with its three-reading mean reduced the hour-16 count from three to two, with both still interrupted. A brief departure from a threshold-defined profile can occur in a lineage that later returns to it.

## How well did the references identify labelled cells?

For each founder we set the two reporter scales using terminal EPI and PE cells **from other 32-cell-stage lineages in NG-2**. We excluded the scored founder and every terminal descendant of that founder from calibration. Each calibration set contained 10–12 EPI cells from 6–7 other founders and 4–6 PE cells from 4–5 other founders. The latest scored time was hour 24. Even the earliest frame used by the two-hour calibration sensitivity fell after hour 24. This is a retrospective same-embryo measurement.

| Reference readings | EPI nuclei called NANOG-high/GATA6-low | PE nuclei called GATA6-high/NANOG-low | Four-hour persistence at hours 16 / 20 |
|---|---:|---:|---|
| Terminal frame | 7/12 | 6/6 | 0/3 and 0/1 |
| Final two hours | 9/12 | 5/6 | 0/2 and 0/1 |

Both reference choices missed the registered 80% EPI agreement threshold. In the primary analysis the five missed EPI labels comprised four intermediate calls and one both-high call. The authors’ terminal labels were themselves informed by the reporters. Together these limits explain why an interrupted call establishes a change in the recorded profile and leaves the underlying commitment question open. The three other development movies lacked complete labelled reference populations. [Preceding multi-embryo calibration check](joint_marker_followup_assessment.md)

The independent implementation walked the native graph backward from each endpoint, recalculated the cutoffs and scored raw readings directly. It verified 24 reference folds, 38 terminal calls and 60 descendant-window records across the two calibrations. All 13 focused software tests passed. [Independent audit](../archive/study-reviews/2026-11-24-lineage-heldout-persistence/audit.json)
