# Can double-positive cells replenish either depleted state?

November 22, 2026 · Completed simulation and saved-trajectory audit

**Yes, in some simulated populations.** When ERK sensitivity varied across cells, 34 of 68 eligible starting preparations replenished whichever marker state was depleted in two separate, matched challenges. With identical kinetics, 0 of 59 passed that same two-way test after two-cell losses. The amount restored depended on which state was lost, how many cells were removed and which preparation was challenged.

## Two-cell losses

Each 16-cell preparation supplied a sham and two separate interventions. We removed two GATA6-high cells in one copy and two NANOG-high cells in the other. Immediately before depletion we tagged each surviving cell coexpressing NANOG and GATA6. A preparation replenished the missing state if at least one tagged cell reached it and none reached the opposite single-high state after 600 model time units. All sham cells retained their original marker class.

For composition, the target was the sham's NANOG-high share among single-high cells, N/(N+G). The gap is the absolute distance from that target in percentage points (pp). The fraction closed is the reduction in each preparation's own gap divided by its immediate post-depletion gap. The table reports the median of those paired fractions.

| ERK sensitivity | Two cells removed | Tagged cells replenished the depleted state, preparations | Population finished closer / initially displaced | Median gap immediately after → at follow-up | Median gap closed | Exact returns |
|---|---|---:|---:|---:|---:|---:|
| Identical | GATA6-high | 21/59 | 19/60 | 15.0 → 15.0 pp | 0% | 6/60 |
| Identical | NANOG-high | 2/71 | 2/66 | 8.3 → 8.3 pp | 0% | 0/66 |
| Variable | GATA6-high | 59/68 | 61/72 | 9.8 → 3.8 pp | 54.5% | 21/72 |
| Variable | NANOG-high | 42/68 | 54/72 | 8.3 → 3.8 pp | 54.2% | 14/72 |

The direction column requires a surviving tag and enough cells of the depleted class. The distance columns include every feasible operation that displaced a defined share. For example, six identical-kinetics preparations had only NANOG-high cells among their single-high cells. Removing two of those cells left the share at 100%, and all six stayed there. Removing two double-positive cells was a separate neutral control. The share initially stayed at its target in every such case. It stayed there through follow-up in 55/68 identical and 33/53 variable preparations.

For the paired two-way test, the three initial spreads yielded 12/23, 10/23 and 12/22 successes with variable sensitivity, and 0/20, 0/19 and 0/20 with identical kinetics. The 72 preparations came from 24 noise histories used at each of three spreads. Of those 24 histories, 21 showed a two-way response at one or more spreads in the variable arm. The registered 75% criterion for **each** depletion direction in the identical arm failed.

![Paired starting and final gaps in lineage share after each two-cell depletion](../archive/study-reviews/2026-11-22-progenitor-repair/depletion_recovery.png)

Each point compares a treated preparation with its own sham. Points below the diagonal finished closer, and points on the horizontal axis recovered the exact share. Point area represents the number of preparations with the same pair of gaps.

## Which cells contributed?

With identical kinetics, the two responses to NANOG-high depletion both began with 7 NANOG-high, 8 GATA6-high and 1 double-positive cell. Immediately after removing two NANOG-high cells, the NANOG-high share fell from 7/15 (46.7%) to 5/13 (38.5%). The one double-positive cell became NANOG-high, bringing the share to 6/14 (42.9%). No previously single-high cell changed class after either two-cell depletion in this arm.

With variable sensitivity, removing two GATA6-high cells sent 91 tagged cells into the GATA6-high class across the preparations, and none into the NANOG-high class. Removing two NANOG-high cells sent 66 tagged cells into the NANOG-high class and 10 into the opposite class. That challenge also changed the marker class of 18 previously GATA6-high cells, five of which became NANOG-high. A population could therefore move closer even when its tagged cells failed the directional criterion.

Counting double-positive and other cells as well gives a second view of recovery. We measured the four-class distance as half the sum of the absolute differences in class fractions from the sham. In the variable arm, median distance fell from 8.9 to 8.0 pp after GATA6-high depletion and from 8.0 to 7.1 pp after NANOG-high depletion. Recovery of the single-high lineage ratio can leave a deficit of double-positive cells.

## Four-cell losses

| ERK sensitivity | Four cells removed | Directional responses | Population finished closer / initially displaced | Median gap immediately after → at follow-up | Median gap closed |
|---|---|---:|---:|---:|---:|
| Identical | GATA6-high | 41/41 | 41/42 | 30.2 → 8.3 pp | 75.0% |
| Identical | NANOG-high | 24/71 | 15/66 | 25.0 → 26.7 pp | 0% |
| Variable | GATA6-high | 65/65 | 69/69 | 23.9 → 5.3 pp | 81.2% |
| Variable | NANOG-high | 52/68 | 71/72 | 20.5 → 4.4 pp | 80.4% |

Challenging the same preparation in both directions gave 24/41 two-way responses with identical kinetics and 50/65 with variable sensitivity. In the identical arm, all 176 surviving tagged cells across the feasible four-cell GATA6-high depletions became GATA6-high. The median four-class distance grew from 22.9 to 28.1 pp even as the single-high ratio recovered. With a large NANOG-high depletion, 73 previously GATA6-high cells became coactive in the identical arm.

## Scope and verification

The variable arm used 10% variation in ERK gain and 600 model units of relaxation before the challenge. Relaxation changed the starting pool from 440 coactive cells across 72 preparations to 230. The arm comparison therefore includes both different sensitivities and different pre-depletion compositions. These fixed, shared-ligand populations establish a capacity for compensation in the circuit. They contain neither division nor tissue movement, and experimental marker detection and physical time have yet to be calibrated for this assay.

The original simulation was already running when the revised scoring rule was recorded. The amendment was pinned before viewing outcome arrays or numerical summaries. The original pooled R4 was preserved and scored 31 closer out of 270 feasible preparations and operations. The amended assessment separates each intervention and reports recovery among populations whose share actually moved. [Original protocol](progenitor_repair_protocol.json) · [Scoring amendment](progenitor_repair_scoring_amendment.md)

All 1,716 tasks were accounted for. There were 1,573 saved trajectories and 143 skips prescribed by class availability. All registered numerical gates passed. Across 121 integrated solver pairs the largest normalized difference was 8.80 × 10⁻⁸ (limit 10⁻⁶), with zero endpoint class disagreements. Replaying the six heterogeneous pre-depletion solver pairs over their full relaxation windows gave a maximum difference of 5.85 × 10⁻¹⁰. All 12 replay endpoints reproduced the saved pre-depletion states exactly for the physical variables.

The independent scorer checked all 33 original input/source pins, every saved trajectory digest, retained-cell indexing, marker classes and all 21 saved observations per path in the final 100 model units. No final-window class changes occurred. Ligand budget error was at most 2.47 × 10⁻¹² and the largest normalized end rate was 1.87 × 10⁻⁹. Per-spread outcomes, additions, neutral controls and exact recovery counts are available in the [machine-readable assessment](../archive/study-reviews/2026-11-22-progenitor-repair/recovery.json). [Relaxation audit](../archive/study-reviews/2026-11-22-progenitor-repair/relaxation_audit.json) · [Simulation outputs](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-repair-v1/result.json)
