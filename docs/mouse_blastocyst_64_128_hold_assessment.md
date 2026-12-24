# Inner-lineage coverage during the 64→128 divisions at fixed cavity volume

All four runs showed new exposure of original inner lineages during the volume hold. Both daughters kept the maternal NANOG-high or GATA6-high profile in every division where an original inner-lineage mother already had either profile. Exposure was often transient. Every original inner family still had an inside descendant at the end.

## Volume hold and comparison

Histories 1401 and 1402 each used the frozen control and live ERK models. The runs reconstructed the first saved 64-cell state at time 16.625 from their archived 32-cell checkpoints. From then through time 25.625, the hydraulic solver balanced net water influx while pressure, mechanics, cell division and signaling remained active. All four runs reached 128 cells at time 24.625 and passed the numerical and volume-hold checks. Initial cavity volumes ranged from 198.494 to 198.598 pL. The same cavity persisted throughout each hold. Total water and cavity volume each drifted by less than 8.2 × 10⁻¹² pL. The ERK arms had a few sampled surface openings with a maximum exposed area fraction below 0.00001. There were no wet-lens crossings during the hold. [Protocol](mouse_blastocyst_64_128_hold_protocol.md)

At the start of the hold, the replays reproduced the division schedule, ICM membership and cavity volume of the earlier filling runs. The inside calls differed for up to three cells per arm, and up to three marker calls differed. Each arm's exposure score uses its own 64-cell starting state. The earlier filling endpoints serve as a descriptive reference because the two trajectories entered the comparison with some differences in cell state and geometry. [Earlier filling runs](mouse_blastocyst_frozen_128_assessment.md)

## Coverage of the original inner lineages

A family comprises all descendants of one cell scored as inside at the archived 32-cell stage. A fully covered family has every living descendant inside. The exposure column counts initially fully covered families with at least one exposed descendant in a later saved frame of the hold.

| History | Arm | Newly exposed families / fully covered at hold start | Inside original descendants at endpoint | Fully covered families at endpoint |
| --- | --- | ---: | ---: | ---: |
| 1401 | Control | 7/8 | 35/36 | 8/9 |
| 1401 | ERK | 7/8 | 36/36 | 9/9 |
| 1402 | Control | 5/5 | 29/32 | 5/8 |
| 1402 | ERK | 6/6 | 31/32 | 7/8 |

The snapshots taken immediately after division and its geometric refit already showed exposure in at least one daughter from 52 previously covered mothers in the original inner lineages. In 46 of those divisions, exposure was still present at the first saved frame. The saved frames also recorded 37 transitions from inside to exposed in original-lineage cells that did not divide in that step. These observations place some exposure at the cleavage refit and show that coverage also changes during ongoing tissue rearrangement.

## Daughter profiles

An inherited profile means both daughters matched the mother's last saved NANOG-high or GATA6-high call at every saved frame from birth through time 25.625. The last column counts resolved, previously covered mothers with at least one exposed daughter in the first saved unit after division and inheritance in both daughters.

| History | Arm | NANOG-high mothers with both daughters retaining | GATA6-high mothers with both daughters retaining | Divisions with exposure and retention |
| --- | --- | ---: | ---: | ---: |
| 1401 | Control | 8/8 | 6/6 | 10 |
| 1401 | ERK | 8/8 | 6/6 | 7 |
| 1402 | Control | 6/6 | 6/6 | 9 |
| 1402 | ERK | 6/6 | 8/8 | 10 |
| **Total** | | **28/28** | **26/26** | **36** |

Across all lineages, both daughters retained the maternal call in 100/100 NANOG-high and 92/92 GATA6-high divisions. There were 64 unresolved mothers outside the inheritance denominator, including 14 in the original inner lineages.

The frozen model can expose inner descendants during late cleavage without increasing bulk cavity volume, while preserving their marker profiles under ongoing signaling. The hold leaves pressure and tissue motion active. The result therefore identifies a route to exposure at fixed volume, and the inheritance score measures persistence in this live signaling environment through the saved endpoint. [Scored results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mouse-blastocyst-64-128-hold-v1/summary.json)
