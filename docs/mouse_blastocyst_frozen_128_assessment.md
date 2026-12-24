# Marker inheritance persists while the original inner lineages lose and regain coverage

All four frozen extensions of histories 1401 and 1402 reach 128 cells at time 24.625 and pass the registered numerical checks through time 25.625. Each branch recomputes development from its original 32-cell checkpoint using the pinned model at step 0.125. The replays preserve the saved division schedule, model ICM masks and cavity volume through time 20. Some individual marker calls and anatomical inside masks differ from the previous runs, so all late outcomes are scored along the new rerun trajectories. [Protocol](mouse_blastocyst_frozen_128_protocol.md)

## Original inner lineages

Every original inner family has at least one descendant exposed at a saved frame between 32 cells and the endpoint. The same holds when the coverage window begins at time 20. Some families regain full coverage later. Every original family has at least one inside descendant at the endpoint. The denominator for descendants grows with division.

| History and rule | Original descendants inside at time 20 | At first 128-cell frame | At endpoint | Entire original families inside at endpoint | Entire families covered at every 128-cell sample |
|---|---:|---:|---:|---:|---:|
| 1401 control | 20/22 | 28/36 | 27/36 | 4/9 | 2/9 |
| 1401 ERK | 12/22 | 31/36 | 30/36 | 4/9 | 3/9 |
| 1402 control | 16/20 | 20/32 | 24/32 | 4/8 | 1/8 |
| 1402 ERK | 18/20 | 24/32 | 22/32 | 2/8 | 2/8 |

The cavity grows from about 292 pL at time 20 to 435–448 pL at the endpoint. Every saved 128-cell frame has one dominant cavity. Small sampled exterior openings occur in every branch, with a maximum fraction of 0.00056% of the cavity surface. There are zero saved wet-lens crossings in the 128-cell window. Both 1401 arms have an earlier maximum wet-lens crossing of one.

Endpoint descendant coverage is higher with ERK in 1401 and lower in 1402. Those comparisons are at equal age and cell count, with different cavity volumes. Near 435 pL, the closest saved 1401 frames have 28 of 36 descendants inside in the control and 30 in the ERK arm, with five and four entire families covered, respectively. In 1402 the closest saved frames near 441 pL give the same 24 of 32 descendants and 4 of 8 fully covered families in the two arms. Coverage can change between sampled volumes. The endpoint differences therefore describe these trajectories.

## Maternal marker profiles

Each row counts mother–daughter pairs whose two daughters match the mother's last saved high label at the first reading after division and every subsequent saved reading through time 25.625. This encompasses at least one model time unit for every division in the 64→128 wave.

| History and rule | All NANOG-high mothers | All GATA6-high mothers | NANOG-high in original inner lineages | GATA6-high in original inner lineages |
|---|---:|---:|---:|---:|
| 1401 control | 30/30 | 20/20 | 8/8 | 6/6 |
| 1401 ERK | 33/33 | 20/20 | 9/9 | 6/6 |
| 1402 control | 22/22 | 18/18 | 6/6 | 4/4 |
| 1402 ERK | 23/23 | 21/21 | 6/6 | 5/5 |

Across all four branches, both daughters retain the maternal call for all 187 resolved mothers, including all 50 from the original inner lineages. The 69 unresolved mothers are scored separately. Of those 50 mothers, 46 are strictly inside at their last saved sample. Both daughters are strictly inside in 2 of 50 pairs at the first post-division reading and 30 of 50 at the endpoint. The first post-division reading includes movement within the step. The split transfers intracellular amounts to the daughters, and their high marker calls then persist under endogenous signaling as the cavity grows. Persistent marker profiles and persistent anatomical coverage are distinct outcomes in these simulated histories. The comparison covers two histories, one mechanical step size and one full unit after the last division.

[Results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mouse-blastocyst-fresh-erk-128-v1/summary.json) · [Registered extension](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mouse-blastocyst-fresh-erk-128-v1/registration.json)
