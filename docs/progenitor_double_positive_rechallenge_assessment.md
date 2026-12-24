# Can double-positive cells replenish both states after ERK inhibition?

**Sixteen of the 23 tagged cells could still replenish either missing marker state after a one-unit ERK block and subsequent settlement.** These 16 came from nine of 13 histories. All 23 stayed double-positive throughout their intact control and became GATA6-high in response to GATA6-high depletion. The seven one-way responders remained double-positive when NANOG-high cells were depleted.

Each starting state of a tag received the same three recorded conditions in separate copies. We replayed the peer-removed tissue's ligand after GATA6-high depletion, after NANOG-high depletion, or with neither depletion, preserving the complete starting intracellular state and native ERK gain. The ligand waveforms had previously elicited both responses in all 23 original tags. Replenishment here means the tagged cell acquired the corresponding marker state. The assay measures its response to a signal while that signal continues. [Registered protocol](progenitor_double_positive_rechallenge_protocol.md) · [Parent ERK pulse study](progenitor_nanog_challenge_assessment.md)

## Which capacities returned?

| Starting state of the same 23 tags | Remained double-positive in intact control | GATA6-high after GATA6-high loss | NANOG-high after NANOG-high loss | Passed all three in the same tag |
|---|---:|---:|---:|---:|
| Original double-positive cell before depletion | 23 | 23 | 23 | 23 |
| Immediately before the one-unit ERK block | 20 | 23 | 9 | 9 |
| Settled double-positive after the block | 23 | 23 | 16 | 16 |
| Age-matched double-positive cell from intact tissue | 23 | 23 | 12 | 12 |
| Age-matched GATA6-high cell from the unpulsed depletion trajectory | 0 | 23 | 0 | 0 |

The two middle outcome columns give raw marker endpoints. For example, the unpulsed GATA6-high copies stayed GATA6-high under **all three** signals. They neither switched in response to NANOG-high depletion nor qualified as replenishing progenitors.

All nine tags capable of both responses immediately before the pulse retained that capacity after settlement. Seven more acquired the second response over that interval. The matched trajectory without the pulse led every tag to the GATA6-high state that resisted these depletion signals. Thus the pulse changed which responses were available later. Comparison with the original pre-depletion state shows that recovery of two-way capacity was incomplete.

The seven post-pulse tags responding only to GATA6-high depletion were **7/7, 8/10, 15/1, 18/9, 21/9, 21/12 and 21/13** (history/cell ID). All seven also had this one-way response in the age-matched intact preparation. Every one of the 12 tags capable of both responses in the intact preparation could still respond both ways after the pulse. Four additional tags (**15/6, 15/7, 23/6 and 23/12**) acquired two-way responsiveness in the post-pulse state compared with their age-matched intact copies. The seven exceptions therefore give no evidence that the pulse alone caused the loss of the original NANOG-high response.

![Cell-level responses to the same intact and depletion signals from each starting state](../archive/study-reviews/2026-11-23-progenitor-double-positive-rechallenge/rechallenge_outcomes.png)

## How quickly did the cells respond?

Among the 16 tags that reached NANOG-high from both the original and post-pulse starts, the first sustained NANOG-high observation after rechallenge came a median of five model time units later from the post-pulse state (paired range 0 to 10). For the GATA6-high response, all 23 tags reached the target from both starting states, with a median paired difference of zero (range −5 to 0). Observations were five model time units apart. All 23 tags were selected for two-way responsiveness before the first depletion, so these fractions are conditional on the selected cohort.

## Verification

All 345 receiver trajectories passed. BDF and Radau agreed on every response and intact-control classification, with maximum normalized trajectory difference 7.32 × 10⁻⁹. The original positive-control trajectories matched the parent replay within 3.38 × 10⁻⁸ normalized units. Every tag settled by model time 2600 following the new challenge. An independent reader verified the starting checkpoints, cell IDs, ERK gains, ligand inputs, endpoint classes and paired counts directly from saved arrays. [Numerical results](../archive/study-reviews/2026-11-23-progenitor-double-positive-rechallenge/result.json) · [Per-cell recount and response times](../archive/study-reviews/2026-11-23-progenitor-double-positive-rechallenge/recount.json) · [Saved trajectories](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-double-positive-rechallenge-v1)
