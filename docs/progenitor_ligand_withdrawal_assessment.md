# Can the cells keep their acquired states when the depletion cue ends?

**Yes at the intact-control ligand level. At zero extracellular ligand, every copy settled NANOG-high.** We followed the same 23 selected tags from 13 simulated histories after their response to depletion had settled. Each tag kept its four intracellular concentrations and native ERK gain at the switch. Its intact, GATA6-high-depleted and NANOG-high-depleted copies then received identical extracellular input within the tag. The assay also included a continuation control for each copy. [Registered protocol](progenitor_ligand_withdrawal_protocol.md) · [Prior rechallenge](progenitor_double_positive_rechallenge_assessment.md)

## Persistence after the one-unit ERK pulse and subsequent rechallenge

| Constant ligand after rechallenge | Intact copies that stayed double-positive at settlement | GATA6-high endpoints retained after GATA6-high loss | NANOG-high endpoints retained after NANOG-high loss | Tags retaining both acquired states in matched copies |
|---|---:|---:|---:|---:|
| Own final level (continuation) | 23/23 | 23/23 | 16/16 | 16/16 from 9 histories |
| Intact-control level of the tag | 23/23 | 23/23 | 16/16 | 16/16 from 9 histories |
| Zero | 0/23 | 0/23 | 16/16 | 0/16 |

Seven of the 23 tags had stayed double-positive after NANOG-high depletion. Their copies stayed double-positive at the intact ligand level and became NANOG-high at zero. They are included in the cohort and excluded from the denominator for retaining a previously acquired NANOG-high state. In the comparator that started the earlier rechallenge from each cell's original pre-depletion state, all 23 tags had acquired both outcomes. All 23 retained both at the common intact level, and none retained both at zero. All 138 zero-input trajectories across the two preparation arms ended NANOG-high.

The common input was the final intact concentration for each tag's preparation (0.06344–0.06870 in model concentration units). Returning from GATA6-high depletion reduced ligand by 9.7–17.7% across tags (median 11.1%). Consequently, continuing the elevated depletion-specific signal was unnecessary once the GATA6-high state had formed. Matching the external input and ERK gain across copies still left distinct settled states, demonstrating a contribution of the cell's prior intracellular state. Complete withdrawal erased those differences. In this circuit, zero ligand shuts off new ligand-driven ERK activation while allowing existing ERK activity to decay. The receiver cannot replenish the externally clamped pool. This measures conditional persistence in selected simulated cells. Inheritance at division and the lowest ligand level that sustains GATA6-high remain open.

## Verification

Both BDF and Radau settled by 2600 additional model time units in all 414 paths. The largest normalized difference between their sampled trajectories was 2.24 × 10⁻¹⁰. Holding the original final ligand gave a maximum normalized drift of 1.44 × 10⁻¹⁵ from the starting checkpoint. A separate reader checked both solvers' saved concentrations, recomputed marker classes, assessed each late window and paired all outcomes back to the parent. The kinetic parameter file matched its pre-existing registration hash. [Run summary](../archive/study-reviews/2026-11-23-progenitor-ligand-withdrawal/result.json) · [Cell-level recount](../archive/study-reviews/2026-11-23-progenitor-ligand-withdrawal/recount.json) · [Saved concentration trajectories](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-ligand-withdrawal-v1)
