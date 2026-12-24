# Why did the same 27 cells switch when GATA6 feedback returned?

**The outcome depended on the combination of the cell's intracellular state and the ligand concentration it received when full feedback returned.** In three of the four prespecified preparation pairs, replacing either input from the switching preparation with its retaining counterpart kept every tested cell double-positive. In the fourth pair, either switching input was enough to give NANOG dominance. The simple prediction that the endpoint would follow ligand in both swap directions failed in all four primary pairs.

The exchange started at hour 169 after the ligand handoff, when all 235 targets were settled double-positive under reduced GATA6 feedback. Each simulation carried forward the exact GATA6, NANOG, receptor and ERK concentrations of the state donor. We restored full feedback and held the assigned target-specific ligand concentration fixed for 1111 simulated hours. Before running the crosses, we selected four distinct retaining preparations with the same target counts as their switching partners, and paired cells by archived cell-ID order. [Protocol](restoration_state_ligand_cross_protocol.md) · [Frozen pairs and cell IDs](../archive/study-launches/2026-11-25-restoration-state-ligand-cross/registration.json)

## The four primary pairs

| Intracellular state at hour 169 | Fixed ligand after restoration | Settled double-positive | Settled NANOG-dominant |
|---|---|---:|---:|
| Switching preparation | Own ligand | 0/27 | 27/27 |
| Switching preparation | Retaining partner's ligand | 20/27 | 7/27 |
| Retaining partner | Switching preparation's ligand | 20/27 | 7/27 |
| Retaining partner | Own ligand | 27/27 | 0/27 |

The two 20/27 counts refer to different cells in reciprocal swaps. For pairs **25 ↔ 19**, **26 ↔ 10** and **30 ↔ 7**, both crossed arms stayed double-positive. For pair **45 ↔ 17**, both crossed arms settled NANOG-dominant. Every crossed cell that ended double-positive had stayed in that band throughout follow-up. All endpoints met the original 25-reading marker and four-variable low-drift criteria in both matched recipients. [Target-level outcomes and settling times](../archive/study-reviews/2026-11-25-restoration-state-ligand-cross/targets.csv)

## Dependence on the choice of partner

Crossing each of the four switching preparations with each of the 36 retaining preparations produced the following outcomes on the fine formation inputs. Within every pair, all tested target assignments agreed on the classifications shown.

| Which combinations yielded NANOG dominance? | Preparation pairings (of 144) |
|---|---:|
| Only the switching intracellular state together with switching ligand | 108 |
| Either input from the switching preparation, including both together | 26 |
| Either cell state with switching ligand only | 6 |
| Switching cell state with either ligand | 4 |

Every one of the original 27 switching targets stayed double-positive with at least one partner's ligand and switched to NANOG dominance with another partner's ligand. Holding the target's starting state fixed therefore allows a change of endpoint through ligand alone. Conversely, holding ligand fixed while replacing the starting state also changed the endpoint in many pairings. Although the native ligand levels separated the original outcomes (0.05765–0.05791 model units in the switching preparations and 0.05880–0.06096 in the retaining preparations), that separation alone did not predict the crossed outcomes. These are repeated interventions on **four switching and 36 retaining preparations**. The exchange identifies context dependence in this cohort. The particular intracellular variable responsible and predictive performance on fresh preparations remain open.

![Outcomes of all reciprocal preparation pairings. Stars mark the four pairs selected before the crossed simulations.](figures/restoration_state_ligand_cross.png)

## Numerical checks

- All 235 native-control traces matched the archived abrupt restoration in each numerical panel. Fine-input DOP853 and independently expressed RK45 agreed on every hourly band, final class and settling hour. The largest normalized difference in their endpoints was below 4 × 10⁻¹⁵.
- Coarser formation inputs preserved all four primary pair classifications and their crossed settling hours. They preserved the fine classification in 142 of 144 total pairings. Pairs **26 ↔ 38** and **45 ↔ 38** changed from tracking ligand to requiring both switching inputs. The endpoint changed in 14 repeated assignments and the largest individual settling-time difference across assignments was 248 h. The two marginal pair classifications remain timestep-sensitive.

[All preparation pairings](../archive/study-reviews/2026-11-25-restoration-state-ligand-cross/preparation_pairs.csv) · [Numerical assessment](../archive/study-reviews/2026-11-25-restoration-state-ligand-cross/assessment.json) · [Data manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/restoration-state-ligand-cross-v1/run.json)
