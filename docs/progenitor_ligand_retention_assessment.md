# How much ligand keeps an established cell GATA6-high?

**The median tag lost its GATA6-high classification when ligand fell by about 11% from its intact-control level.** In matched simulated copies of that tag, 89.06% of intact ligand was insufficient and 89.45% was sufficient. At the dose immediately below each tag's own boundary, NANOG exceeded the low-NANOG cutoff while GATA6 expression remained high. Deeper reductions let cells reach the opposite marker state.

We followed the 23 selected post-pulse tags from 13 histories after equilibration at intact-control ligand. Each tag supplied three copies with identical ERK gain. One had settled GATA6-high after GATA6-high depletion, one had stayed double-positive in the intact control, and the third had become NANOG-high (16 tags) or stayed double-positive (seven tags) after NANOG-high depletion. For each dose we restarted all copies from their respective saved checkpoints and held extracellular ligand constant. [Registered protocol](progenitor_ligand_retention_protocol.md) · [Starting states and previous withdrawal test](progenitor_ligand_withdrawal_assessment.md)

| Ligand as a percentage of each tag's intact level | GATA6-high copies after settlement | Matched intact-control copies | Matched copies previously exposed to NANOG-high depletion |
|---|---|---|---|
| 100% | 23 GATA6-high | 23 double-positive | 16 NANOG-high, 7 double-positive |
| 87.5% | 4 GATA6-high, 17 outside all three marker classes, 2 NANOG-high | 23 NANOG-high | 23 NANOG-high |
| 75% and each lower screened dose | 23 NANOG-high | 23 NANOG-high | 23 NANOG-high |

At 87.5%, 21 tags still showed a different marker outcome depending on the starting state of the same cell. At 75%, every copy reached the NANOG-high class. The comparison samples fixed ligand levels in increments of 12.5 percentage points before refining the GATA6-high boundary.

## What crossed the threshold?

Every tag had one observed transition into the GATA6-high class with increasing dose. The lowest retention bracket was 84.77–85.16% of intact ligand (history 21, cell 9) and the highest was 91.41–91.80% (history 10, cell 10). In absolute model concentrations, the median bracket was 0.05993–0.06019. The lower endpoint of each bracket denotes the highest tested failure adjacent to the lowest tested success.

GATA6-high requires normalized GATA6 ≥0.80 and NANOG ≤0.10. Immediately below their respective brackets, all 23 cells still had GATA6 between 0.8073 and 0.8105, while NANOG ranged from 0.10013 to 0.10277. All therefore missed the cutoff on NANOG alone. The 23 brackets establish where this operational marker call changes. Whether a cell can recover its earlier state when ligand is restored, and where a stable GATA6-biased solution actually disappears, are separate questions.

The model multiplies receptor-dependent ERK activation by the cell's gain times the ligand saturation factor, gain × L/(Kd + L). Expressed in this quantity, the 23 intervals overlap at 0.0269735–0.0269820. The distinct ligand requirements are therefore consistent with a common effective input for crossing the marker cutoff under these fixed kinetics. These are simulated doses for selected cells.

![Marker outcomes across ligand doses and the retention interval for each cell](../archive/study-reviews/2026-11-23-progenitor-ligand-retention/ligand_retention.png)

## Verification

All 966 paths settled within 2600 additional model time units. BDF and Radau agreed on the final classifications, with maximum normalized sampled path difference 2.62 × 10⁻⁸. Both control doses reproduced the parent endpoint classes. A separate reader reconstructed the starting states, all doses, the two settling windows and the 23 brackets directly from both solvers' saved concentrations. [Cell-level results and concentration ranges](../archive/study-reviews/2026-11-23-progenitor-ligand-retention/recount.json) · [Run summary](../archive/study-reviews/2026-11-23-progenitor-ligand-retention/result.json) · [Raw trajectories](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-ligand-retention-v1)
