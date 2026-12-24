# When does restoring ligand stop recovering GATA6-high?

**All 23 tagged cells from 13 histories showed three possible outcomes at the same restored ligand level.** A short exposure to 75% ligand still allowed recovery of the original GATA6-high state. After an intermediate exposure the cells settled double-positive for NANOG and GATA6. After a longer exposure they settled NANOG-high. Each test began with the same four intracellular concentrations and ERK gain for that tag. Only the time spent at reduced ligand changed. [Registered protocol](progenitor_timed_ligand_restoration_protocol.md) · [Previous restoration after settlement](progenitor_ligand_restoration_assessment.md)

| Time at 75% ligand before returning to 100% (model units) | Settled GATA6-high | Settled double-positive | Settled NANOG-high |
|---|---:|---:|---:|
| 4 | 23 | 0 | 0 |
| 6 | 12 | 11 | 0 |
| 10, 11, 12 or 13 (each tested separately) | 0 | 23 | 0 |
| 16 | 0 | 11 | 12 |
| 22 | 0 | 0 | 23 |

## Two changes in the response to restoration

The median bracket for loss of GATA6-high recovery was **6.0625–6.125 model units**. The earliest tag to lose recovery was cell 10 in history 10 (4.8125–4.875) and the latest was cell 9 in history 21 (9.375–9.4375). Across all tested exposures ending GATA6-high, the four modeled concentrations returned to within 3.18 × 10⁻¹⁶ normalized units of the tag's own starting state. In every cell the GATA6-high marker had already disappeared during low-ligand exposure while recovery was still possible.

The median bracket for the change from double-positive to NANOG-high after restoration was **15.9375–16.000 model units**. The individual brackets ranged from 13.75–13.8125 to 21.1875–21.25. At **both ends of this bracket, all 23 cells were still double-positive at the instant ligand was restored**. Yet the shorter exposure left the cell double-positive and the longer exposure led it to settle NANOG-high. Along the uninterrupted 75% trajectory, the first NANOG-high observation came later in every tag. The median difference was at least 2.5 model units, calculated from the first tested NANOG-high-producing restoration to the last sampled point before NANOG-high appeared under continuous low ligand.

![Restoration outcomes at each tested exposure duration, with marker changes under continued low ligand](../archive/study-reviews/2026-11-23-progenitor-timed-ligand-restoration/recovery_window.png)

Each colored point is a separate restoration and shows its final marker class. Black marks locate the disappearance of GATA6-high and the appearance of NANOG-high along that tag's uninterrupted low-ligand trajectory. Outcomes were observed through 2600 additional model units following restoration. The intervals describe the response to restoring this specific input. Whether the double-positive cells can replenish either lineage-marker state under a new challenge remains open.

## Verification

All 828 timed restorations settled by 2600 additional units. BDF and Radau independently carried their four-component states through both ligand steps. They agreed on the marker class at restoration, the settled class and recovery of the original concentrations. The largest normalized difference between sampled restored paths was 4.08 × 10⁻⁸. Immediate and delayed restoration controls matched the preceding study to within 9.58 × 10⁻¹⁶ normalized units. A separate reader checked the markers, settling windows, controls and all 46 transition intervals from the concentration arrays. These are model times in a selected cohort. [Cell-level intervals and recount](../archive/study-reviews/2026-11-23-progenitor-timed-ligand-restoration/recount.json) · [Numerical summary](../archive/study-reviews/2026-11-23-progenitor-timed-ligand-restoration/result.json) · [Saved trajectories](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-timed-ligand-restoration-v1)
