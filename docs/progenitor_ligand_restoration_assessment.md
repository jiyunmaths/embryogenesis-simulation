# Does restoring ligand bring a cell back to GATA6-high?

**All 17 cells that had fallen between marker classes at 87.5% ligand recovered GATA6-high when ligand returned to its intact level. The same 17 stayed NANOG-high after restoration from 75%.** These comparisons come from the same 17 tags across 12 simulated histories. In each case we let the cell settle at the reduced concentration before restoring ligand. Its intracellular state and ERK sensitivity were carried through both steps. Each tag experienced the same final concentration after either exposure. [Registered protocol](progenitor_ligand_restoration_protocol.md) · [Parent dose response](progenitor_ligand_retention_assessment.md)

| Prior ligand | State just before restoration, starting from a GATA6-high cell | Final state after restoration | Histories represented |
|---|---|---|---:|
| 87.5% | 17 outside all three marker classes | 17 recovered GATA6-high | 12 |
| 87.5% | 4 still GATA6-high | 4 remained GATA6-high | 2 |
| 87.5% | 2 had switched to NANOG-high | 2 remained NANOG-high | 2 |
| 75% | All 23 had switched to NANOG-high | All 23 remained NANOG-high | 13 |

History counts overlap across rows. The two cells that stayed NANOG-high after both exposures were cell 13 in history 3 and cell 10 in history 10. The other 21 tags ended GATA6-high after the milder exposure and NANOG-high after the deeper exposure. This paired difference was present in all 13 selected histories.

## How complete was the recovery?

In the 17 recovering cells, the first sample with sustained GATA6-high classification occurred 0.5–2.0 model time units after restoration (median 1.5, sampled every 0.5 units). At settlement, all four modeled concentrations matched the same cell's pre-reduction state, with a largest normalized difference of 3.18 × 10⁻¹⁶ or less. Copies held at 87.5% stayed outside the three classes. The intact and NANOG-depletion comparison copies of all 23 tags had settled NANOG-high at both reduced doses and stayed there after restoration. The never-reduced copies retained their own starting profiles.

![GATA6 and NANOG over the first ten model time units in the 17 intermediate cells](../archive/study-reviews/2026-11-23-progenitor-ligand-restoration/marker_recovery.png)

Lines show the median across the 17 tagged cells and shading shows their full range. The dotted lines mark the high-GATA6 and low-NANOG cutoffs used together to call GATA6-high.

At the same restored ligand level, the model could maintain either marker profile depending on the cell's exposure history. Crossing the marker cutoff during a mild reduction was reversible in these 17 cells. Once these cells had settled NANOG-high under deeper reduction, restoring the original input alone left them there through 2600 model time units. The duration of low ligand required for that lasting switch remains open, as does inheritance through division.

## Numerical checks

All 345 paths settled within 2600 additional model time units. BDF and Radau agreed on all final markers, continuous-state recovery calls and sampled recovery times. The largest normalized path difference was 7.09 × 10⁻¹¹ and the largest concentration drift in a hold control was 9.08 × 10⁻¹⁶. A separate reader verified the dose checkpoints, pairing, control outcomes, settling windows and counts directly from both solvers' saved concentrations. [Cell-level recount and times](../archive/study-reviews/2026-11-23-progenitor-ligand-restoration/recount.json) · [Run summary](../archive/study-reviews/2026-11-23-progenitor-ligand-restoration/result.json) · [Raw trajectories](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-ligand-restoration-v1)
