# Can the same double-positive cell replenish either missing state?

**Yes, and different cells usually handled the two losses.** With the original ERK gains, four cells in four different histories stayed double-positive in the intact control, became GATA6-high after GATA6-high depletion, and became NANOG-high after NANOG-high depletion. Among the 34 preparations that passed the previous two-way population test, four contained such a cell. The other **30/34 (88.2%)** recruited different cell IDs for the two challenges.

## The original cells

We matched the same cell across three copies of its preparation, with identical starting chemistry and ERK gain. An eligible cell had to remain double-positive at every saved intact-control observation, spaced five model time units apart, through settling. We scored the settled marker class in each depletion copy. All 230 initially double-positive cells in the native preparations met the control requirement. The 68 eligible preparations came from 24 parent histories at three initial spreads. Four further preparations had no double-positive cells. [Analysis protocol](progenitor_same_cell_protocol.md)

| Correct target reached by an individual cell | Native cells | Fraction of 230 |
|---|---:|---:|
| GATA6-high after GATA6 loss and NANOG-high after NANOG loss | 4 | 1.7% |
| GATA6 target only | 87 | 37.8% |
| NANOG target only | 62 | 27.0% |
| Neither target | 77 | 33.5% |

All four cells with both responses were the sole double-positive cell in their preparation. Four of the 15 one-progenitor preparations showed this behavior. Across the 53 preparations with two or more double-positive cells, none of the 215 tagged cells reached both targets. Starting progenitor count varied with the preparation, so this observation leaves open whether changing that count would change the response of a particular cell.

Two examples show why the cell IDs matter. In history 10, spread 1, **cell 6** finished double-positive in the intact control and reached the appropriate single-high state under either loss. In history 1, spread 0, **cells 5, 7 and 11** became GATA6-high after GATA6 loss, while **cell 12** became NANOG-high after NANOG loss. Each stayed double-positive in the other depletion copy. Cell 0 stayed double-positive in both. The plot traces measured model states through time; symbols mark the settled endpoints. The shaded regions correspond to the three marker classes.

![Recorded marker trajectories for one cell that fills either role and two cells that fill separate roles](../archive/study-reviews/2026-11-22-progenitor-same-cell/same_cell_paths.png)

Seven additional native preparations recruited at least one appropriate cell under each loss but failed the prior population criterion because a tagged cell also entered the opposite single-high state. The 30/34 figure uses the original strict population criterion. A cell classified as responding in one direction has demonstrated that response under these particular signals; the assay does not determine its potential under every challenge.

## Does gain protection change which cells do the work?

The four rows below are the main reciprocal replay comparisons. Each row includes 1,088 draws with the same starting IDs. The cell counts are repeated observations of those IDs. The final columns divide the draws that pass the previous strict two-way test into mutually exclusive groups.

| Gains protected in ligand source | Gains protected in receiver | Cells reaching both targets / cells staying double-positive in sham | Successful draws with a cell reaching both targets | Successful draws requiring different IDs |
|---|---|---:|---:|---:|
| Double-positive | Double-positive | 52/3,486 | 52/415 | 363/415 |
| Double-positive | Equal number at random | 36/2,568 | 34/251 | 217/251 |
| Equal number at random | Double-positive | 102/3,064 | 97/418 | 321/418 |
| Equal number at random | Equal number at random | 29/2,495 | 27/266 | 239/266 |

Different cells accounted for 77–90% of strict two-way successes in these replays. On the double-positive-protected ligand source, protecting the receivers increased the number of successes by 164. Of these additional successes in aggregate, 146 were in the different-ID category and 18 in the same-cell category. On the random-control ligand source, the corresponding increments were 82 and 70. These are differences between category totals across matched draws.

Because gain assignment changes which cells remain double-positive in the sham, we also compared receivers using *all initially tagged cells* as the denominator. Taking the fraction in each preparation before averaging, protection increased the chance of a cell staying double-positive in the sham and reaching both targets by 1.6 percentage points on the protected source (descriptive 95% history-cluster interval −1.3 to 4.9) and 5.7 points on the random-control source (2.3 to 9.6). The previously measured increase in population replenishment can therefore coexist with a small or uncertain increase in two-way responses by individual cells. [Ligand replay assessment](progenitor_erk_ligand_replay_assessment.md)

## Verification and scope

An independent extraction reproduced all 230 native cell-ID triplets and intact-control classifications. Comparing replay IDs directly with the full coupled source trajectories reproduced all 7,360 matched-source triplets and control-path classifications. All prior population scores were reconstructed for each included draw and arm. Requiring double-positive status only at the last control sample gave the same counts as requiring it at every stored observation. Excluding all three previously flagged replay draws left different-ID replenishment predominant in every primary arm. Two of those draws retain the earlier full-trajectory qualification issue. No switching time is inferred here.

The result establishes alternative responses of the same simulated cell under separate interventions. These 16-cell, shared-ligand preparations contain no division during the assay. The data do not measure irreversible commitment, daughter inheritance or lineage fate in embryos. [Counts and sensitivity analyses](../archive/study-reviews/2026-11-22-progenitor-same-cell/result.json) · [Cell-ID traces and endpoint labels, compressed JSON Lines](../archive/study-reviews/2026-11-22-progenitor-same-cell/cells.jsonl.gz) · [Analysis code](../benchmarks/stage_response/progenitor_same_cell.py)
