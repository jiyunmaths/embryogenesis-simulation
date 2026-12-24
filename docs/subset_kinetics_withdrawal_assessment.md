# Which marker states survive restoration of the original circuit kinetics?

The [long follow-up of the 40 h withdrawal](long_kinetics_withdrawal_assessment.md) tracks these cells through +336 h and records the subsequent recovery of both groups in the four-change preparations.

The three-change set retained the strongest representation of both original cell groups. When its changes were withdrawn at 40 hours, 47 of 48 preparations still contained at least two of their original NANOG-dominant cells and two of their original GATA6-dominant cells in those same bands 72 hours later. The corresponding counts were 27 of 47 initially mixed preparations for the two-change set and zero of 48 for the four-change set. All three sets could produce both groups during formation. [Earlier formation test](candidate1_subsets_assessment.md)

## Same-cell retention after 72 hours

The cell columns count tagged cells in their original band at the final reading. The history columns ask whether at least two original cells from each band were in their starting bands at that reading. The denominator there is the number of initially mixed preparations. Cells in initially unmixed preparations still contribute to the cell columns.

| Kinetic set | Withdrawal | NANOG after restoration | GATA6 after restoration | Original groups after restoration | Original groups if changes maintained |
|---|---:|---:|---:|---:|---:|
| Two | 24 h | 141/141 (100%) | 90/111 (81%) | 24/30 | 30/30 |
| Two | 40 h | 185/187 (99%) | 114/381 (30%) | 27/47 | 46/47 |
| Three | 24 h | 316/318 (99%) | 155/177 (88%) | 38/43 | 43/43 |
| Three | 40 h | 313/340 (92%) | 320/400 (80%) | **47/48** | 48/48 |
| Four | 24 h | 21/174 (12%) | 48/317 (15%) | 3/48 | 44/48 |
| Four | 40 h | 7/162 (4%) | 232/558 (42%) | **0/48** | 44/48 |

The two-change set modified `Kin2` and `vsn1`. The three-change set added `Kag2` to that pair. The four-change set added `Kaf` and `va` to the pair. All changed parameters returned to their original published values in a single step.

![Hourly same-state fractions for the two tagged cell groups, with matched maintained and restored kinetics.](figures/subset_kinetics_withdrawal.png)

## What happened to the individual cells?

**Two changes.** NANOG-dominant cells usually regained or kept their original band after either withdrawal. GATA6 retention fell from 81% after the early withdrawal to 30% after the late withdrawal. Different cells qualified for tagging at the two ages, but the age difference also appeared within common tags. Among the 105 cells that were GATA6-dominant on the formation path at both ages, 85 finished GATA6-dominant after the early withdrawal and 49 after the late withdrawal. Forty did so only after early withdrawal and four only after late withdrawal. At 40 h, 377/381 GATA6 tags retained their band in the matched maintained control versus 114/381 after restoration. The paired decrease was 69 percentage points (95% interval 60–77).

**Three changes.** Restoration at 40 h improved endpoint NANOG retention relative to keeping the changes (313/340 versus 245/340) while reducing GATA6 retention (320/400 versus 397/400). Only 2/400 GATA6 tags finished NANOG-dominant after restoration. Of the remaining cells that left GATA6 dominance, 21 finished coactive and 57 intermediate. An endpoint match could follow an excursion. Of the original 340 NANOG tags and 400 GATA6 tags, 251 and 186 respectively stayed in their original band at every hourly reading. Another 62 and 134 respectively left the band at a sampled hour and returned by +72 h. Over just the final eight hours, 306 and 268 remained in band at all nine readings.

**Four changes.** NANOG dominance fell quickly on restoration. Among 162 NANOG tags at the late withdrawal, 144 were GATA6-dominant at +48 h. At +72 h only 30 of those 144 were still GATA6-dominant. The other 114 were intermediate (93) or coactive (21). GATA6 tags also showed delayed losses. Of 558 GATA6 tags, 550 were still in band at +48 h and 232 at +72 h. A 48-hour follow-up alone would have given a different impression of both groups. At +72 h none of the 48 restored preparations contained two cells of each dominant state, even when replacement cells could count. In the maintained branch, 44 of the 48 still had two original cells from each group.

## Measurement and checks

The simulation tracked 16 nondividing cells in each of the same 48 independent histories as the preceding test. At the requested ages it copied markers, receptor, ERK activity, shared ligand and cell-specific gains. Within each pair, the model used identical subsequent noise draws and let the ligand evolve. Baseline kinetics were restored in one copy and the selected coefficients remained active in the other. High and low cutoffs stayed at 80% and 10% of the original bounds. A coactive cell had both markers at or above 25% of their bounds. The intermediate category contains the other profiles outside the dominant bands.

Withdrawal occurred at 23.999 or 40.001 hours on the assumed 2.3-hour NANOG half-life clock. The earlier formation study scored the last stored samples at 23.64 and 39.82 hours, so enrollment can differ slightly. In particular, the two-change preparation count at the earlier 24 h landmark was 27/48 and at the withdrawal step it was 30/48. The 72-hour follow-up counts describe finite-time marker persistence in a signaling population. The shared ligand stayed active throughout, and several trajectories were still changing at the final reading. The independent units for the paired bootstrap were the 48 histories.

Both integration levels reproduced every archived pre-withdrawal marker class in the maintained paths through model time 12. Maximum absolute discrepancy for GATA6 or NANOG at the parent landmarks was below 4.3 × 10⁻¹³. The largest fine/coarse difference in an endpoint retention rate was 0.27 percentage points. Across all 768 cells at an endpoint the two levels disagreed on at most five class calls. The largest scaled ligand balance residual was below 2.9 × 10⁻¹⁴. The independently classified saved states and a recount of the exported cell table agreed. [Protocol](subset_kinetics_withdrawal_protocol.md) · [Numerical checks and paired intervals](../archive/study-reviews/2026-11-24-subset-kinetics-withdrawal/assessment.json)

[Per-cell outcomes with history, cell ID, first exit and matched control](../archive/study-reviews/2026-11-24-subset-kinetics-withdrawal/cell_transitions.csv) · [All transition counts at +24, +48 and +72 hours](../archive/study-reviews/2026-11-24-subset-kinetics-withdrawal/transition_tables.md)

The hourly state and ligand arrays are in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/subset-kinetics-withdrawal-v1/`. The [continuation code](../benchmarks/stage_response/subset_kinetics_withdrawal.py) and [cell-level scoring](../benchmarks/stage_response/subset_kinetics_withdrawal_score.py) record the ordering of histories, cells and branches.
