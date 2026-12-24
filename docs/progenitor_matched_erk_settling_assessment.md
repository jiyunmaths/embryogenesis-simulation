# Does the ERK replenishment advantage survive the late changes?

**Yes for two-way replenishment. The improvement in proportion recovery depends on the depletion.** After extending the three flagged preparations and their controls, variable ERK sensitivity still supported two-way responses in 12/59 original preparations versus 1/59 with mean-matched uniform sensitivity, and in 34/68 adapted preparations versus 0/68. One additional double-positive cell became GATA6-high during follow-up. That improved the GATA6-depletion response in its preparation, which still failed the separate NANOG-depletion challenge.

## Settling and the late cell switch

We extended 26 physical trajectories from time 600 with BDF and independently replayed them with Radau. Each included the original cell states, gain assignments and cumulative ligand budget. All 26 passed both solvers' settling tests at the common checkpoints of 2,400 and 2,600 model time units. The tests required constant classes, normalized rates at most 10⁻⁶ throughout the final 100 units, and peak-to-peak changes at most 10⁻⁶ of each physical variable's scale over that window. The remaining cohort entries retain their screened time-600 observations. The extension contributes follow-up on the same histories. [Settling protocol](progenitor_matched_erk_settling_protocol.md)

| Flagged trajectory | First passing window endpoint | Second successive pass | Marker outcome after time 600 |
|---|---:|---:|---|
| Original, spread index 1, history 2, variable gain after NANOG depletion | 800 | 1,000 | All classes held. The starting population had no GATA6-high cells to remove in the reciprocal test. |
| Original, spread index 1, history 8, variable gain after GATA6 depletion | 1,200 | 1,400 | Cell 4 left the double-positive band by the sample at 980 and entered the GATA6-high band by 985. |
| Adapted, spread index 0, history 23, intact mean-matched sham for NANOG depletion | 2,400 | 2,600 | Classes held while the continuous state slowly settled. |

The late switch illustrates why a marker response and proportion recovery need separate scores. History 8 began with 7 NANOG-high and 5 GATA6-high cells, so its original NANOG-high share among single-high cells was 7/12 (58.3%). Removing two GATA6-high cells raised that share to 7/10 (70%). At time 600 it had returned to 7/12. The late GATA6-high cell brought it to 7/13 (53.8%). The population then retained **61.5% of the original gap closure**, down from 100% at time 600. Meanwhile the intact sham finished at 8/15 (53.3%). Measured against that sham, closure **increased from 57.1% to 95.6%**.

![Time courses of both markers in the late-switching cell and of the single-high proportion in its population and sham](../archive/study-reviews/2026-11-22-progenitor-matched-erk-settling/delayed_replenishment.png)

## Cohort estimates with the settled endpoints

A two-way response requires a net gain of tagged double-positive cells in the depleted state relative to the intact sham, with no newly opposite tagged cell, in **both** depletion challenges on the same preparation. For original starts the paired frequency advantage was **18.6 percentage points** (95% history-cluster interval 9.7 to 28.8). For adapted starts it was **50.0 points** (38.5 to 60.9). The gain-one uniform control scored 0/59 and 2/68 respectively. The late switch raised the original-start GATA6-depletion response from 30/59 to 31/59. Both two-way counts stayed the same.

The gap is the absolute distance from the original NANOG-high share. The third and fourth columns are median fractions of the immediate depletion gap closed. The final column subtracts the uniform result from the variable result **within each preparation** and then takes the median. Intervals resample the 24 parent noise history IDs, retaining their repeated spreads. The original-start closure comparisons contain 60 displaced preparations for GATA6 depletion and 66 for NANOG depletion. Both adapted comparisons contain 72.

| Starting state | Two cells removed | Variable gain | Uniform at survivors' mean gain | Median paired gain in closure, percentage points (95% interval) |
|---|---|---:|---:|---:|
| Original | GATA6-high | 61.5% | 0% | +60.8 (+54.5 to +63.6) |
| Original | NANOG-high | 33.3% | 0% | +34.8 (0 to +45.5) |
| Adapted | GATA6-high | 54.5% | 53.6% | 0 (0 to +39.3) |
| Adapted | NANOG-high | 54.2% | 0% | +54.4 (+53.8 to +55.0) |

For the separate question of closing the gap to the intact sham, the corresponding median **paired** advantages were +73.3, +61.8, +39.3 and +53.8 percentage points in table order. The difference between the two targets matters when assigning a new gain changes a cell's state even in the absence of depletion.

## Numerical checks

We reconstructed the parent scores before replacing the 15 affected depletion-arm rows among the 828 original rows. Across the 26 extended branches, only the one cell changed marker class after 600. The maximum normalized BDF–Radau discrepancy in the extensions was 9.53 × 10⁻⁸ (limit 10⁻⁶), and the maximum cumulative ligand-budget error was 2.10 × 10⁻¹² (limit 10⁻⁹). Over the final 100 units, the largest normalized rate was 6.71 × 10⁻⁹ and the largest normalized variable span was 5.90 × 10⁻⁷.

BDF emitted an internal arithmetic warning during the continuation. All saved states were finite, and the numerical comparison and budget checks passed for every branch and block. As a further check, uninterrupted Radau integrations from the original operation to time 2,600 reproduced every sampled marker class in all three flagged paths, including the late switch. The largest normalized discrepancy in this uninterrupted check was 9.58 × 10⁻⁸. [Uninterrupted replay](../archive/study-reviews/2026-11-22-progenitor-matched-erk-settling/uninterrupted.json) · [Full results and affected preparations](../archive/study-reviews/2026-11-22-progenitor-matched-erk-settling/result.json) · [Saved trajectories](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-matched-erk-settling-v1)
