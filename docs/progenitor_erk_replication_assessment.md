# How reliably does one ERK reading predict a cell’s response to depletion?

After two NANOG-high cells were removed, a forecast made from the intact preparation detected **80.6%** of subsequent switches from double-positive to NANOG-high. The 95% interval across independent simulated histories was **77.9–83.1%**. The pooled forecast met the prespecified 80% target. The lower confidence bound fell short of the separate reliability criterion. In ten groups the size of the original study, five reached 80% sensitivity. All ten met the false-positive and ligand-error criteria. [Registered protocol](progenitor_erk_replication_protocol.md) · [Scores by group](../archive/study-reviews/2026-11-23-progenitor-erk-replication/summary.json)

## What was predicted?

Each of the 360 new histories began with an independently generated 16-cell preparation. Before depletion, the forecast received GATA6 and NANOG levels, shared ligand, and one active ERK reading per surviving cell, each with 2% simulated measurement variation. It estimated each cell’s ERK sensitivity and predicted which initially double-positive cells would settle NANOG-high. The rule and kinetics were fixed before generating the new histories. The earlier 36-history study supplies a comparison only. [Original study](progenitor_erk_reading_assessment.md)

Across 330 histories there were 1,180 eligible double-positive cells. Of these, 232 cells in 193 histories settled NANOG-high and 948 had another outcome. The other 30 histories contributed to the ligand forecast. Each cell had 16 repeat forecasts from noisy readings of the same starting state. This gives 3,712 switch and 15,168 non-switch calls per method. To estimate uncertainty we resampled entire histories, keeping their cells and repeat readings together. [History-level counts](../archive/study-reviews/2026-11-23-progenitor-erk-replication/histories.json)

| Information available before depletion | Actual switches detected | False positives among non-switches | Mean early ligand error |
|---|---:|---:|---:|
| Markers and ligand | 3,574/3,712 (96.3%) | 4,052/15,168 (26.7%) | 3.52% |
| Markers, ligand and each cell’s own ERK reading | 2,991/3,712 (80.6%) | 1,334/15,168 (8.8%) | 1.87% |
| Same readings shuffled within observed marker class | 524/3,712 (14.1%) | 6,351/15,168 (41.9%) | 4.06% |
| Exact assigned ERK sensitivity, available in simulation | 3,549/3,712 (95.6%) | 595/15,168 (3.9%) | 0.48% |

Adding each cell’s own ERK reading reduced false alarms by 67.1% relative to markers and ligand alone. It also lowered switch detection by 15.7 percentage points (95% paired interval for the loss, 13.8–17.6 points). The loss exceeded the prespecified five-point allowance. Shuffling the readings among cells in the same observed marker class impaired both measures, showing that the pairing of markers and ERK activity in each cell carries predictive information in this model. [Paired comparisons](../archive/study-reviews/2026-11-23-progenitor-erk-replication/summary.json)

## Which results repeated?

In the original 36 histories, the cell-matched forecast detected 82.3% of switches, gave 8.9% false positives and had 1.93% early ligand error. In the new cohort, the false-positive rate was **8.8%** (95% interval 7.7–9.9%) and early ligand error was **1.87%** (1.78–1.96%). The latter measures the mean absolute deviation over the first 100 model time units as a fraction of starting ligand. Holding secretion fixed gave 9.02% error. Across the ten prespecified groups of 36, switch detection ranged from 75.0% to 86.6%, false positives from 5.3% to 12.2%, and early ligand error from 1.52% to 2.26%.

![Switch detection, false positives and ligand error across ten independent groups and both pooled cohorts](../archive/study-reviews/2026-11-23-progenitor-erk-replication/replication_by_group.png)

Each dot represents one group of 36 histories. Diamonds and bars give the pooled estimates and 95% whole-history bootstrap intervals. Dotted lines mark the registered absolute thresholds.

## Scope and verification

All forecasts were sealed before full-model outcomes were calculated. LSODA and Radau agreed on settled endpoint marker classes in all 360 histories, and all histories passed the ligand budget, settling and numerical agreement checks on the first pass. All 12 reduced-forecast audits passed. A separate count from the saved Radau concentrations reproduced all four entries of the primary confusion matrix. [Forecast manifest](../archive/study-launches/2026-11-23-progenitor-erk-replication/forecast_seal.json) · [Reference manifest](../archive/study-reviews/2026-11-23-progenitor-erk-replication/reference_seal.json)

The evidence applies to marker-state changes in simulated, adapted preparations with a shared ligand pool. The forecast assumes independently known starting cell classes and a calibrated instantaneous ERK activity measurement with 2% error. Its performance with an embryo reporter and experimentally assigned cell classes remains open.
