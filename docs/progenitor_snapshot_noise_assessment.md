# Measurement precision limits the pre-depletion switch forecast

**The forecast passed through 1% measurement CV and failed at 2%, the next tested level.** At both levels it detected 96.2% of switches to NANOG-high. The false-positive rate rose from 7.95% to 30.10%, and early ligand error rose from 1.39% to 3.39% of starting ligand. This brackets the loss of accuracy under the registered synthetic observation model. [Protocol](progenitor_snapshot_noise_protocol.md) · [Full scores and intervals](../archive/study-reviews/2026-11-23-progenitor-snapshot-noise/summary.json)

We applied unbiased multiplicative error to GATA6 and NANOG in each cell and to the single shared ligand reading in each preparation. The same 36 simulated histories, depleted cells, 126 initially double-positive tags and reference outcomes were used at every level. There were 23 actual switches in 19 histories and 103 other outcomes. For each nonzero CV, we made 16 independent sets of readings per history. This gives 368 positive and 1,648 negative forecast opportunities at each level. The independent biological simulation unit remains the history. Cohort outcomes were already known before this registered sensitivity test.

| Measurement CV | Switches detected | False-positive rate | Early ligand error | Passed both criteria |
|---:|---:|---:|---:|:---|
| Exact snapshot | 100% | 0.97% | 0.40% | Yes |
| 0.1% | 98.9% | 1.33% | 0.41% | Yes |
| 0.25% | 97.3% | 1.64% | 0.48% | Yes |
| 0.5% | 97.0% | 2.18% | 0.64% | Yes |
| 1% | 96.2% | 7.95% | 1.39% | Yes |
| 2% | 96.2% | 30.10% | 3.39% | No |
| 5% | 94.3% | 40.90% | 6.62% | No |
| 10% | 79.9% | 35.50% | 9.97% | No |
| 20% | 60.1% | 35.74% | 14.69% | No |

The cell criterion required sensitivity of at least 80% and a false-positive rate no greater than 15%. The ligand criterion required mean absolute error over the first 100 model units no greater than 2.5% of starting ligand and at least 25% improvement over fixed secretion. At 1%, the 95% history-bootstrap intervals were 91.45–100% for sensitivity, 5.43–10.96% for false-positive rate and 1.16–1.65% for ligand error. At 2%, the intervals for false-positive rate and ligand error were 23.91–37.50% and 3.07–3.74%, respectively. The 1% pass describes pooled performance. Individual sets of readings at 1% gave false-positive rates from 1.0% to 16.5%.

Perfect detection was sensitive even at 0.1%, the smallest perturbation. All four misses in 368 positive forecast opportunities were the same cell, tag 7 in history 40, across four readings. [Counts by history, tag and draw](../archive/study-reviews/2026-11-23-progenitor-snapshot-noise/history_scores.json)

![Sensitivity, false-positive rate and early ligand error across the tested measurement CVs](../archive/study-reviews/2026-11-23-progenitor-snapshot-noise/measurement_error.png)

Dashed lines show the registered absolute limits. Shading shows 95% intervals from resampling whole histories. The horizontal axis lists the tested levels at equal spacing.

## Which measurement matters?

| Perturbed readings | Switches detected | False-positive rate | Early ligand error |
|---|---:|---:|---:|
| Markers only, 1% | 96.5% | 7.65% | 1.15% |
| Ligand only, 1% | 97.3% | 1.82% | 0.81% |
| Markers only, 5% | 97.3% | 40.59% | 5.49% |
| Ligand only, 5% | 88.0% | 6.25% | 3.41% |

Marker error accounts for most of the false alarms at both tested source-control levels. Ligand error also matters for missed switches and for predicting the signal. At 1% joint CV, only 0.03% of cell readings changed starting marker class, yet 14.43% of ERK-gain inversions landed at a boundary of the allowed ERK range. This distinguishes two ways the marker error can matter. It perturbs the cell's initial state in the forecast and the inferred sensitivity used throughout the forecast. A paired follow-up can distinguish these routes by giving the predictor the exact simulated gain while retaining the same noisy marker readings.

## Verification and scope

All 6,948 population forecasts finished. The zero-error control reproduced every original call and the ligand curve to within 1.80 × 10⁻⁸ of starting ligand. All 26 prespecified LSODA/Radau comparisons passed, with maximum normalized discrepancy 8.34 × 10⁻⁸. An independent crossing-time calculation reproduced all saved duration calls. The original reference trajectories, including the refined NANOG-high depletion arm in history 57, were verified against their input hashes. A JSON export initially stopped on a NumPy integer. The corrected writer verified the saved history-level recount and exported the totals using the original sealed forecasts. [Original registration](../archive/study-launches/2026-11-23-progenitor-snapshot-noise/registration_pins.json) · [Sealed forecasts and solver checks](../archive/study-launches/2026-11-23-progenitor-snapshot-noise/seal.json) · [Replay code hashes](../archive/study-launches/2026-11-23-progenitor-snapshot-noise/replay_pins.json) · [Simulation data on data4](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-snapshot-noise-v1)

The CV applies to independent, mean-preserving relative measurement errors in an already adapted simulated population, with tag and removal IDs ascertained separately. Translating the bracket into an imaging precision requirement would require a measured observation model, including shared calibration errors and uncertainty in cell selection.
