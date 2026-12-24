# Estimating ERK sensitivity from noisy markers explains most false alarms at 2% error

At 2% measurement CV, providing each cell's assigned ERK sensitivity reduced false alarms from **496 to 26** across the paired forecasts, a **94.8% net reduction** (95% history-bootstrap interval 87.3–100%). Sensitivity to actual NANOG-high switches increased from 96.2% to 98.9%. Early ligand error fell from 3.39% to 0.49% of starting ligand. The result meets both the registered explanation criterion and the earlier forecast accuracy criteria. [Protocol](progenitor_known_gain_protocol.md) · [All scores and paired intervals](../archive/study-reviews/2026-11-23-progenitor-known-gain/summary.json)

We kept the noisy starting markers, ligand concentration, target and tagged cells, and tissue outcomes identical in each comparison. The cohort contains 36 simulated histories and 126 initially double-positive cells. After NANOG-high depletion, 23 tags in 19 histories actually became NANOG-high. With 16 readings per history, the 2% condition contributes 368 positive and 1,648 negative forecast opportunities. All uncertainty intervals resample histories.

## How the estimate affects the forecast

The gain enters twice. First, as each surviving cell responds to ligand, its markers change and its NANOG level controls secretion. Errors in gain can therefore change the ligand waveform forecast for the entire preparation. Second, the tagged cell's gain scales that waveform when the 16-unit rule predicts its final marker class. The crossed forecasts below change each use separately.

| Where the forecast uses exact gains at 2% joint CV | Actual switches detected | False alarms | False-positive rate | Mean early ligand error |
|---|---:|---:|---:|---:|
| Neither | 354/368 (96.2%) | 496/1,648 | 30.1% | 3.39% |
| Tagged cell's interpretation of the signal only | 333/368 (90.5%) | 523/1,648 | 31.7% | 3.39% |
| Population dynamics generating the signal only | 280/368 (76.1%) | 165/1,648 | 10.0% | 0.49% |
| Both | 364/368 (98.9%) | 26/1,648 | 1.58% | 0.49% |

Correcting the tagged cell's interpretation alone left the inaccurate ligand forecast in place and increased false alarms. Correcting the population dynamics removed many false alarms, but the noisy gain still used by the tag missed 88 of 368 true switches. Supplying exact gains in both steps corrected 475 prior false alarms and introduced five, recovered 13 missed switches and lost three previously detected switches. False alarms decreased in 33 histories and tied in the other three. The paired false-positive rate fell by 28.5 percentage points (95% interval 22.7–35.2). This comparison does not assign additive shares of the improvement to the two uses of gain. [Per-history counts](../archive/study-reviews/2026-11-23-progenitor-known-gain/histories.json)

![False-positive rates across measurement error levels and in the four comparisons at two percent error](../archive/study-reviews/2026-11-23-progenitor-known-gain/gain_comparison.png)

## How far the improvement extends

With exact gains the forecast passed every tested joint CV through **5%**. At that level it detected 93.8% of true switches with a 1.58% false-positive rate and 0.74% early ligand error. At **10%**, the next tested level, the ligand and false-positive criteria still passed, but sensitivity fell to 79.1%, below the 80% threshold. The earlier inferred-gain forecast passed through 1% CV. The bracket applies to the registered synthetic observation errors and separately ascertained cell IDs in these adapted populations.

With 5% error in markers alone, exact gains reduced false alarms from 669 to 20. With 5% error in ligand alone, the reduction was from 103 to 25. The true gain is a hidden parameter available from the simulation. A next test can supply an independent, noisy ERK activity reading before depletion and ask whether it recovers enough sensitivity information to pass at 2% joint error.

## Verification

All 6,948 exact-gain population forecasts completed and were sealed before scoring. Archived inputs matched the original noisy readings exactly. The inferred-gain counts and waveform errors reproduced the previous study at every condition. An independent readout reconstructed the four combinations from their saved ligand curves. At zero measurement error, substituting the assigned gain for the near-equilibrium inferred value changed no tagged calls for either the duration rule or direct endpoint. The largest early waveform change was 8.82 × 10⁻⁶ of starting ligand. All 26 prespecified comparisons between LSODA and Radau passed, with maximum normalized path difference 3.01 × 10⁻⁸. [Registration](../archive/study-launches/2026-11-23-progenitor-known-gain/registration_pins.json) · [Forecast hashes and solver checks](../archive/study-launches/2026-11-23-progenitor-known-gain/seal.json) · [Saved arrays on data4](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-known-gain-v1)
