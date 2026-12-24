# A pre-depletion snapshot predicts the ligand response and most marker switches

Across 36 new independent 16-cell preparations, a forecast using only starting GATA6, NANOG, shared ligand and the planned removal IDs detected **23 of 23 switches to NANOG-high, with one false alarm among 103 other outcomes**. These 23 switches came from 19 histories. The forecast met the registered criteria for both ligand accuracy and cell classification. All curves and calls were recorded before running the full model after depletion. [Protocol](progenitor_snapshot_forecast_protocol.md) · [Sealed predictions](../archive/study-launches/2026-11-23-progenitor-snapshot-forecast/forecasts.json) · [Full-cohort scores](../archive/study-reviews/2026-11-23-progenitor-snapshot-forecast/refined_summary.json)

## Why changing secretion matters

Removing NANOG-high cells removes sources of ligand. Holding the survivors' NANOG levels fixed predicts that their secretion remains fixed too. In the full circuit, the initial signal drop changes the surviving cells' markers, and their changing NANOG levels alter how much ligand they secrete. The reduced forecast includes this feedback. It approximates receptor abundance and ERK activity by their instantaneous equilibrium and infers each cell's ERK sensitivity from the intact snapshot.

| Forecast after removing two NANOG-high cells | Mean early ligand error | Switches detected | Missed | False alarms |
|---|---:|---:|---:|---:|
| Ligand stays at its starting level | 4.33% | 0/23 | 23 | 0/103 |
| Survivors keep secreting at their starting rates | 9.71% | 23/23 | 0 | 103/103 |
| Secretion changes as markers respond | 0.40% | 23/23 | 0 | 1/103 |

Ligand error is the time-averaged absolute difference from the full model over the first 100 units, divided by starting ligand, averaged equally across histories. Changing secretion reduced this error by 9.32 percentage points versus fixed secretion (95% paired history-bootstrap interval 8.31–10.25). The primary false-positive rate was 0.97% (history-bootstrap interval 0–3.23%). All 19 positive histories contributed detected switches. The sample gives limited information about the chance of missing a switch in another history.

![Ligand decline and recovery after NANOG-high depletion and early waveform errors across histories](../archive/study-reviews/2026-11-23-progenitor-snapshot-forecast/ligand_forecast.png)

History 68 is closest to the median changing-secretion error. Both dynamic traces show a drop followed by recovery. Each point at right represents one independent history.

## What the cell scores reveal

There were 126 initially double-positive cells in 34 histories. Two histories contributed ligand curves and no tagged cells. In the intact controls all 126 stayed double-positive. Following GATA6-high depletion, 56 became GATA6-high and 70 stayed double-positive. The prespecified input rule assigned 121/126 correctly in that arm. Following NANOG-high depletion, 23 became NANOG-high, 99 stayed double-positive and four became GATA6-high. The input rule applied to forecast ligand assigned 125/126 end markers correctly. Reading the final markers directly from the reduced circuit, a secondary forecast, assigned all 126 correctly in each of the three arms. [Per-history results](../archive/study-reviews/2026-11-23-progenitor-snapshot-forecast/refined_histories.json) · [Primary cell scores](../archive/study-reviews/2026-11-23-progenitor-snapshot-forecast/refined_primary_cells.json)

The small number of false alarms partly reflects errors that cancel. Giving the 16-unit rule the full-system waveform and true gains yielded seven NANOG-high false alarms. In six of those cells the reduced forecast shortened the estimated low-signal exposure to 12.22–15.61 units, below the cutoff. The corresponding full-system exposures lasted 16.15–19.63 units, and all six cells stayed double-positive. The one false alarm common to both inputs was cell 14 in history 37. Endpoint accuracy alone would hide this difference between the ligand trajectories.

## Scope and verification

The test used exact simulated concentrations after a 600-unit adaptation. The initial markers and ligand consequently encoded the ERK sensitivities almost exactly under the known kinetic equations. Across 576 cells, the largest relative error in inferred gain was 0.000474%, and none required a boundary estimate. Measurement error and a preparation that is still changing could make this inversion substantially less accurate. A direct next test is to degrade only the initial observations, use the same hidden reference outcomes, and measure when the signal and switch forecasts lose accuracy. These simulations forecast marker responses in a fixed-size population. An embryo-level forecast requires measured inputs, a marker observation model and independent experimental outcomes.

The original scoring pass qualified 107/108 arms. History 57 after NANOG-high depletion had a normalized trajectory difference of 3.01 × 10⁻⁶ across solvers despite identical settled markers. A separately registered numerical refinement reduced this difference to 7.16 × 10⁻⁸, below the original 10⁻⁶ limit, and reproduced the original markers. The whole-cohort scores use the refined reference in this arm. Every arm passed the two settling windows, conservation and physical-bound checks. [Original scores](../archive/study-reviews/2026-11-23-progenitor-snapshot-forecast/summary.json) · [Refinement protocol](progenitor_snapshot_forecast_refinement.md) · [Raw trajectories on data4](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-snapshot-forecast-v1)
