# The fixed circuit misses the movies’ advantage from sustained ERK

In the mouse movies, an hour of ERK activity predicted later GATA6 expression better than a single early reading. In the fixed circuit, replacing that early reading with time above the ERK median worsened predictions in **all 24 independent preparations** for the same inclusive GATA6 endpoint. An early ERK rank already ordered the simulated marker classes perfectly within each preparation. [Experimental result](sustained_erk_gata6_assessment.md) · [Circuit test protocol](circuit_sustained_erk_protocol.md)

## Matched forecast

We sampled ERK every five minutes through minute 60 and scored the same cell’s marker class at minute 115. Time above the within-preparation median was estimated using the movie’s trapezoidal rule. Each forecast was trained on the remaining preparations or embryos. The predictions below are for held-out units, with equal weight per unit. Gain is early-reading log loss minus duration log loss, so a positive value favors duration. The 95% intervals resample paired scores across units and condition on the fitted forecasts.

| Endpoint | Fixed-circuit gain, nats per cell (95% interval) | Mouse movie gain (95% interval) | Circuit ranking, early → duration |
|---|---:|---:|---:|
| Any GATA6, including double-positive, versus NANOG-only | −0.109 (−0.120 to −0.096) | +0.041 (+0.011 to +0.074) | 100% → 90.8% |
| GATA6-only versus all other classified cells | −0.022 (−0.035 to −0.010) | +0.016 (−0.006 to +0.040) | 100% → 82.0% |
| GATA6-only versus NANOG-only, excluding double-positive | +0.015 (+0.007 to +0.024) | +0.044 (+0.003 to +0.084) | 100% → 100% |

These rankings compare one positive and one negative cell from the same unit and give half credit for ties. The inclusive circuit test scored 377 cells in 24 preparations. There were 226 double-positive, 131 NANOG-only and 20 GATA6-only cells. Seven unclassified cells contributed to the frame ranks only. For the inclusive endpoint, log loss rose from 0.236 to 0.345. The circuit gain fell short of the movie gain by 0.151 nats (95% difference interval, circuit minus movie, −0.186 to −0.117). [Scores and sensitivity analyses](../archive/study-reviews/2026-11-23-circuit-sustained-erk/summary.json)

For GATA6-only versus all others, all ten preparations containing a GATA6-only cell scored worse with duration. The other 14 preparations had no GATA6-only cell, and their scores improved slightly. The movie estimate for this stricter endpoint remains uncertain. For the single-positive comparison in the last row, both circuit predictors ordered every cross-class pair correctly. Duration improved the assigned probabilities in that restricted comparison. [Paired forecasts by preparation](../archive/study-reviews/2026-11-23-circuit-sustained-erk/predictions_and_folds.json)

![Duration advantage for the three endpoints and minutes spent above median ERK in the movie and circuit](../archive/study-reviews/2026-11-23-circuit-sustained-erk/circuit_and_movie_duration.png)

## Why did duration lose information?

Of the 377 scored circuit cells, **349 (92.6%)** stayed on the same side of the ERK median at every reading, compared with **122/280 (43.6%)** in the movies. All 131 simulated NANOG-only cells spent zero minutes above the median and all 20 GATA6-only cells spent 60 minutes above it. Double-positive cells overlapped both groups. Of 226 double-positive cells, 46 also scored zero minutes and 152 scored 60 minutes. Duration therefore tied many cells that their continuous early ERK rank could distinguish.

Some later information was useful. Adding duration to the early rank improved the inclusive circuit score by 0.013 nats. Time-averaging the continuous rank alone gave a smaller gain of 0.003 nats over the early rank. In an exploratory check, full duration and a single initial above/below-median flag produced identical forecasts when only the two single-positive classes were compared. In that restricted case, the apparent duration advantage could be obtained from the first frame. [Per-cell ERK trajectories and endpoint classes](../archive/study-reviews/2026-11-23-circuit-sustained-erk/tracks.json)

The circuit was sampled at model age 50. All 226 eventual double-positive cells and 18 of 20 eventual GATA6-only cells already occupied their endpoint bands at the first reading. The other two GATA6-only cells began outside the classified bands. This observation window mainly tests recognition of established differences. The movies provide endpoint stains and leave the time of marker acquisition unresolved.

## Observation assumptions and verification

The circuit uses instantaneous active ERK, fixed expression bands, the evolving shared ligand and the original random increments. The model-to-minute conversion assumes a 2.3-hour NANOG half-life. Its single observation age has no established correspondence to either movie stage. Fitting the movies with a common intercept preserved the inclusive gain (+0.041 nats). Both alternative clocks and wider marker bands also preserved the negative circuit gains for the first two endpoints. Different reporter dynamics and the circuit’s stronger separation of marker states remain possible contributors. This comparison does not identify their individual effects.

The fine and coarse replays matched their native lag-three state and ligand checkpoints exactly. Both agreed with the previous starting and endpoint snapshots within 10⁻⁸. All 384 endpoint labels agreed between timesteps. Refinement changed the two primary gains by less than 0.000003 nats. A separate decoder and solver reproduced all 8,145 primary held-out circuit probabilities to within 6.5 × 10⁻⁹. The shared scorer also reproduced the archived two-stage movie forecasts. [Independent audit](../archive/study-reviews/2026-11-23-circuit-sustained-erk/audit.json) · [Earlier circuit clock and marker mapping](progenitor_circuit_erk_order_protocol.md)

The replay is stored under `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/circuit-sustained-erk-v1/first_hour.npz`. From the repository root:

```sh
python -m benchmarks.stage_response.circuit_sustained_erk replay
python -m benchmarks.stage_response.circuit_sustained_erk score
python -m benchmarks.stage_response.circuit_sustained_erk_audit
python -m benchmarks.stage_response.circuit_sustained_erk_figure
```
