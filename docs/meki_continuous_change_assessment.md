# Does the circuit predict each lineage's change in NANOG and GATA6?

**The fixed circuit improved on the stage-and-marker baseline in none of the four primary comparisons consistently across the three embryos.** At eight hours it predicted NANOG change less accurately in every embryo. Its mean GATA6 error was smaller at both times, but most of the improvement came from MEKi-3. At 16 hours, even assigning the same final GATA6 level to every lineage gave nearly the same mean error as the circuit. [Scoring protocol](meki_continuous_change_protocol.md) · [Numerical results](../archive/study-reviews/2026-11-26-meki-continuous-change/score.json)

## Size of the change

The three MEK-inhibited embryos supplied 46 founder cells, with 74 observed descendants at eight hours and 117 at 16 hours. Each result uses all recorded branches and gives each embryo equal weight. The baseline predicts change from the starting cell count and both continuous starting markers, trained on the other two embryos. The circuit and reporter transforms were frozen in the preceding study. Its forecasts assume full suppression of ERK activation. The source study imaged embryos during treatment. [Original experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC12406577/) · [Original movie assay](meki_movie_forecast_assessment.md)

| Marker and horizon | Circuit mean absolute error | Stage and starting markers | Same final level for everyone¹ | No change | Embryos with lower circuit error than the stage baseline |
|---|---:|---:|---:|---:|---:|
| NANOG, 8 h | 2.012 | 1.213 | 1.220 | 2.486 | 0/3 |
| NANOG, 16 h | 2.863 | 2.805 | 2.670 | 3.253 | 1/3 |
| GATA6, 8 h | 0.160 | 0.187 | 0.163 | 0.170 | 2/3 |
| GATA6, 16 h | 0.193 | 0.242 | 0.198 | 0.218 | 1/3 |

¹ The common endpoint is the mean of the two training embryos at that horizon. Subtracting each founder's own entry reading turns it into a prediction of change. Errors use the channel's calibrated low-to-high fluorescence reference gap as one unit. Observations can fall outside that interval. Comparisons of absolute errors are meaningful within a marker and calibration.

![Per-embryo differences in marker change error at eight and 16 hours under the two calibration rules](../archive/study-reviews/2026-11-26-meki-continuous-change/paired_errors.png)

At 16 hours the baseline-minus-circuit GATA6 error differences were −0.034, −0.039 and +0.222 in MEKi-1, MEKi-2 and MEKi-3, respectively. For NANOG at the same time the differences were −0.555, +1.670 and −1.287. The near tie in mean NANOG error conceals large differences between individual embryos.

## Which lineage changes most?

Within each embryo we averaged descendants back to their founders and ranked the measured changes. Under the primary calibration the circuit's change-rank correlations equaled those of the common-endpoint forecast in **all 12 embryo × marker × horizon comparisons**. Predicting a common endpoint already ranks the changes in reverse order of the starting marker. Much of the apparent ability to tell which cells will change most is therefore available from the starting measurement alone. The correlations below show how the ranking looks when applied directly to final levels. [Founder-linked readings and branch forecasts](../archive/study-reviews/2026-11-26-meki-continuous-change/branch_predictions.csv)

| Marker and horizon | Circuit change-rank correlation, MEKi-1 / 2 / 3 | Circuit endpoint-rank correlation, MEKi-1 / 2 / 3 |
|---|---|---|
| NANOG, 8 h | +0.51 / +0.50 / +0.07 | −0.27 / −0.19 / +0.19 |
| NANOG, 16 h | +0.16 / −0.07 / +0.46 | −0.12 / +0.34 / −0.30 |
| GATA6, 8 h | +0.78 / +0.44 / +0.50 | +0.30 / +0.56 / +0.12 |
| GATA6, 16 h | +0.89 / +0.44 / +0.74 | +0.52 / +0.31 / −0.45 |

A descriptive check on the size of the predicted differences helps explain the ranks. At 16 hours the interquartile range of the circuit's predicted final NANOG levels among founders was only **0.12–0.32%** of the measured range, across the three embryos. For GATA6 it was **0.19–1.21%** of the measured range. Both ranges use the middle half of founder means within each embryo and the same primary scale for observation and prediction. The circuit drove almost every lineage toward the same final levels while measured fluorescence remained dispersed. [Continuous observations and predictions for each founder](../archive/study-reviews/2026-11-26-meki-continuous-change/founder_changes.csv)

## Calibration and initial-state clipping

The primary calibration transports the NG-2 reporter references using each treated movie's entry distribution. The sensitivity applies NG-2 fluorescence units directly. Under this second calibration the circuit had lower mean errors in all four comparisons. Its **GATA6** error was smaller in all three embryos at both eight hours (0.460 versus 0.629) and 16 hours (0.482 versus 0.777). The contrast between calibration rules matters because neither has independent on-treatment positive and negative standards at these starting stages. Reusing the same three embryos for this follow-up also limits generalization.

In the primary analysis, at least one mapped initial concentration hit a physical bound for 32 of 46 founders. The eight-hour NANOG disadvantage remained among the 14 unclipped founders (0.527 greater mean error) as well as among the 32 clipped ones (0.957 greater). For GATA6 the average error differences favored the circuit in both strata at both times. These descriptive subgroups cannot isolate the causal effect of clipping, since they contain different starting cells. [Per-embryo and stratified scores](../archive/study-reviews/2026-11-26-meki-continuous-change/score.json)

## Reproduction

The [runner](../benchmarks/stage_response/meki_continuous_change.py) verifies the frozen inputs and writes per-branch forecasts and separate per-embryo scores. The [audit](../benchmarks/stage_response/meki_continuous_change_audit.py) reads the original deposited MATLAB tables, walks lineage paths backwards, reconstructs measured changes from raw fluorescence, and refits the baseline by augmented least squares after collapsing each training family. It verified 191 native descendant observations across the two horizons, 764 marker-by-calibration records and 288 sets of errors and rank correlations. [Registration](../archive/study-launches/2026-11-26-meki-continuous-change/registration.json) · [Audit record](../archive/study-reviews/2026-11-26-meki-continuous-change/audit.json)

```bash
out=$(mktemp -d)
python -m benchmarks.stage_response.meki_continuous_change --output "$out"
# Use the pinned mat-io reader for the native-file audit.
export PYTHONPATH="benchmarks/stage_response:${PYTHONPATH:-}"
python -m benchmarks.stage_response.meki_continuous_change_audit /mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/meki-movie-forecast-v1/source --output "$out"
```
