# How many cells retain GATA6 after two hours of late FGF/ERK inhibition?

Across seven mouse embryos, **76 of 156 inner-cell-mass cells were GATA6-positive at fixation. Of those 76, 35 also expressed NANOG.** The population model predicted 32 and 17 cells, respectively. It substantially overestimated how quickly the GATA6-positive population would shrink. [Bessonnard et al., Figure 4A,C](https://pmc.ncbi.nlm.nih.gov/articles/PMC5612930/) · [Table S1, Figure 4C, group b](https://pmc-oa-opendata.s3.amazonaws.com/PMC5612930.1/41598_2017_12120_MOESM2_ESM.xlsx)

## The held-out test

Blastocysts collected at E3.25 spent six hours in vehicle and then two hours under combined FGFR and MEK inhibition. All three groups below were fixed eight hours after collection. The authors had reported qualitative GATA6 retention. We recorded the numerical forecast before extracting the seven test embryos’ marker counts. [Protocol](late_two_hour_pulse_protocol.md) · [Frozen forecast](../archive/study-reviews/2026-11-21-late-two-hour-pulse/forecast.json)

The model assumes that under inhibition GATA6-only cells can first acquire NANOG, then lose GATA6. We estimated constant population transition rates of 0.465 and 0.808 per hour from the untreated four-hour composition and the endpoint of a separate four-hour pulse. We applied those rates for two hours starting from the six-hour untreated composition. The untreated starting compositions came from Figure 2C. The rates summarize cross-sectional marker counts and have no independent single-cell calibration.

| Two-hour readout | Forecast across 7 embryos | Observed across 7 embryos | Mean cells per embryo, forecast / observed | Mean fraction per embryo, forecast / observed |
| --- | ---: | ---: | ---: | ---: |
| GATA6-positive, including coexpressing cells | 32.3 | 76 | 4.61 / 10.86 | 20.8% / 49.6% |
| NANOG and GATA6 double-positive | 16.6 | 35 | 2.37 / 5.00 | 10.7% / 23.5% |

The observed exclusive classes were 41 GATA6-only, 35 double-positive and 80 NANOG-only. Individual embryos contained 7–13 GATA6-positive cells and 0–9 double-positive cells. The model predicted 155.1 inner-cell-mass cells across the group, close to the observed 156. The error lies in the predicted marker composition. The primary percentages give each embryo equal weight. Pooling cells instead gives 76/156 = 48.7% and 35/156 = 22.4%. Whole-embryo bootstrap 95% intervals for the equally weighted means were 42.1–57.1% and 11.2–35.9%. They describe uncertainty within the sampled collection. The source provides no litter mapping. [Per-embryo counts and full score](../archive/study-reviews/2026-11-21-late-two-hour-pulse/score.json)

## What distinguishes two hours from four

| Exposure ending at hour eight | Embryos | GATA6-positive | GATA6-only | Double-positive |
| --- | ---: | ---: | ---: | ---: |
| Vehicle throughout | 8 | 52.8% | 42.7% | 10.1% |
| Last two hours under inhibition | 7 | 49.6% | 26.1% | 23.5% |
| Last four hours under inhibition | 16 | 6.9% | 2.8% | 4.1% |

At two hours the total GATA6-positive fraction was close to vehicle, even as the group contained a larger fraction of cells coexpressing NANOG. By four hours both fractions were small. A model can therefore appear accurate at the nearly saturated four-hour endpoint and still miss the shorter-pulse response. The groups used different embryos, and a longer pulse also started earlier in development. These measurements leave open when individual cells acquired NANOG or lost GATA6. Delayed marker clearance and a change in responsiveness with developmental stage are both plausible. A measurement series with the same starting stage and age-matched vehicle controls at each fixation would distinguish exposure duration from the age at pulse onset. [Original experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC5612930/) · [Four-hour benchmark](stage_inhibition_pulse_assessment.md)

## Performance against the declared criterion

The criterion required absolute errors of at most ten percentage points for **both** readouts. Every predeclared model missed at least one. Errors below are forecast minus observation.

| Forecast | GATA6-positive error, percentage points | Double-positive error, percentage points |
| --- | ---: | ---: |
| Sequential marker changes, primary model | −28.8 | −12.8 |
| Independent loss of each starting class | −32.6 | −16.7 |
| Midpoint between vehicle and four-hour endpoints | −19.8 | −16.4 |
| Age-matched vehicle composition | +3.2 | −13.4 |
| Complete conversion to NANOG-only | −49.6 | −23.5 |

This benchmark assesses marker-class fractions under the published protocol. The effective rates are fitted within this study. Predicting the same measurements from the project’s regulatory equations still requires a mapping from inhibitor exposure to pathway activity and from simulated proteins to measured marker calls.

## Reproduction

Run the two phases in order, using an empty output directory. The runner checks the workbook hash, source labels, embryo denominators and publisher summaries. It reproduces the fitted endpoint and checks propagation against a separate adaptive ODE solver. A separate extraction of Figure 4C rows 19–25 reproduced the class totals and both equally weighted means with rational arithmetic. A clean rerun reproduced the [forecast](../archive/study-reviews/2026-11-21-late-two-hour-pulse/forecast.json) and [score](../archive/study-reviews/2026-11-21-late-two-hour-pulse/score.json) byte for byte, including the copies on the [project data drive](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/bessonnard-late-two-hour-pulse-v1/).

```bash
workbook=/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/bessonnard-stage-pulse-v1/bessonnard-s1-20261121.xlsx
out=$(mktemp -d)
python benchmarks/stage_response/late_two_hour_pulse.py forecast "$workbook" "$out"
python benchmarks/stage_response/late_two_hour_pulse.py score "$workbook" "$out"
```
