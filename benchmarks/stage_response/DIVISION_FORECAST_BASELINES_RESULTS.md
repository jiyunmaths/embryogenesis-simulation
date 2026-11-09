# Division forecasts: constant continuation outperforms the predivision trend

Date: 2026-11-08. **Constant continuation has lower empirical error in all four
development embryos for both primary reporters.** Linear extrapolation is about
2.5 times worse on the combined NANOG/GATA6 score. This is a development-only
baseline comparison, not a mechanistic or reserved-embryo validation.

[Registered protocol](DIVISION_FORECAST_BASELINES.md),
[fixed configuration](division_forecast_config.json),
[source measurement benchmark](RAW_DIVISION_BENCHMARK_RESULTS.md).

## Paired comparison

Used the exact previously accepted 201 divisions, unchanged observation indices,
quality masks and measurement windows in NG-2/4/5/7. Constant predicts the
mother's predivision median. Linear predicts an ordinary least-squares line
fitted only to her raw observations in the preceding two hours. Predictions
are evaluated at each actual daughter observation time, without clipping.

Error is the absolute raw fluorescence residual divided by the mother's
predivision median. Observations are averaged within daughter/hour bins, then
daughters and hours receive equal weight. Event errors are averaged within each
embryo; embryos receive equal weight. These loss averages differ from the event
medians used for the earlier descriptive change summaries.

| Channel | Constant error | Linear error | Embryos favoring constant |
| --- | ---: | ---: | ---: |
| NANOG | 8.32% | 20.66% | 4/4 |
| GATA6 | 6.27% | 15.86% | 4/4 |
| Joint N/G | **7.29%** | **18.26%** | **4/4** |
| Histone companion | 9.61% | 18.90% | 4/4 |

Percentages denote mean absolute error relative to the mother's raw fluorescence
baseline; they are not percent protein errors, variance explained or statistical
confidence. Joint N/G weights the two channels equally; Histone is not included.

| Development embryo | Divisions | Constant joint error | Linear joint error |
| --- | ---: | ---: | ---: |
| NG-2 | 64 | 4.94% | 11.25% |
| NG-4 | 22 | 12.21% | 29.41% |
| NG-5 | 61 | 5.90% | 16.81% |
| NG-7 | 54 | 6.13% | 15.55% |

The combined joint error increases by 10.96 percentage points with linear
extrapolation. Hour-specific joint errors are 7.16% versus 13.63% in hour 1,
and 7.43% versus 22.88% in hour 2 (constant versus linear). The linear forecast
has negative average bias for both N/G channels, increasingly underpredicting
in the second hour. Histone instead has positive average linear bias.

N/G fits use 4–5 mother observations in NG-2/4 and 2–3 in NG-5/7; 90 of 201
events use only two predivision points per N/G channel. Sparse slope estimates
are a limitation, but the constant forecast also wins in the 30-minute recordings.
All forecasts remained positive, so the difference is not caused by clipping
or discarded negative predictions. No event or marker was removed for fitting.

## What this establishes

The measured predivision slope is not a reliable two-hour continuation through
division under the tested definitions. Constant fluorescence is the stronger
of these two baselines for subsequent model comparison. It does not prove that
true cellular concentrations stay constant, that slope information is always
useless, or that a particular biological mechanism resets the signal.

The comparison changes both intercept and slope: constant uses a median,
whereas linear uses a fitted intercept. It does not isolate slope alone.
Additive fluorescence background, reporter dynamics, division-associated nuclear
changes, imaging effects and noisy extrapolation remain possible explanations.
There is no nondividing control yet. Eligibility requires future window coverage,
so the scores are conditional on these observed divisions. Four embryo recordings
are the reporting units; nested events and frames are not independent replicates.
No population confidence intervals or cell-level significance tests were used.

## Verification and protected scope

Thirteen synthetic tests pass. A separate audit uses `numpy.linalg.lstsq`
instead of the production centered-covariance formula, reconstructing 1,206
channel/model forecasts and 10,874 predicted observation values across all 201
events. Maximum discrepancies: 1.14e-13 in coefficients, 1.99e-13 in predicted
fluorescence, and 9.78e-16 in scores; all pass the fixed 1e-12 absolute gate.
Sixteen registered inputs and four forecast artifacts were rehashed.

Only the four canonical development arrays were opened. NG-1/3 remain reserved;
NG-6 remains quarantined. Prior schema exposure of the reserved embryos remains
disclosed. No treated recordings, original late evaluation outcomes, mechanistic
fits or new GPU simulations were used. Runtime was 0.38 seconds. No job remains
active, and the production environment is unchanged.

## Next decision

Retain constant continuation as the reference. Before fitting an observation or
gene-network model, register one matched nondividing-window control using the
same development embryos and sampling windows. At each division's recording
time, identify eligible uninterrupted cell segments and compare the same two
forecasts without crossing a division. Do not choose controls using future
reporter amplitudes or fate labels; preserve embryo weighting and report control
availability/reuse. Register the exact matching and scores before calculation.

This separates two questions: does linear extrapolation generally fail for these
noisy, sparsely sampled signals, or is the extra error associated with crossing
a division? Neither outcome by itself identifies the cause, but it determines
whether a division-specific observation hypothesis is warranted. Keep reserved
embryos closed until the later model, forecasts and acceptance criteria are fixed.

## Artifacts

Data root:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/division-forecast-baselines-v1/`.
Includes `registration.json`, four per-embryo forecast ledgers, `result.json` and
`review.json`. Runs refuse overwrite. Implementation: `division_forecast.py`,
`run_division_forecast.py`, `review_division_forecast.py`.
Tests: `tests/test_division_forecast.py`.
Result SHA256:
`32c0c3150477682c218cb99f09ddde603903cf8a083f0822aca82b50993c6d21`.
