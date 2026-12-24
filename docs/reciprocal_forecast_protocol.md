# Reciprocal forecast (`reciprocal-forecast-v1`): protocol

Drafted and registered 9 Dec 2026. Runner `benchmarks/reciprocal_forecast.py`; verifier
`reviews/2026-12-09-claude-reciprocal-forecast-verify.py` (written before any registered outcome); tests
`tests/test_reciprocal_forecast_study.py`.

## Purpose

One prediction excluded from fitting. The mechanism is frozen first: the reference model
(`docs/reference_model.md`) with division to 128 cells (`division-128-v1`). Its commitment rule was chosen on
the response to a MEK inhibitor from four stages. Here it predicts two experiments of the same paper (Saiz et
al. 2016) that were never used: adding FGF4 instead of removing the signal, and 30-hour treatments from the
8-cell stage followed by release. **No data for these experiments are opened in this study.** The predictions
are frozen; whether and when to open the data is the user's decision.

Calibration success is not predictive validation: the four calibration litters chose the commitment rule.

## What I know of the outcomes (disclosure)

I read the paper's experimental designs today through a fetch that was asked for designs only. From that
report and from general knowledge of the paper I know, in direction only: release from the MEK inhibitor
regenerates primitive endoderm; embryos treated with either agent from 120–150 cells resemble controls apart
from maintained NANOG; and I recall that the FGF4 response weakens with stage and that FGF4-treated cells do
not recover epiblast after release. I know no numbers for any of these. The predictions are therefore blind
in size, not in direction.

## Arms

Histories 1311–1315, step 0.125, two-clock timing, couplings on (moving cells, lens-law water, cavity as a
pocket body, ligand compartment), GPU gradient. 50 runs.

| Arm | Treatment | Read at | Paper |
|---|---|---|---|
| control | none | all marks, to t = 34.5 | |
| add-(stage), six stages | reading + 3 from the stage's window start to its end | window end | Fig. 2–3, FGF4 1 µg/ml |
| block-release | reading × 0 from t = 4.5 (8 cells) to 16 (60 cells), then none | 16 and 27.25 | Fig. 5, MEK inhibitor 30 h, 18 h release |
| add-release | reading + 3 from 4.5 to 16, then none | 16 and 27.25 | Fig. 5, FGF4 30 h, 18 h release |
| add-block | reading + 3 from 4.5 to 16, then × 0 | 27.25 | Fig. 5g |

Stage windows are those of the calibration benchmark (starts at 36, 44, 80, 84, 104, 128 cells). The 30 h of
culture from 8 cells is mapped by stage (the paper reports about 60 cells at 30 h), not by clock; the 18 h of
release by clock (1.6 h per unit).

**The one free choice.** "FGF4 at 1 µg/ml" has no calibrated counterpart. The added reading is set to 3, the
size of the full commitment drive, chosen before any run. It is the single number this prediction rests on
that the calibration did not fix; a dose series is not run.

## Reported predictions

For each arm: fractions of NANOG-high, GATA6-high and undecided cells, over all cells (the benchmark's reading)
and over inner cells, per history and mean, with cell counts and cavity volume.

## Baselines for the later comparison (fixed now)

1. No memory: every cell follows its current signal; release returns to control in both directions.
2. Symmetric memory: the block-release and add-release outcomes are mirror images.
3. Exposure hours: effect proportional to hours of treatment, with the slope from the calibration litters and
   opposite sign for addition.

## Forecasts (of the model's own outcomes; they test my understanding, not the model)

| | Statement | Probability |
|---|---|---|
| R1 | All 50 runs complete | 0.70 |
| R2 | Addition from 36 cells leaves at most 5% NANOG-high | 0.75 |
| R3 | Addition from 128 cells lowers the NANOG-high fraction by at least 0.30 | 0.60 |
| R4 | block-release: at least 25% GATA6-high at 27.25 in at least four histories | 0.65 |
| R5 | add-release: at most 5% NANOG-high at 27.25 in at least four histories | 0.80 |
| R6 | add-block: at most 10% NANOG-high at 27.25 (mean) | 0.70 |
| R7 | block-release: NANOG-high at 27.25 at least 0.10 above control | 0.50 |

## Qualification and limits

R1 gates everything. One run; failures kept. Limits: one addition strength; treatment from 8 cells acts before
the cavity exists and before fates form; the memory is one-sided by construction, which already favours the
asymmetric outcome; the model has no undecided cells late while embryos do; fractions over all cells unless
stated.
