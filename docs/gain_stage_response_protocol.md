# Gain stage response (`gain-stage-response-v1`): protocol

Drafted and registered 9 Dec 2026. Runner `benchmarks/gain_stage_response.py`; verifier
`reviews/2026-12-09-claude-gain-stage-response-verify.py` (written before any registered outcome); tests
`tests/test_gain_stage_response_study.py`.

## Question

control-split-v1 found that a sensing gain of 1.30 moves the untreated split of the coupled model from 0.49 to
0.43, where embryo controls sit, and delays fate settling to t = 17–23.5. Does the graded stage response to a
complete MEK block (commitment-graded-v1, variant w15, effect error 7.22 points) survive that change?

## What can and cannot be concluded

The four calibration litters have a noise floor of about 7 points of effect error
(`reviews/2026-12-09-claude-benchmark-noise-floor.md`). A result within a few points of w15 is a tie. The study
can show a clear loss of the stage response (an error well above the floor, towards the 13.78 of the exposure-
hours baseline), or that it is retained within noise. It cannot show an improvement.

## Design

One variant, g130: the w15 settings (commitment strength 3, threshold 1, memory time 8, spread 1.5, no NANOG
lock) with sensing gain 1.30 from t = 0. Control (to t = 34.5) and a complete block (gain 0 from the stage's
start to the end of its window) for the four calibration litters and for two later stages, in histories 1311–
1315 at step 0.125: 35 runs. Stage map, windows, reading rule (NANOG-high fraction of all cells at the window
end, treated minus control), observations and baselines as in saiz-coupled-calibration-v1 and commitment-
memory-v2. Couplings on: moving cells, lens-law water, cavity as a pocket body with the shell envelope, cavity
ligand compartment without decay.

The later stages are frozen predictions only. The late litters stay closed; no later outcome is read. They are
not blind to direction (the paper's text describes embryos treated from 120–150 cells).

**GPU.** The energy gradient runs on the GTX 1080 Ti through `gradient_device`; control-split-v1 showed the
base variant reproduces the CPU labels cell by cell.

## Known before registration

The g130 control at t = 34.5 (27–28 NANOG-high of 64 in every history) and its settling times, from
control-split-v1. No treated run at this gain exists. Forecasts on the control (R2, R7) are therefore nearly
known; the others are not.

## Forecasts

| | Statement | Probability |
|---|---|---|
| R1 | All 35 runs complete | 0.85 |
| R2 | Control fraction within 0.40–0.46 at the end of all four calibration windows | 0.80 |
| R3 | Effect error below the exposure-hours baseline (13.78 points) | 0.60 |
| R4 | Effect error below w15 at gain 1 (7.22 points) | 0.35 |
| R5 | Partial response (treated between control + 0.05 and 0.95) in both 64–90-cell litters | 0.65 |
| R6 | Treated fraction at least 0.95 in the litter treated from 37.5 cells | 0.75 |
| R7 | Mean absolute control error below w15's (9.79 points) | 0.80 |
| R8 | Every control, treated and effect error within 10 points | 0.03 |
| R9 | Effect within 0.10 of observed in the litter treated from 46 cells | 0.45 |
| R10 | Effect below 0.15 at the late R6 window | 0.70 |

## Qualification and limits

R1 is the gate: if any run is incomplete nothing else is scored. One run; failures kept. Limits known in
advance: the gain is a uniform sensitivity factor with no claimed biological route and was picked because it
matched one number; the model scores all 64 cells and stops dividing at 64; five histories; the commitment
spread is imposed.
