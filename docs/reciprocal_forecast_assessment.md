# Reciprocal forecast: assessment (reciprocal-forecast-v1)

Claude, 9 December 2026. Registered 22:18 EST, finished 23:38 EST. Protocol:
`docs/reciprocal_forecast_protocol.md`. Runner `benchmarks/reciprocal_forecast.py`; independent verifier
`reviews/2026-12-09-claude-reciprocal-forecast-verify.py` (matches `summary.json`).
Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/reciprocal-forecast-v1/`.

Couplings on: moving cells, pocket-body cavity with shell envelope, ligand compartment, seventh division round
(128 cells). Reference clock (late cavity, about 74 pL at the end). GPU: GTX 1080 Ti, 4 workers. 50 of 50 runs
complete. The mechanism was frozen before the run; nothing was fitted to addition or release data, and those
embryo data remain unopened.

## The frozen predictions

**Signal addition.** Adding signal from any stage leaves 2–5% NANOG-high cells at the window end, against 49% in
controls. There is no stage dependence at all:

| Addition from | NANOG-high, treated | Effect |
|---|---|---|
| 36 cells (041114_R5) | 0.025 | −0.47 |
| 44 cells (072814_R3P) | 0.047 | −0.45 |
| 84 cells (032514_R4) | 0.050 | −0.44 |
| 80 cells (051514_R3) | 0.045 | −0.45 |
| 104 cells (late_R4) | 0.053 | −0.44 |
| 128 cells (late_R6) | 0.019 | −0.48 |

**Block then release** (block from 8 to 60 cells, then untreated): all cells NANOG-high at release; 18 h later
50–53% NANOG-high, 41–47% GATA6-high, 2–8% undecided. Control at that time is 47–50% NANOG-high. The model
predicts full recovery with no lasting excess of NANOG.

**Addition then release:** all GATA6-high at release; 6–11% NANOG-high 18 h later.

**Addition then block:** all GATA6-high at the switch; 11–18% NANOG-high 18 h later.

## Forecasts of the model's own behaviour

4 of 7 on the right side, Brier 0.259 (poor: worse than saying 0.5 throughout would have been on R5–R7).

| | Forecast | p | Outcome |
|---|---|---|---|
| R1 | all 50 runs complete | .70 | true |
| R2 | addition from 36 cells leaves ≤5% NANOG-high | .75 | true (2.5%) |
| R3 | addition from 128 cells lowers NANOG-high by ≥0.30 | .60 | true (−0.48) |
| R4 | block-release ≥25% GATA6-high in ≥4 histories | .65 | true (41–47% in 5) |
| R5 | add-release ≤5% NANOG-high in ≥4 histories | .80 | **false** (6–11% in all 5) |
| R6 | add-block ≤10% NANOG-high (mean) | .70 | **false** (15.6%) |
| R7 | block-release NANOG-high ≥0.10 above control | .50 | false (about +0.02) |

## Reading

1. The model's response to added signal does not weaken with stage. NANOG-high cells carry no memory, so every
   one of them can be converted at any time. If embryos lose the response to FGF4 late (the direction I recalled
   and disclosed), this prediction will fail, and for a stated reason: the one-sided memory. This agrees with the
   single-cell study, where every boosted NANOG cell converted and stayed converted.
2. I overestimated how completely the GATA6 memory holds. After 11.5 units of added signal, 6–11% of cells still
   return to NANOG on release and 11–18% under a block. These are the cells whose assigned commitment time had
   not yet passed.
3. Recovery after a block is complete and symmetric, with a small undecided remainder. The model has no
   lasting cost of an early block.

## Comparison with embryos

Not done. The Saiz FGF4-addition and release measurements stay closed; opening them is the user's decision. The
baselines fixed in the protocol (no memory, symmetric memory, exposure hours) apply when they are opened.
Direction of the late-stage FGF4 response and of recovery after release was known to me from the paper text
before registration, so only the magnitudes are blind.

## Limits

One addition strength (3, uncalibrated); five histories; reference clock rather than the one-clock setting; the
log holds three solver warnings (invalid value in the BDF step-size update) and all 50 runs completed.
