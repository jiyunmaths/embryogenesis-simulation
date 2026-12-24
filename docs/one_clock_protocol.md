# One clock (`one-clock-v1`): protocol

Drafted and registered 9 Dec 2026. Runner `benchmarks/one_clock.py`; verifier
`reviews/2026-12-09-claude-one-clock-verify.py` (written before any registered outcome); tests
`tests/test_one_clock_study.py`.

## Question

The reference model (`docs/reference_model.md`) runs on two clocks. Divisions and genes imply 5,760 s per model
unit (12 h per doubling); the water model uses 400 s per unit. It also switches the pump on at t = 18, after the
fates have settled, while embryos start their cavity near the 32-cell stage, before fates resolve
(`reviews/2026-12-08-claude-constants-check.md`). What happens to the cavity and to the fates when the water
model runs on the developmental clock and the pump starts at the 32-cell stage?

## Design

Reference model, histories 1311–1315, step 0.125, with one thing added per variant:

| Variant | Change | Runs |
|---|---|---|
| clock | time unit 5,760 s; measured water permeability kept | control to t = 34.5 |
| limited | clock, and water permeability divided by 8.6 | control |
| early | limited, and pump on at t = 9.125 (32 cells) | control; complete block for the four calibration litters and two late stages |

45 runs. The reference is not rerun: its controls are the base runs of control-split-v1 and its benchmark
numbers those of commitment-graded-v1 (w15). The pump ramp stays 3,600 s, which is 9 units in the reference and
0.625 units on the one clock. The late stages are frozen predictions; the late litters stay closed.

**The factor 8.6** was chosen from the pilot so that cavity growth is near the embryo's roughly 10 pL/h. It is
an effective limit on water inflow, standing in for whatever limits it in embryos (ion supply, leak, pumping
area). It is not a measured permeability; the measured value is the one the clock variant keeps.

**GPU.** Energy gradient on the GTX 1080 Ti through `gradient_device`.

## Declared pilot (history 1316, step 0.5, one run each, not blind)

| | First opening | Cavity at t = 20 / 28 / 34.5 (pL) | NANOG-high at end |
|---|---|---|---|
| clock | 18.1 (three pockets, merged by 19) | 270 / 769 / 829 | 32 |
| limited | 18.1 | 48 / 204 / 281 | 32 |
| early (onset 9.0) | 9.1 | 262 / 399 / 485; 169 at t = 16 | 32 |

The early cavity survived eight division rounds. At t = 12 the early run had 23 / 16 / 5 NANOG-high / GATA6-
high / undecided against 20 / 21 / 3 without the early cavity.

## Forecasts

| | Statement | Probability |
|---|---|---|
| K1 | All 45 runs reach their planned end without error | 0.75 |
| K2 | clock: cavity at least 200 pL at t = 20 in at least four histories | 0.80 |
| K3 | limited: mean growth between t = 20 and 28 is 6–16 pL/h | 0.70 |
| K4 | early: cavity at least 130 pL at t = 16.625 (64 cells) in at least four histories | 0.70 |
| K5 | early: the first pocket opens before the last undecided cell resolves, in all five histories | 0.85 |
| K6 | early: the leading cavity holds at least 95% of the water at the end in at least four histories | 0.70 |
| K7 | early: NANOG-high count at t = 34.5 within 2 cells of the reference in every history | 0.70 |
| K8 | limited: end labels identical to the reference, cell by cell, in at least four histories | 0.60 |
| K9 | early: effect error on the calibration litters below 13.78 points | 0.70 |
| K10 | early: effect error at most 10.22 points (reference 7.22 plus 3) | 0.55 |
| K11 | early: undecided fraction at the 37.5-cell start within 0.15 of the reference's | 0.60 |

## Qualification and limits

Statements needing an unfinished variant stay unscored; one run; failures kept. A run counts as finished if it
reaches its planned end without error; solver status, ledger residual and surface contact are reported per run.
Limits known in advance: the limiter is one number fitted to one growth rate; the calibration litters cannot
rank models within about 3 points of the reference (noise floor about 7); division stops at 64 cells; the
commitment spread is imposed; cavity ligand is a compartment without decay, which earlier studies found fate-
neutral.
