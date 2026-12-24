# Division to 128 cells (`division-128-v1`): protocol

Drafted and registered 9 Dec 2026. Runner `benchmarks/division_128.py`; verifier
`reviews/2026-12-09-claude-division-128-verify.py` (written before any registered outcome); tests
`tests/test_division_128_study.py`, `tests/test_extra_division.py`.

## Question

The model stopped dividing at 64 cells (t = 16.6), while the benchmark's later windows start at about 80 and
104 cells and the planned inheritance tests need dividing cells. Does the coupled reference model run cleanly
through a seventh division round, keep its 64-cell state, pass fates to daughters, keep its cavity, and keep
its stage response?

## Change

`extra_division_rounds=1` (new option, off by default; reference tests rerun after the change). Cells divide in
their order of birth, four at a time every half unit from t = 17 to 25, so each divides 7.5–8 units after its
birth: 80 cells at t = 18.5, 104 at 21.5, 128 at 25. Division directions for the new round are fixed per
history and cell. Family bookkeeping in the model now follows all descendants (identical for 64-cell runs).

Everything else is the frozen reference (`docs/reference_model.md`), two-clock timing, histories 1311–1315,
step 0.125. Control to t = 34.5; complete block for the four calibration litters and two later stages.
35 runs. Couplings on: moving cells, lens-law water, cavity as a pocket body, ligand compartment. GPU gradient.

Known before the run: a daughter of the new round draws its own commitment-time deviate (the assigned spread
is per cell address); its memory is inherited whole.

## Pilot (declared)

History 1316, step 0.5, patched copy of the source, to t = 30: 128 cells at t = 25, 32:32 became 64:64, no
undecided cells, cavity 120 pL at t = 30, inner cells 13 at 64 cells and 32–34 at 128. Coarse single-history
pilots have misled forecasts twice.

## Forecasts

| | Statement | Probability |
|---|---|---|
| D1 | All 35 runs complete | 0.70 |
| D2 | Control labels at t = 16.625 equal the reference cell by cell, all five histories | 0.85 |
| D3 | NANOG-high fraction at the end within 0.05 of that at 64 cells, in at least four histories | 0.75 |
| D4 | 128 cells and none undecided at the end, all five | 0.80 |
| D5 | At least 95% of decided 64-cell cells keep their label in all descendants (pooled) | 0.75 |
| D6 | One cavity holds at least 95% of the water at the end, in at least four | 0.65 |
| D7 | Cavity at least 100 pL at the end, in at least four | 0.70 |
| D8 | At least 28 inner cells at the end, in at least four | 0.70 |
| D9 | Effect error below 13.78 points | 0.60 |
| D10 | Effect error at most 10.22 points | 0.40 |
| D11 | Partial response in both litters treated from about 80 cells | 0.65 |

## Qualification and limits

D1 gates D9–D11; D2–D8 need the five controls. One run; failures kept. Limits: one extra round; division order
and directions set by the history, not by cell state or position; inner/outer status at 128 cells is not
converged in step (known at 64); fractions are over all cells, as in the reference scoring.
