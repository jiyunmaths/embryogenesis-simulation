# Single-cell challenge (`single-cell-challenge-v1`): protocol

Drafted and registered 9 Dec 2026. Runner `benchmarks/single_cell_challenge.py`; verifier
`reviews/2026-12-09-claude-single-cell-challenge-verify.py` (written before any registered outcome); tests
`tests/test_single_cell_challenge_study.py`, `tests/test_single_cell_treatment.py`.

## Question

Do fates in the model belong to the cells? Challenge one cell while its neighbours are untreated, restore the
signal, let the cell divide, and ask whether the change (if any) stays and passes to both daughters. Both
directions.

## Model

Frozen reference (`docs/reference_model.md`) with two qualified additions, used together here for the first
time: division to 128 cells (`division-128-v1`) and the one-clock settings with the early cavity
(`one-clock-v1`: time unit 5,760 s, inflow limited 8.6-fold, pump on at 32 cells). Histories 1311–1315, step
0.125, to t = 34.5. Couplings on: moving cells, lens-law water, cavity as a pocket body, ligand compartment.
GPU gradient. New option `signal_treatment_cells` (off by default; reference tests rerun after the change):
the treatment acts only on the named cell and its descendants.

## Design

1. One control per history.
2. Targets from that control at t = 18.625 (80 cells), by a fixed rule: decided cells that have not yet made
   their seventh division and divide at least 0.5 units after the pulse ends; up to two GATA6-high and two
   NANOG-high, inner cells first, then by address. (About 12 cells per history are eligible.)
3. One run per target. Pulse from t = 18.625 to 22.625 (4 units, 6.4 h):
   - **block** (GATA6-high target): the cell's signal reading is set to zero;
   - **boost** (NANOG-high target): 3 is added to the cell's signal reading, the size of full commitment drive.
4. Signal restored at 22.625; the target divides between 23.1 and 24.5; daughters followed to 34.5.

Up to 5 controls and 20 challenged runs.

## Measures (each challenged run against its control)

- **Changed**: the target's label at the pulse end differs from the control's. GATA6 and NANOG levels relative
  to control at the pulse end are reported, to show whether the challenge disturbed the markers at all.
- **Held**: changed, and every descendant at t = 34.5 has the changed label.
- **Daughters agree**: the two descendants have one label.
- **Other cells changed**: cells outside the lineage whose final label differs from the control's.
- **Cavity**: water at the end relative to control.
- **Committed**: control memory of the target at the pulse start at least one half.

## Forecasts

No outcome pilot. The one-cell map and earlier studies suggest: commitment (a GATA6-side memory) resists a
block; a boost equals the commitment drive, so it should convert a NANOG cell, and holds only if the cell's
own memory builds during the pulse.

| | Statement | Probability |
|---|---|---|
| C1 | All controls and all challenged runs complete | 0.60 |
| C2 | Boost changes at least 80% of NANOG-high targets by the pulse end | 0.75 |
| C3 | Block changes at least one and at most 60% of GATA6-high targets | 0.65 |
| C4 | No committed GATA6-high target changes | 0.80 |
| C5 | At least half of the changed boosted targets hold in all descendants | 0.55 |
| C6 | At least half of the changed blocked targets hold in all descendants | 0.55 |
| C7 | Daughters agree in every challenged run | 0.85 |
| C8 | At most one other cell changes, in at least 80% of runs | 0.65 |
| C9 | Cavity water within 5% of control in every run | 0.70 |
| C10 | Controls: 128 cells and none undecided at the end, all five | 0.75 |

A statement with an empty denominator is not scored.

## Qualification and limits

C1 gates C2–C9. One run; failures kept. Limits: one pulse time, one duration, one boost size; at most 20
targets, so fractions are coarse; the memory is one-sided (GATA6), which builds an asymmetry into the model
before the test; a daughter draws its own assigned commitment-time deviate; targets are late dividers by
construction. Earlier single-cell pulse studies by another agent used reduced models without mechanics; they
are not reused here.
