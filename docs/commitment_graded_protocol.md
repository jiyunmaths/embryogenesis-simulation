# Graded commitment in the coupled model: protocol

Study `commitment-graded-v1`. Written 8 December 2026, before any registered run.
Runner: [commitment_graded.py](../benchmarks/commitment_graded.py). It follows
[commitment-memory-v2](commitment_memory_v2_assessment.md) and imports its stage map, time map, block windows,
reading rule, observations and baselines unchanged.

## Question

A GATA6-driven memory made the response to a signalling block depend on stage, but as a switch: every cell
converts, or none. Embryos respond partially at three of four calibration stages. Two questions:

1. Does cell-to-cell spread in how fast the memory fills give the graded response?
2. What does a lock on NANOG-high cells add? Published accounts have both lineages committing.

## Mechanism (both additions off by default)

- **Spread.** Each cell's memory time is `commit_time × exp(σ z)`, with z a standard normal number fixed by the
  history seed and the cell's address. A daughter draws its own z and inherits the memory value. This is imposed
  heterogeneity, not something the equations produce; it stands in for the asynchronous commitment seen in
  embryos (cells commit one by one between 32 and 100–120 cells), which the model lacks.
- **NANOG lock.** A second memory L relaxes toward N⁸/(K⁸ + N⁸) at the same per-cell rate, K = 7. A cell reads
  `(gain × level + offset) × (1 − L)`: a committed NANOG-high cell stops reading ligand, standing for loss of
  the receptor. Undecided cells (N ≈ 4) have a target near 0.01; NANOG-high cells (N ≈ 10) near 0.95.

Memory strength 3 and threshold 1 are unchanged. Unit tests: `tests/test_commitment_graded.py`.

## Design pilot (seen before registration)

One unregistered history (1316) at step 0.5, six settings, a block from t = 10, 12, 15, 19, 22, 25:

- Spread alone left fate formation at 32:32 with unchanged timing.
- Converted cells fell gradually with the start time. NANOG-high counts of 64 at starts 10 / 12 / 19:
  time 8, σ 0.7: 64 / 64 / 42; time 4, σ 1.5: 64 / 51 / 38; time 2, σ 3: 58 / 44 / 38. The calibration litters
  correspond to roughly 62 / 52 / 47 and 36.
- The lock (tried with time 2, σ 3) left the end state at 32:32 but **advanced** formation: at t = 10 one cell
  was undecided instead of 28. That is the wrong direction, since model fates already form too early.

The variants were chosen from this pilot, and the forecasts are informed by it.

## Runs

Histories 1311–1315, step 0.125, shape feedback on (moving cells, cavity as pocket body with shell envelope,
ligand compartment). Four variants (memory time, σ, lock):

| Variant | Time | σ | Lock |
|---|---|---|---|
| s07 | 8 | 0.7 | off |
| s15 | 4 | 1.5 | off |
| w15 | 8 | 1.5 | off |
| s15n | 4 | 1.5 | K = 7 |

For each: a control, a complete block for each of the four calibration litters, and two later stages as frozen,
unscored predictions. 140 runs. The comparison without spread is commitment-memory-v2 (same histories).

No later Saiz outcome is read. The Saiz paper's text describes embryos treated from 120–150 cells as like
controls, so the later-stage predictions are not blind to the direction of that result.

## Scores

As before: per-litter control, treated and effect errors; mean absolute effect error over the four litters;
baselines 13.78 (exposure hours) and 23.09 points (mean of the others); best without spread 14.43; limit 10 on
every error; the chosen-without-litter error.

## Forecasts

| | Statement | Probability |
|---|---|---|
| G1 | All 140 runs complete | 0.85 |
| G2 | Control fraction at the last time within 0.05 of 0.475 in every variant | 0.85 |
| G3 | s15: effect error below the exposure-hours baseline (13.78) | 0.65 |
| G4 | s15: effect error below the best without spread (14.43) | 0.75 |
| G5 | Some variant meets the benchmark limit on every error | 0.02 |
| G6 | s07: effect error below the best without spread | 0.65 |
| G7 | Chosen-without-litter error below the exposure-hours baseline | 0.55 |
| G8 | Every variant gives a partial response (treated between control + 0.05 and 0.95) in both 64–90-cell litters | 0.60 |
| G9 | s15: partial response in the litter treated from 46 cells (treated < 0.95) | 0.70 |
| G10 | The lock advances formation: undecided fraction at the 37.5-cell start at least 0.2 lower in s15n than in s15 | 0.50 |
| G11 | The lock leaves the block response alone: s15n treated within 0.05 of s15 in all four litters | 0.50 |
| G12 | s15: predicted effect below 0.15 at the 140-cell stage | 0.75 |

Why G5 is nearly excluded: the control arm is about 0.48 in every litter while the earliest litter's control is
0.29, an error of 0.19 that no commitment rule touches. Rough expectation for s15 from the pilot: effect errors
near −0.17, −0.08, −0.05 and −0.12, about 10 points.

## Qualification and limits

G1 is the gate; statements needing an incomplete variant stay unscored; one run; failures kept. The verifier
`reviews/2026-12-08-claude-commitment-graded-verify.py` was written before outcomes and agrees with the scorer on
four made-up tables.

Limits known in advance:

- Four litters, stage confounded with exposure, and four variants chosen after a pilot: this is a calibration.
  Beating the baselines would show the mechanism is sufficient, not that it is the real one.
- The spread is imposed. Its width is a free parameter with no measurement behind it.
- The NANOG lock cannot be tested against these litters (a block does not act on NANOG-high cells); here it can
  only show whether it disturbs formation or the block response. Its natural test is added ligand, for which the
  calibration set has no arm.
- The constants check found the memory's route doubtful (GATA6 self-activation is reported to pass through ERK).
- Model fates form early and nearly together, the cavity opens after them, and the model stops dividing at 64
  cells. Forecasts are retrospective.
