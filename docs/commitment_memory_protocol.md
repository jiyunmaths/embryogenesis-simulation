# Commitment memory in the coupled model: protocol

Study `commitment-memory-v1`. Written 8 December 2026, before any registered run.
Runner: [commitment_memory.py](../benchmarks/commitment_memory.py). It builds on
[saiz-coupled-calibration-v1](saiz_coupled_calibration_assessment.md), whose stage map, time map, reading rule,
observations and baselines it imports unchanged.

## Question

The coupled model predicts that a signalling block turns every cell NANOG-high whenever it starts. Embryos treated
from 64–90 cells keep a quarter to a half of their inner cells out of the epiblast class. Does one slow,
GATA6-driven memory give the model that stage dependence without disturbing how the two fates form?

## The mechanism

Each cell carries a memory M between 0 and 1.

- M relaxes toward G⁴/(1 + G⁴), where G is the cell's GATA6 level, with time constant `commit_time`.
- The genes read `gain × ligand level + 3 × M`. The memory term sits after the inhibitor's gain, so a block does
  not remove it.
- Daughters inherit M. M is updated once per step, after the gene step.

It stands for GATA6 sustaining its own programme through its downstream targets once it has been high for long
enough. That reading rests on my memory of the literature and is unverified. Because the drive enters exactly where
the ligand does, it both keeps GATA6 production going and keeps NANOG repressed; no fate is imposed, and a cell
whose M is still small converts under a block as before. Strength 3 and threshold 1 were fixed from the one-cell
equations: a blocked cell with full memory keeps GATA6 high, one with half memory does not (unit test). Undecided
and NANOG-high cells have G near 0.24 or below, so their target for M is 0.003 or less.

The option is off by default in the model; the archived reference run is reproduced with it off.

## Design pilot (seen before registration)

One unregistered history (1316) at step 0.5 with time constants 2, 4 and 8: fate formation was unchanged
(32:32, as without memory), and a block from t = 19 or t = 24 converted no cell, where without memory it converts
all. This pilot set the range of time constants and informs the forecasts. It is not part of the scored runs.

## Runs

Histories 1311–1315, step 0.125, shape feedback on. Three variants: time constant 4, 8 and 16 model units (about
6, 13 and 26 hours on the time map). For each: a control, and a complete block for each of the four calibration
litters and for two later stages. 105 runs.

The later stages give **frozen predictions only**. They use the benchmark's stage labels, assumed start counts of
104 cells (90–120) and 140 cells (>120), and the exposure hours in the split metadata (20 and 15). No later outcome
is read by the runner or the verifier, and none is scored. Whether to open them is not decided here.

## Scores

As in the previous study: per litter the control, treated and effect errors; the mean absolute effect error over
the four litters; baselines 23.09 (mean of the other litters) and 13.78 points (exposure hours). One addition:
the **chosen-without-litter** error, where for each litter the variant is picked by its squared effect error on the
other three litters and then used to predict the omitted one. That is the only fair figure for "the best variant";
the in-sample best is reported and labelled as fitted.

## Forecasts

| | Statement | Probability |
|---|---|---|
| C1 | All 105 runs complete | 0.85 |
| C2 | Control epiblast fraction at the last time within 0.05 of 0.475 (the value without memory) in every variant | 0.80 |
| C3 | Time constant 4: predicted effect within ±0.05 of zero in both 64–90-cell litters | 0.85 |
| C4 | Time constant 4: effect error below the mean-of-others baseline | 0.75 |
| C5 | Time constant 4: effect error below the exposure-hours baseline | 0.20 |
| C6 | Time constant 16: treated fraction ≥ 0.95 in both 64–90-cell litters (memory too slow to hold) | 0.50 |
| C7 | Some variant meets the benchmark limit on every error | 0.04 |
| C8 | Chosen-without-litter error below the mean-of-others baseline | 0.60 |
| C9 | Chosen-without-litter error below the exposure-hours baseline | 0.15 |
| C10 | Some variant gives a partial response (treated between control + 0.05 and 0.95) in a 64–90-cell litter | 0.35 |
| C11 | Time constant 4: predicted effect within ±0.05 of zero at both later stages | 0.90 |
| C12 | Time constant 4: treated fraction ≥ 0.95 in the litter treated from 46 cells | 0.50 |

My working picture: the memory fills within a few time units of a cell turning GATA6-high, and model fates form by
about 46 cells, so with a short time constant the 64–90-cell litters show no effect at all (embryos: 0.16 and 0.23)
and the response is all-or-none rather than graded. I expect an error near 17 points for time constant 4: better
than no memory, still outside the limit, because early litters are over- or under-predicted by 0.13–0.16.

## Qualification and limits

C1 is the gate; statements needing an incomplete run stay unscored; one run of the study; failures kept. The
verifier `reviews/2026-12-08-claude-commitment-memory-verify.py` was written before outcomes and checked against
the scorer on made-up tables.

Limits known in advance: all those of the previous study (four litters, stage confounded with exposure, no
trophectoderm, no measurement model, unverified time map); the mechanism's form and constants are my choice, not
measured; three time constants on four litters is a calibration, and passing it would not show the mechanism is
the real one; forecasts are retrospective and informed by the pilot.
