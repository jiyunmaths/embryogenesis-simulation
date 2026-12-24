# Prediction: the model's Moran index against the published ICM benchmark

Claude, 19 December 2026, about 22:05. Registered before any Moran index is computed on model data.
Desk work on archived runs of closed studies; no change to the model or to any registered file.

## The target

From [the literature read](../2026-12-19-claude-neighbour-correlation/result.md), Fischer et al.
(iScience 26(11):108106, 721 embryos):

| stage | total cells | NANOG | GATA6 | n ICMs |
|---|---|---|---|---|
| early | 32–64 | −0.01 | −0.05 | 326 |
| mid | 65–90 | −0.001 | −0.04 | 218 |
| late | > 90 | positive, no number published | positive | 177 |

Composition: "on average 30% negative and 70% positive cells both for NANOG and GATA6". Their ICM cell counts
average 22 (early), 25 (mid), 42 (late). Nearest-neighbour signalling gives −0.26 on the same statistic.

## Method, fixed here before computing

Their definition: `I = n (x-x̄)' A (x-x̄) / [ (sum_ij A_ij) (x-x̄)'(x-x̄) ]`, x in {0,1} per cell, A the adjacency
of the Delaunay cell graph, ICMs with only one cell type excluded.

- Runs: the four archived frozen controls already used for the stage measurement
  (`coupled-lead-confirmation-v1/control_fine-1502`, `coupled-lead-step-convergence-v1/half-1503..1505`).
- Cells: ICM only (`cls == 'I'`); positions from the saved `ctr` centroids.
- Markers, using the **model's own** thresholds (not fitted here): NANOG-positive when N/N_u >= 0.4322
  (the model's `progenitors()` lower bound, 0.2*x_m), GATA6-positive when G/G_u >= 0.5 (0.5*g*).
- Stages by total cell number, exactly as the paper bins them.
- Per history, the median over rows within a stage; four histories reported separately, since rows of one run
  are not independent embryos.
- Three graph variants, all reported: (a) Delaunay on ICM cells alone; (b) Delaunay on all cells, induced on
  ICM; (c) variant (b) with a 30 µm edge cutoff (Fischer et al. 2020's cell-graph cutoff). Variant (c) is
  primary.

## Predictions

| # | statement | p |
|---|---|---|
| M1 | The implementation reproduces the paper's own synthetic checks: I = −1 for an 8x8 checkerboard with 4-neighbour adjacency, and I > 0.9 for a half/half spatial separation | 0.90 |
| M2 | **The model's Moran index is positive at the early stage in at least 3 of 4 histories** (the embryo is −0.01 to −0.05) | 0.80 |
| M3 | The model's early-stage median exceeds +0.10 | 0.65 |
| M4 | The model's Moran index is positive at the mid stage in at least 3 of 4 histories | 0.75 |
| M5 | The index rises from early to late (progressive sorting) | 0.70 |
| M6 | The model's positive fraction misses the embryo's 70% by more than 15 points for at least one marker at the early stage | 0.75 |
| M7 | The model's ICM count in the early bin exceeds the embryo's ~22 cells by more than 50% | 0.70 |
| M8 | The three graph variants agree in sign at every stage | 0.80 |

## Reading rule, fixed in advance

- **If M1 fails, nothing else is reported** — the implementation is wrong and the rest is noise.
- **If M2 holds**, the model fails a published spatial benchmark in the predicted direction: like fates adjoin
  more than chance where the embryo's do not. The cause is already identified (fate is cell-autonomous from the
  5% division draw, sisters inherit and stay adjacent), and this is the same direction in which the paper's own
  with-division models failed. Gap 2 ("fates follow lineage") then has a published number against it and this
  counts as a **new untuned comparison, failed**.
- **If M2 fails** and the model sits near zero, it matches the benchmark — the first untuned spatial pass the
  project would have — and gap 2's severity drops accordingly.
- M6 and M7 are context, not the test: a composition or ICM-size mismatch does not by itself fail the spatial
  comparison, but a large one limits how much the Moran comparison can carry, and that is to be said plainly.

I expect M2 to hold. The guard against wanting it to is M1 plus the pre-declared thresholds: both are fixed
before any model number is computed, and the thresholds are the model's own rather than chosen here.
