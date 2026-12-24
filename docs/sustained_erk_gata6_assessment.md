# First-hour ERK activity improved prediction of later GATA6 staining

A cell that spent more of the first hour above its embryo’s median ERK activity was more likely to stain GATA6-positive at the end of the movie. Time above the median predicted the endpoint better than one early ERK reading in **16 of 22 held-out embryos**. The advantage was clearest for identifying cells expressing GATA6, including cells that also expressed NANOG. Predicting GATA6-only identity among all three marker classes was harder.

## Which cells and measurements?

Simon and colleagues imaged an ERK kinase translocation reporter (ERK-KTR) in mouse blastocysts, then fixed the embryos and measured NANOG and GATA6. We used the cytoplasmic-to-nuclear reporter ratio in each cell as a readout of ERK activity. At each of 13 images, five minutes apart, we ranked all readable inner-cell-mass nuclei in the same embryo. For each tracked cell we estimated the minutes spent above the frame median from minute zero through minute 60. The final track and its staining class were linked at minute 115, leaving a 55-minute gap after the last predictor. [Experimental study](https://doi.org/10.1016/j.devcel.2020.09.030) · [Authors’ public data](https://github.com/therealkatlab/Simon2020/tree/351a636f60d5bb428cccb4e3f92814c2defc58c9/R_and_data)

Of 335 starting inner-cell-mass tracks in the two replicated stages, 280 met the prior linkage and quality criteria. All 280 had complete first-hour readings. There were 94 GATA6-only cells, 96 double-positive cells and 90 NANOG-only cells. The median estimated time above the ERK median was 40 minutes, 35 minutes and 8.75 minutes in these groups, respectively, pooling cells across embryos. The distributions overlapped. [Protocol](sustained_erk_gata6_protocol.md) · [Rank trajectories and exclusions from the duration analysis](../archive/study-reviews/2026-11-23-sustained-erk-gata6/tracks.json)

## Prediction on unseen embryos

Each model included developmental stage. We trained it on all but one embryo and scored probabilities for the remaining embryo, repeating this for each of the 22. We gave embryos equal weight. For the primary endpoint, both GATA6-only and double-positive cells counted as positive. The ranking column gives the probability of assigning the higher prediction to the positive member of a positive/negative pair, averaged over the 17 embryos containing both outcomes.

| ERK information available | Held-out log loss (lower is better) | Brier score (lower is better) | Correct within-embryo ranking (AUC) |
|---|---:|---:|---:|
| Stage alone | 0.660 | 0.233 | 50.0% |
| First reading | 0.650 | 0.228 | 62.0% |
| Minute-60 reading alone | 0.639 | 0.223 | 66.3% |
| First-hour time above median | **0.609** | **0.209** | **71.9%** |
| First reading and time above median | 0.607 | 0.208 | 73.2% |

Replacing the early reading with duration improved log loss by **0.041 nats per cell** (95% paired embryo-resampling interval **0.011 to 0.074**). The duration advantage over a single minute-60 reading was **0.030 nats** (0.008 to 0.054). Adding duration to a model that already had both the first and last readings improved its score by 0.030 nats (0.009 to 0.053). Intermediate images therefore contributed information beyond the two bookends. Using the longest uninterrupted run of above-median readings also improved on the initial reading, by 0.034 nats (0.009 to 0.064). These descriptive intervals condition on the fitted folds. [Per-embryo scores](../archive/study-reviews/2026-11-23-sustained-erk-gata6/folds.json) · [Held-out probabilities](../archive/study-reviews/2026-11-23-sustained-erk-gata6/predictions.json)

![First-hour ERK duration by staining class and gain over the single early reading for three endpoint definitions](../archive/study-reviews/2026-11-23-sustained-erk-gata6/duration_and_prediction.png)

The curves show individual cells pooled across embryos. The points and intervals give embryo-weighted prediction gains and their 95% paired resampling intervals. When the target was **GATA6-only versus all other cells**, the gain was smaller, **0.016 nats** (−0.006 to 0.040). When comparing **GATA6-only versus NANOG-only** and omitting double-positive cells, the gain was **0.044 nats** (0.003 to 0.084) across 184 cells in 19 embryos. [Full results by endpoint and stage](../archive/study-reviews/2026-11-23-sustained-erk-gata6/summary.json)

For our circuit, this gives an experimental target for how much repeated ERK readings should improve forecasts of later marker expression. The data contain one endpoint stain per cell, so the first appearance of GATA6 and any causal effect of sustained ERK remain unresolved. A separate reconstruction of the source table recovered all 280 cells and their rank paths. An independent solver reproduced all 6,696 held-out probability estimates to within 2.3 × 10⁻⁸. [Audit](../archive/study-reviews/2026-11-23-sustained-erk-gata6/audit.json)

To reproduce from the repository root with the pinned table mounted, run

```sh
python -m benchmarks.stage_response.sustained_erk_gata6
python -m benchmarks.stage_response.sustained_erk_gata6_audit
python -m benchmarks.stage_response.sustained_erk_gata6_figure
```
