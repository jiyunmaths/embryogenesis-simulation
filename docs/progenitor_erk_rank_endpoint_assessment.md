# Does a cell’s initial ERK rank predict its later NANOG/GATA6 state?

**One early ERK reading added a small amount of predictive information beyond developmental stage.** Across 280 cells from 22 held-out mouse blastocysts, adding within-embryo ERK rank raised three-class accuracy from **40.7% to 43.5%**. In embryos containing both single-positive classes, the cell that later stained GATA6-positive had the higher initial ERK reading in **65.8%** of GATA6-positive versus NANOG-positive pairs, weighting the 17 informative embryos equally. Predicting which cells would be double-positive remained difficult to improve upon using ERK rank. [Experimental study](https://doi.org/10.1016/j.devcel.2020.09.030) · [Analysis protocol](progenitor_erk_rank_endpoint_protocol.md)

## What was predicted?

Simon and colleagues measured ERK reporter localization in living blastocysts and fixed and stained the embryos after imaging. We ranked cells by the cytoplasmic-to-nuclear reporter ratio in the first frame, then scored against the marker class linked to the same cell track at the last frame, 115 minutes later. All valid first-frame inner-cell-mass readings contributed to rank, including cells without an assigned outcome. We withheld one entire embryo at a time, trained on the others, and predicted probabilities for three marker classes in the held-out embryo. The forecasts used developmental stage alone or stage plus one ERK rank. [Authors’ data and analysis](https://github.com/therealkatlab/Simon2020/tree/351a636f60d5bb428cccb4e3f92814c2defc58c9/R_and_data)

| Embryo-weighted outcome | Stage alone | Stage + first ERK rank |
|---|---:|---:|
| Mean log loss (lower is better) | 1.0760 | 1.0657 |
| Multiclass Brier score (lower is better) | 0.6567 | 0.6491 |
| Correct top prediction | 40.7% | 43.5% |
| NANOG-positive cells correctly called (90 cells) | 38.9% | 36.9% |
| Double-positive cells correctly called (96 cells) | 80.0% | 75.5% |
| GATA6-positive cells correctly called (94 cells) | 0.0% | 14.8% |

The prespecified probability score improved by **0.0103 nats**. Only seven of 999 within-embryo rank shuffles improved the score by at least this much after refitting all folds (corrected one-sided **p = 0.008**). The actual cell-to-rank pairing carried information on this dataset. The magnitude of the gain varied across embryos. Twelve of 22 improved, and the descriptive 95% interval from resampling held-out embryo scores was **−0.0061 to +0.0260 nats**. The shuffle tests whether pairing matters within these embryos. The interval describes variation across the sampled embryos and conditions on the fitted folds.

The GATA6-positive class illustrates the difference between an association and a reliable call. Higher ERK helped distinguish GATA6-positive from NANOG-positive cells, but GATA6-positive was still the model’s top choice for only 14.8% of actual GATA6-positive cells. For double-positive cells, both the correct-call rate and the average probability score worsened with rank. Class-specific measures average over embryos containing that class. [Scores by class and stage](../archive/study-reviews/2026-11-23-progenitor-erk-rank-endpoint/summary.json)

![Held-out change in log loss by embryo and detection rates by endpoint class](../archive/study-reviews/2026-11-23-progenitor-erk-rank-endpoint/heldout_by_embryo.png)

## Cohort and checks

The 32–64-cell group contributed 199 scored cells from 14 embryos (gain 0.0072 nats). The 64–128-cell group contributed 81 cells from eight embryos (gain 0.0157). Of 335 first-frame ICM cells across these stages, eight had an invalid first-frame reading, 19 lacked the same track at minute 115, 25 had no assigned final class, and three had a flagged final annotation. The roster records each exclusion. Restoring the broader author-assigned first-frame cohort as a sensitivity analysis gave 285 cells from the same 22 embryos and a gain of 0.0169 nats. For the single embryo below 32 cells, a pooled-stage model trained on the other ages lost 0.0479 nats across ten cells. [Cell roster](../archive/study-reviews/2026-11-23-progenitor-erk-rank-endpoint/roster.json) · [Held-out probabilities and shuffle scores](../archive/study-reviews/2026-11-23-progenitor-erk-rank-endpoint/predictions.json)

An independent SQL join and rank calculation recovered all 280 scored cells and their ranks. Solving the multinomial score equations separately reproduced every held-out probability within 2.3 × 10⁻⁸. The input table, analysis code and protocol hashes are recorded with the scores. [Audit](../archive/study-reviews/2026-11-23-progenitor-erk-rank-endpoint/audit.json)

## What this means for the model

This gives our circuit an experimental target in observable units. In an intact embryo, early ERK rank modestly distinguishes the two later single-positive marker classes. The classifier here learned the relationship from other embryos in the same published study. Whether the circuit reproduces that relationship from its fixed kinetics remains open. The endpoint staining also leaves open whether the marker differences were already present in the first frame.

**Next test.** Ask whether the fixed circuit predicts the direction and size of the GATA6-positive versus NANOG-positive ERK ordering, using the same within-preparation pair statistic and an explicit mapping of the observation times. The experimental estimate is 65.8%. This permits comparison without fitting a classifier to embryo labels or assigning an absolute ERK concentration to the reporter.

To reproduce the analysis and figure, run `python -m benchmarks.stage_response.progenitor_erk_rank_endpoint` and `python -m benchmarks.stage_response.progenitor_erk_rank_endpoint_figure` from the repository root.
