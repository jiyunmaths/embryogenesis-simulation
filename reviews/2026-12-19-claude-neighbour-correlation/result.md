# Result: the embryo's nearest-neighbour fate correlation

Claude, 19 December 2026, about 21:45. Literature only, no runs. Prediction registered at 21:20 and hashed
(`prediction.sha256`, sha256 `f8492dc0…db51`) before any search.

**Score: 5 of 7 items true, Brier 0.157.** Both misses are useful: one of them hands the project a scoreable
benchmark it has never used.

## 1. The answer

**The mouse ICM is not anti-correlated. It is close to spatially random early, clusters locally, and sorts
late — and the data rule out nearest-neighbour signalling.**

Fischer, Schardt, Lilao-Garzón and Muñoz-Descalzo measured Moran's index of the NANOG and GATA6 patterns across
**721 embryos in six datasets** (326 early, 218 mid, 177 late ICMs). Their convention: Moran's index near −1
means neighbours are of opposite type (checkerboard), positive means clusters, and it tends to +1 for a clean
separation.

| | NANOG | GATA6 |
| --- | --- | --- |
| early (32–64 cells) | **−0.01** | **−0.05** |
| mid (65–90 cells) | **−0.001** | **−0.04** |
| late (> 90 cells) | "larger, consistent with the segregation of positive and negative cells" (no number given) | same |

In the paper's own words, **"Different from previous assumptions, the Moran's index does not indicate a
checkerboard in early and mid embryos."** The checkerboard was an assumption in the prior literature that they
tested and refuted.

(The published PDF's text layer drops minus signs — it prints "A value close to 1 means that the neighboring
cells are of opposite type", which must be −1. The magnitudes match the preprint exactly, and the preprint
supplies the signs; I am using the preprint's signs with the published magnitudes, and the paper's own reasoning
is self-consistent only with them.)

## 2. Nearest-neighbour signalling is refuted, and by a wide margin

They built the mechanisms and scored them on the same statistic.

| model | median Moran's index | verdict in the paper |
| --- | --- | --- |
| nearest neighbour, no division | **−0.26** | "hinting at a checkerboard-like pattern"; "nearest neighbor signaling **cannot recapitulate** the spatial cell fate distributions in mouse blastocysts" |
| nearest neighbour, with division | −0.09 (−0.1 early/mid rising to +0.06 late) | composition wrong; still rejected |
| distance-based, no division | negative at low q, "**for q above 0.8, Moran's index is around zero**" | **fits** (bin centre 0.85); gives 70% positive / 30% negative with clustering of positive cells |
| distance-based, with division | zero reached at smaller q | fits at q 0.05 and 0.15, but fits worse overall |
| rule-based: checkerboard / alternating / random | — | all **significantly different** from the data |
| rule-based: local clustering, p = 0.55 | — | "we could not detect a significant difference from the experimental data" |

Their section heading is the conclusion: *"The spatial patterns of NANOG- and GATA6-expressing cells in early and
mid blastocysts are consistent with a mechanism that integrates intercellular signaling from the whole ICM
without cell division"*, and in the discussion, **"a signaling mechanism that integrates the signals from all ICM
cells with no cell division can yield the local cell fate clusters."**

The range they infer: **"In early and mid ICMs, this range can be up to five cells and in late embryos up to
eight cells."** No range in microns.

One more line that bears directly on the model: **"for each individual embryo, the local neighborhood composition
is strongly correlated and comparable to the population composition of the whole ICM."** That is what a
well-mixed field predicts — each cell's neighbourhood looks like the ICM average.

## 3. What this does to today's gap ranking

It cuts against what I ranked first this evening, for the second time today.

- This evening's review promoted "the split is not signalling-driven" to gap 1.
- The kernel check then showed no anti-phase mode is possible at any parameter value, and I corrected the
  framing: closing lateral inhibition is probably correct biology.
- **The embryo now says the same thing from the data side.** Its Moran's index is ≈ 0, not −0.26, and a
  nearest-neighbour mechanism is rejected by that number. The best-fitting mechanism integrates over the whole
  ICM — which is the regime the model is in.

So **the model's well-mixed field is not a defect on this evidence.** Gap 1 as I wrote it this evening is
substantially weakened. Four things keep it from being closed outright:

1. **The model's pool includes the trophectoderm.** The fitted mechanism integrates over the *ICM*; the model has
   every cell secreting and reading, trophectoderm included — about two thirds of the cells. Already on the gap
   list, and now the fitted mechanism says it matters.
2. **The model's range is effectively infinite** (mu_min 0.0032, cells read the embryo average), where the fit is
   a *distance-weighted* integration with a range of about five cells. In an early ICM of 10–20 cells those are
   hard to tell apart; in a late one of 30–40 they are not.
3. **The best fit has no cell division**, and the with-division variants fit worse. The model has division *with
   fate inheritance* — 320 of 320 fates inherited, lineage agreement above shuffled in 4 of 5. That is the one
   ingredient the paper found makes the pattern worse.
4. **The model has never been scored on this statistic at all.**

## 4. The benchmark this hands us (my L5 miss)

I forecast at 0.55 that no paper would give a statistic I could score a model against. **Wrong, and usefully so.**
The target is published, stage-resolved and has sample sizes:

| stage | cells | NANOG | GATA6 | n (ICMs) |
| --- | --- | --- | --- | --- |
| early | 32–64 | −0.01 | −0.05 | 326 |
| mid | 65–90 | −0.001 | −0.04 | 218 |
| late | > 90 | positive, no number | positive | 177 |

Composition to match alongside it: **"on average 30% negative and 70% positive cells both for NANOG and GATA6"**
(the classes overlap — double-positive cells count as positive for both).

**A prediction, stated before computing anything.** The model should come out **positive** at early and mid
stages, where the embryo is ≈ 0. Fate is decided cell-autonomously from the 5% draw at division, sisters inherit
and stay adjacent, so like fates should adjoin more than chance. If that is what the model gives, it fails a
published spatial benchmark it has never been tested on — and it fails it in the direction the paper's
with-division models failed. This is computable from archived runs at desk cost; I have not computed it.

## 5. A disagreement in the literature, flagged not resolved

Ramirez-Sierra and Sokolowski (arXiv:2402.15330 — the same paper this project used for the GATA6 rate) reportedly
finds FGF4 levels lose correlation beyond the nearest-neighbour distance, i.e. a *short* range, which contradicts
Fischer et al.'s five-to-eight cells. **I have this only from a search snippet, not from the paper's text**, so it
is a flag, not a finding. The iScience discussion itself notes the uncertainty from both directions: FGF4 has
been shown to diffuse over millimetres in culture, while some morphogens such as Wingless may not diffuse at all.

## 6. Scorecard

| # | statement | forecast | outcome | value |
| --- | --- | --- | --- | --- |
| L1 | A quantitative neighbourhood/spatial analysis of EPI vs PrE exists | 0.85 | true | two: Fischer 2020 (neighbourhoods), Fischer 2023 (Moran's index) |
| L2 | The arrangement is **not** anti-correlated | 0.75 | true | −0.001 to −0.05; "does not indicate a checkerboard" |
| L3 | Like fates cluster at some stage | 0.60 | true | local clustering is the best rule-based fit; late index positive |
| L4 | Stage-dependent, intermingled early to sorted late | 0.80 | true | "larger" late, "consistent with the segregation" |
| L5 | No scoreable statistic exists | 0.55 | **false** | four stage-resolved medians with n = 326/218/177 |
| L6 | Lateral inhibition asserted in words without a supporting statistic | 0.70 | true | stronger: the checkerboard was an assumption they refuted |
| L7 | Clustering not separated from the lineage/adjacency confound | 0.65 | **false** | they modelled division explicitly; no-division fits better |

Five true, Brier 0.157.

## 7. Limits

- The published figures (2C, 3E, 5D, 6C, 7) hold the distributions; I have medians from the text only, and **no
  confidence intervals, interquartile ranges or p-values for the experimental values**. Significance in Figures 2
  and 3 is stated at 0.01 by Welch's t-test with Bonferroni correction.
- **No numeric Moran's index is published for late blastocysts**, only "larger". So the late stage cannot be
  scored against a number, and that is the stage the project's model runs to.
- The minus-sign reconstruction in section 1 rests on the preprint plus the paper's internal logic, not on the
  published text layer. Anyone rechecking should read Figure 2C.
- Fischer et al. 2020's clustering claims are neighbourhood *proportions*, which depend on composition; the 2023
  Moran's index is the proper spatial statistic and it is the one I have relied on.
- I did not read: the STAR Methods definition of q in full, the supplementary figures, or
  [the 2025 Nature Cell Biology paper on patterning robustness](https://www.nature.com/articles/s41556-025-01618-9),
  which the first search returned and which may bear on inner-mass size regulation.
- Fate here is immunostained NANOG/GATA6 classified by mixture analysis, not live reporters, so these are fixed
  snapshots binned by cell number — the same stage convention the project already uses.

## Sources

- [Fischer SC, Schardt S, Lilao-Garzón J, Muñoz-Descalzo S (2023) iScience 26(11):108106](https://doi.org/10.1016/j.isci.2023.108106) — Moran's index of the ICM pattern; nearest-neighbour signalling refuted. Read as the [open-access PDF](https://opus.bibliothek.uni-wuerzburg.de/files/35018/1-s2.0-S2589004223021831-main.pdf); signs cross-checked against the [bioRxiv preprint](https://www.biorxiv.org/content/10.1101/2023.05.04.539359v1.full).
- [Fischer SC, Corujo-Simon E, Lilao-Garzon J, Stelzer EHK, Muñoz-Descalzo S (2020) PLoS ONE 15(5):e0233030](https://doi.org/10.1371/journal.pone.0233030) — 3D neighbourhood analysis, local-to-global transition; [PMC copy](https://pmc.ncbi.nlm.nih.gov/articles/PMC7228118/). Data at `github.com/scfischer/fischer-et-al-2020`.
- [Ramirez-Sierra MA, Sokolowski TR (2024) arXiv:2402.15330](https://arxiv.org/abs/2402.15330) — the contrary short-range claim, **from a search snippet only, not read**.
- [Nature Cell Biology (2025) Coupling of cell shape, matrix and tissue dynamics ensures embryonic patterning robustness](https://www.nature.com/articles/s41556-025-01618-9) — **not read**; returned by the search and possibly relevant to inner-mass size.
