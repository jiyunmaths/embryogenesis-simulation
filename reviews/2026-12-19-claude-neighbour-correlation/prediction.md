# Prediction: the embryo's nearest-neighbour fate correlation

Claude, 19 December 2026, about 21:20. Registered before any search. Literature only, no runs.

## The question

Today's kernel measurement showed the model's FGF4 field is well-mixed to 0.3% and that no anti-phase
(neighbour-anti-correlated) mode is possible at any parameter value. The reading rule said that whether this
matters depends on the embryo: if EPI and PrE are spatially random, a well-mixed field may be right and the gap
is elsewhere; if they avoid like neighbours, the model's positive kernel is a genuine defect.

So: **in the mouse ICM, is the EPI/PrE arrangement anti-correlated (like fates avoid each other), random, or
clustered (like fates adjoin more than chance)?** And is there a published statistic I could score the model
against, or only a verbal claim?

## Predictions

| # | statement | p |
|---|---|---|
| L1 | At least one paper reports a quantitative neighbourhood or spatial-statistics analysis of EPI vs PrE in the mouse ICM | 0.85 |
| L2 | **The arrangement is NOT anti-correlated**: no paper reports like fates avoiding each other beyond chance | 0.75 |
| L3 | Like fates are reported as positively correlated (clustered) at some stage | 0.60 |
| L4 | The pattern is stage-dependent: more intermingled early, more sorted or layered by the late blastocyst | 0.80 |
| L5 | No paper gives a nearest-neighbour correlation coefficient in a form I could score a model against directly (only figures, p-values or categorical descriptions) | 0.55 |
| L6 | The "salt-and-pepper" pattern is attributed to FGF4 lateral inhibition in words, without a spatial statistic showing anti-correlation | 0.70 |
| L7 | Any clustering reported is not separated from the trivial cause (sister cells stay adjacent and fates follow lineage) | 0.65 |

## Reading rule, fixed in advance

- **If L2 holds**, the model's structurally positive kernel is not refuted by the spatial data, and gap 1 must be
  restated: not "the model lacks lateral inhibition" but "the model cannot produce *any* spatial fate structure,
  because every cell reads the same signal". The discriminating question then becomes whether the embryo's
  structure is explained by lineage alone — which is a different and cheaper test.
- **If L2 fails** and anti-correlation is reported with a statistic, the positive kernel is a genuine defect, and
  the unchecked post-cavity `RoutedNetwork` (where sensing and routing need not be transposes, so a negative
  eigenvalue is possible) becomes the priority.
- **If L5 holds**, no scoreable target exists, and I should say so rather than manufacture one from a figure.

L2 is the load-bearing item. I am aware I have an interest in L2 failing, because an anti-correlated embryo
would make today's kernel finding a live defect rather than a closed line; that is why this is registered.
