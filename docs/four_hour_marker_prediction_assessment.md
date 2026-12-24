# Did four more hours of NANOG and GATA6 improve fate prediction?

Across the two mouse embryo movies, the mean marker bias at hours 17–20 gave lower prediction error for terminal epiblast or primitive endoderm than the original hour-16 snapshot. A single reading at hour 20 gave still lower error in **both** movies. Among the cells that already had opposing markers at hour 16, the four-hour mean corrected one NG-2 prediction and changed no NG-1 calls. These movies support taking a later reading. They provide little evidence for an added benefit from averaging at this stage. [Registered comparison](four_hour_marker_prediction_protocol.md) · [Source experiment](https://pubmed.ncbi.nlm.nih.gov/40749677/)

## How many daughter fates did we predict correctly?

Each hour-16 cell carries one unit, divided equally among its descendants at division. Percentages below use that weight. A score exactly on the dividing line receives half credit. The original snapshot averages the paired readings available just before and at hour 16, stopping at the cell's birth. The literal-frame control below uses only the actual hour-16 image.

| Movie and hour-16 cohort | Starting cells / terminal paths scored | Snapshot accuracy | Four-hour mean accuracy | Hour 20 alone |
|---|---:|---:|---:|---:|
| NG-1 · opposing markers | 4 / 8 | 62.5% | 62.5% | 62.5% |
| NG-2 · opposing markers | 6 / 8 | 50.0% | 66.7% | 66.7% |
| NG-1 · all eligible measured cells with binary labels | 8 / 18 | 50.0% | 62.5% | 75.0% |
| NG-2 · all eligible measured cells with binary labels | 11 / 14 | 59.1% | 72.7% | 72.7% |

- **NG-1.** Five of eight terminal descendants of the four initially biased cells were classified correctly by each method. Mother 144_043 later yielded an epiblast daughter and a primitive endoderm daughter. Their four-hour scores were 0.647 and 0.657, respectively, on the epiblast side of the 0.5 threshold. The additional readings did not resolve the sisters’ eventual difference.
- **NG-2.** Every terminal descendant of the six initially biased cells had an epiblast label. Cell 160_021 was the only corrected call. Its epiblast score rose from 0.250 at the landmark to 0.576 for the four-hour mean and 0.812 at hour 20. It received an EPI-1 label (endpoint 202_366). Dropping its 32-cell-stage founder reversed the primary NG-2 mean-square improvement. This selected group cannot assess primitive endoderm prediction.
- **All measured cells.** This wider secondary cohort included both terminal fates in each movie. NG-1 had 6 epiblast and 2 primitive endoderm units. NG-2 had 8 epiblast and 3 primitive endoderm units, with one further double-positive endpoint excluded. The hour-20 reading identified 75% of each fate in NG-1 and 62.5% of epiblast and 100% of primitive endoderm weight in NG-2. Given those fate proportions, an always-epiblast call would yield 75% and 72.7% overall accuracy, respectively, and zero primitive endoderm recall. Rank and per-fate performance therefore matter when interpreting accuracy.

## Did the later scores better distinguish the fates?

At each hour, a cell's score increases with its NANOG rank and decreases with its GATA6 rank among measured ICM-lineage peers. The four-hour predictor gives equal weight to hours 17, 18, 19 and 20. Brier error is the mean squared distance from the terminal label encoded as 1 for epiblast and 0 for primitive endoderm. A smaller error means the assigned scores came closer to the observed labels. AUC measures how often an eventual epiblast descendant ranked above an eventual primitive endoderm descendant, with half credit for ties. The scoring function was fixed and its values have no independently established probability calibration.

| Movie and cohort | Brier error, snapshot / four-hour mean / hour 20 | AUC, snapshot / four-hour mean / hour 20 |
|---|---|---|
| NG-1 · opposing | 0.250 / 0.216 / **0.193** | 0.633 / 0.800 / 0.800 |
| NG-2 · opposing | 0.249 / 0.210 / **0.200** | Only epiblast outcomes |
| NG-1 · all measured, binary | 0.257 / 0.194 / **0.174** | 0.604 / 0.833 / 0.854 |
| NG-2 · all measured, binary | 0.246 / 0.198 / **0.166** | 0.583 / 0.875 / 0.958 |

Using only the literal hour-16 frame gave primary Brier errors of 0.226 and 0.242 in NG-1 and NG-2. The four-hour mean still improved on these, and the hour-20 reading still had the lowest error. Primary accuracy on the literal snapshot was 62.5% and 50.0%. In NG-1 the literal snapshot already ranked the two terminal fates at AUC 0.833, above the four-hour mean's 0.800. The ranking improvement over the original smoothed snapshot depends on how the early measurement is taken. Including the baseline in the four-hour mean preserved primary accuracy in both movies.

## What if both markers had to stay opposed at every reading?

Requiring NANOG and GATA6 to remain on opposite sides of their respective medians in the same direction at **all four readings** covered only one of four early-cell units in NG-1 and two of six in NG-2. The strict calls were all correct. The snapshot was already correct on every covered lineage. In the wider cohort coverage was one of eight and three of eleven early-cell units, again with no corrected call on the covered subset. Abstaining on the remaining cells limits what a perfect accuracy on this subset means.

## Evidence and reproducibility

The prior study had already revealed terminal outcomes in both movies. The new comparison, scorer and audit were fixed before calculating the new results. Enrollment uses the retrospective terminal ICM annotation, while the predictors themselves use only reporter readings available by the stated hour. Daughter labels were assigned by the movie authors using evidence that included reporters. Only two embryos were examined. The results support a timing comparison within these movies. They leave open whether longer marker integration adds information in independent embryos.

The backward reconstruction from the raw movie edges checked all 22 eligible NG-1 and 16 eligible NG-2 endpoint paths before exclusions. It independently recomputed reference ranks, predictions, weights, matched accuracy, Brier error, AUC and the strict and single-frame controls. [Registration](../archive/study-launches/2026-11-24-four-hour-marker-prediction/registration.json) · [Per-daughter values and comparisons](../archive/study-reviews/2026-11-24-four-hour-marker-prediction/result.json) · [Audit](../archive/study-reviews/2026-11-24-four-hour-marker-prediction/audit.json)
