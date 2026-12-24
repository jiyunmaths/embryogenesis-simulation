# Does nuclear brightness explain the increase in NANOG and GATA6?

Across the two formation movies, changes in the histone reporter did **not track** increases in NANOG and GATA6 across founders. The rank correlation between histone change and average log change in the two markers was −0.30 in NG-5 and −0.37 in NG-7. When histone changes were shuffled among founders within each embryo, 91.0% of 10,000 draws gave an average correlation at least as positive as the observed −0.33. This weakens a simple explanation in which some nuclei brighten more in every channel. Embryo-wide drift, marker-specific imaging effects and biological changes in histone intensity remain possible. [Protocol](histone_marker_change_protocol.md) · [Per-founder measurements](../archive/study-reviews/2026-11-24-histone-marker-change/result.json)

## What the formation study established

The independent reference-level study completed and passed all 19 run checks. NG-4, NG-5 and NG-7 each failed the requirement for two groups with opposing high and low marker levels across all three background settings. NG-7 was borderline. At the nominal background its low-to-high ratio for NANOG was 0.5025, just above the 0.5000 limit. Its GATA6 ratio was 0.402, and both channels passed at the higher background setting. The frequencies of two resolved identities and of formation from coexpression could not be estimated from these endings. [Formation study and calibration results](own_level_formation_check_assessment.md)

Over 16 hours, the nominal fraction of eligible inner-cell-mass founder weight with both markers rising at least 1.5-fold was 30.0% in NG-5 and 11.1% in NG-7. The equal-embryo mean of 20.6% fell below the registered 25% threshold. The comparison founders had smaller corresponding rates, 5.0% and 2.6%. The fraction rising in GATA6 alone was 26.7% averaged over the two embryos, exceeding the nominal comparison line but satisfying only two of the six settings. Neither direction of marker loss exceeded the corresponding circuit limit at any of the six settings.

## What the histone measurement added

We compared each branch’s mean readings at hours 0–2 and 14–16, requiring both markers to reach the fold threshold on the same branch. Divisions split a founder’s weight among the daughters. The primary sample had 10 eligible founder units in NG-5 and nine in NG-7. All were retained when raw histone was required in the same nucleus and at the same times. At the nominal marker background, the following fractions exceeded the 1.5-fold cutoff in **both** markers.

| Histone treatment | NG-5 | NG-7 | Equal-embryo mean |
|---|---:|---:|---:|
| Raw histone available, no division by histone | 30.0% | 11.1% | 20.6% |
| Each marker fold divided by the raw histone fold | 45.0% | 11.1% | 28.1% |
| Empirical histone background subtracted, no division, matched cells | 33.3% | 11.1% | 22.2% |
| Each marker fold divided by the background-subtracted histone fold | 100% | 0% | 50.0% |
| Same division after removing the typical histone change in other founders | 22.2% | 11.1% | 16.7% |

Histone moved in opposite directions in these embryos. Median raw histone fold among matched ICM founders was 0.92 in NG-5 and 1.12 in NG-7. Subtracting the empirical background made those folds 0.42 and 1.97 and reduced NG-5’s matched weight to nine founder units. Dividing by a small, declining signal inflates both marker folds. In NG-5 even 80.6% of matched **other-founder** weight crossed both marker thresholds after that division. The two extreme fractions therefore depend strongly on treating a nuclear intensity percentile as the true histone background.

Across the three marker backgrounds and two fold thresholds, raw-histone division gave an equal-embryo fraction above 25% in two of six settings. Background-subtracted histone division did so in six of six. The registered requirement to exceed 25% under both histone assumptions failed. These recordings support changes in individual marker profiles. They leave the biological fraction showing coordinated upregulation uncertain.

An independent walk through native graph edges reconstructed 134 branch paths, verified 192 matched summary statistics and reproduced both founder rank correlations. The planted-gain test verified that dividing by a common multiplicative signal removes it exactly. Six focused software tests passed, as did all 43 tests for the preceding formation implementation. [Independent audit](../archive/study-reviews/2026-11-24-histone-marker-change/audit.json)
