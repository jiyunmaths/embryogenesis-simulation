# Noise floor of the Saiz stage-response benchmark (calibration litters)

9 Dec 2026, desk analysis, post hoc. Data read: `prepared/calibration_embryos.json` and the calibration records
of `split.json` only. The late litters were not opened. No simulation was run for this note.

## Result

With three or four embryos per arm, a model that predicted every true litter mean exactly would still score
about 7 points of effect error on these four litters, and would pass the limit of 10 points on every error
only about one time in five. The best graded-commitment variant (w15, 7.22 points) is therefore at the noise
floor, and the benchmark cannot rank models below roughly 7 points.

| Quantity | Value |
|---|---|
| Expected effect error of a perfect model (embryos and cells resampled, 20,000 draws) | 7.3 points (5–95%: 3.2–12.2) |
| Same from standard errors of embryo means | 6.3 points |
| Probability a perfect model passes the limit on all 12 errors | 0.18 |
| w15 / s07 (graded commitment) | 7.22 / 7.95 points: 52nd / 61st percentile of a perfect model |
| Exposure-hours baseline 13.78; memory without spread 14.43 | 98th / 99th percentile |
| s15 16.12; s15n 26.04; mean of the others 23.09 | above the 99th percentile |

Standard errors of the litter means (embryo fractions, n = 3 or 4): control 0.04–0.07, treated 0.004–0.07,
effect 0.07–0.09.

## The control arm

The benchmark's epiblast fraction is EPI cells over all ICM cells, with double-positive and double-negative
cells in the denominator.

| Litter | Control fraction | EPI / (EPI + PrE) | Undecided share of control ICM cells |
|---|---|---|---|
| 041114_R5 | 0.286 | 0.403 | 0.26 (one embryo 20 of 26 cells, the others 0.03–0.04) |
| 072814_R3P | 0.419 | 0.453 | 0.05 |
| 032514_R4 | 0.400 | 0.424 | 0.03 |
| 051514_R3 | 0.509 | 0.554 | 0.04 |
| All 13 control embryos | 0.412 (mean), 0.431 (pooled cells) | 0.476 | 0.09 |

- Between-embryo spread of the control fraction is 0.117; counting noise alone at 28 ICM cells gives 0.099.
  The litters differ (chi-square p = 0.009), but mostly through the one largely undecided embryo.
- The model control (0.49–0.51) is 0.08 above the mean of the 13 embryos, about 2.5 standard errors. Among
  decided cells the embryos give 0.476, which the model matches. So the control gap is a bias of roughly 0.06–
  0.08, about half of it undecided cells that the model does not have at the end of culture. It is not the
  0.2 error the earliest litter suggested.
- In the earliest litter the w15 control error is 2.9 standard errors and the effect error 2.8; every other
  w15 error is within 1.7.

## Consequences

1. Tuning the model control towards 0.3–0.4 would fit noise. The supported targets are a decided-cell share
   near 0.48 and a few percent of cells still undecided at the end of culture (more in an occasional embryo).
2. Further gains on these four litters are not measurable. Model choice among variants at 7–8 points needs
   more embryos, which means the late litters or another dataset.
3. The model counts all 64 cells, including outer cells; embryos are scored on ICM cells only. This note does
   not address that mismatch.

## Limits

Three embryos per arm give poor variance estimates; the embryo-only bootstrap understates the spread (0.03–
0.06 against 0.04–0.07 analytic), so the two-stage figure is quoted. The perfect-model calculation treats the
observed means as the truth.
