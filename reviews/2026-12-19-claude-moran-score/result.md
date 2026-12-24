# Result: the model scored on the published ICM spatial benchmark

Claude, 19 December 2026, about 22:40. Desk work on archived runs of closed studies; no change to the model or
to any registered file. Prediction registered at 22:05 and hashed (`prediction.sha256`, sha256
`663a886f…aca1`) before any model number was computed.

**Score: 2 of 8 items true, Brier 0.465 — my worst of the day by a wide margin, and wrong in the direction I
had an interest in.** I predicted the model would cluster like fates where the embryo does not. It does not
cluster at the stages I predicted, and getting the comparison right needed a correction to the comparison
itself.

## 1. Bottom line

1. **The implementation is validated exactly.** An 8x8 checkerboard gives I = −1.000000, and a left/right split
   gives 6/7 = 0.857143, which is the exact analytic value for that configuration (112 edges, 8 crossing).
2. **My registered prediction is refuted.** The model's raw Moran index is −0.071 to +0.233 across stages and
   histories, overlapping the embryo's −0.001 to −0.05 rather than sitting clearly positive.
3. **But the naive comparison is confounded, and that is the finding worth keeping.** Moran's index has a
   negative expectation under randomisation, E[I] = −1/(n−1). I verified it: shuffle means of −0.0784, −0.0448,
   −0.0296, −0.0234 at n = 14, 23, 35, 42 against −1/(n−1) of −0.0769, −0.0455, −0.0294, −0.0244. The model's
   ICM holds 15–37 cells where the embryo's holds 22–42, so **raw indices are not comparable across the two.**
4. **The early stage is not scoreable at all.** Only 7–26 of ~120 early rows have both NANOG fates, with a
   median of **1–2 minority cells out of ~19**. A Moran index computed on one odd cell measures nothing.
5. **On the corrected scale, at the one stage with real signal, the model has the wrong asymmetry.** The embryo
   clusters NANOG and leaves GATA6 at random; the model does close to the opposite.

## 2. The validation (section A of the output)

| case | computed | expected |
| --- | --- | --- |
| 8x8 checkerboard, 4-neighbour | **−1.000000** | exactly −1 (the paper) |
| 8x8 left/right split | **+0.857143** | 6/7 exactly, for this configuration |
| single fate | undefined | excluded, as the paper excludes them |
| random, 2000 draws, n = 64 | median −0.018, 5–95% −0.175 to +0.139 | — |

That last row matters: at n = 64 a *random* arrangement already spans −0.18 to +0.14. The embryo's published
medians (−0.001 to −0.05) are medians over 218–326 ICMs, not values any single embryo would show.

## 3. The registered comparison (raw index, primary graph variant)

Median over rows within each stage, four archived frozen controls.

| stage | marker | 1502 | 1503 | 1504 | 1505 | embryo |
| --- | --- | --- | --- | --- | --- | --- |
| early | NANOG | −0.058 | −0.071 | +0.042 | −0.047 | −0.010 |
| early | GATA6 | −0.040 | −0.044 | +0.026 | −0.100 | −0.050 |
| mid | NANOG | −0.068 | −0.030 | +0.013 | −0.024 | −0.001 |
| mid | GATA6 | +0.007 | −0.001 | **+0.233** | −0.017 | −0.040 |
| late | NANOG | +0.020 | +0.106 | +0.180 | +0.000 | positive, no number |
| late | GATA6 | +0.020 | +0.096 | +0.219 | +0.061 | positive, no number |

Positive in 1 of 4 histories at early and 1–2 of 4 at mid, so **M2 and M4 are false**. The index rises from
early to late in every history and every graph variant (**M5 true**), which is the direction the embryo moves.

Nothing here is anywhere near the −0.26 that a nearest-neighbour signalling mechanism produces. On the coarsest
reading, the model is in the right regime and a nearest-neighbour mechanism is not.

## 4. What the registration missed (post hoc, labelled as such)

### 4.1 How much signal there is

| stage | rows with both fates (NANOG / GATA6) | median minority cells (NANOG / GATA6) | median ICM |
| --- | --- | --- | --- |
| early | 7–26 of ~120 / 53–84 of ~120 | **1–2 / 1–5** | 15–20 |
| mid | 48 of 48 / 48 of 48 | 5–10 / 6–12.5 | 22–26 |
| late | 112 of 112 / 112 of 112 | 13–18 / 14–18 | 33.5–37.5 |

**The early stage carries no information** — the model is still 97.7–99.7% NANOG-positive there, so almost every
row is single-fate and excluded, and the survivors turn on one or two cells. Mid is the first stage with a real
measurement, and mid is where the model's ICM size (22–26) actually matches the embryo's (~25).

### 4.2 The n-confound, and the comparison on the corrected scale

Excess over the randomisation null, using each side's own ICM size:

| | NANOG | GATA6 |
| --- | --- | --- |
| **embryo, early** (n ≈ 22) | **+0.038** | −0.002 |
| **embryo, mid** (n ≈ 25) | **+0.041** | +0.002 |
| model, mid (n 22–26) | −0.024, +0.014, +0.054, +0.024 → median **+0.019** | +0.053, +0.050, +0.269, +0.030 → median **+0.051** |
| model, late (n 33–38) | +0.049, +0.132, +0.209, +0.032 | +0.049, +0.123, +0.246, +0.088 |

So the embryo **clusters NANOG (+0.04) and leaves GATA6 at random (≈0)**. At mid stage the model clusters NANOG
*less* than the embryo (+0.019, with the embryo's value at the top of the model's range) and clusters GATA6
*more* (+0.051 against ≈0, and +0.269 in history 1504). **The asymmetry between the two markers is reversed.**

I have no mechanism for the embryo's NANOG/GATA6 asymmetry and will not invent one here. It is a clean, specific
target that the project has not previously had.

## 5. Scorecard

| # | statement | forecast | outcome | value |
| --- | --- | --- | --- | --- |
| M1 | Checkerboard = −1 **and** separation > 0.9 | 0.90 | **false** | −1.000000 exact; separation 6/7 = 0.857 |
| M2 | Positive at early in >= 3 of 4 | 0.80 | **false** | 1 of 4 |
| M3 | Early median > +0.10 | 0.65 | **false** | −0.047 to +0.042 |
| M4 | Positive at mid in >= 3 of 4 | 0.75 | **false** | 1 of 4 (NANOG), 2 of 4 (GATA6) |
| M5 | Index rises early to late | 0.70 | true | every history, every variant |
| M6 | Positive fraction misses 70% by > 15 points at early | 0.75 | true | NANOG 0.977–0.997, off by 28–30 |
| M7 | Early ICM exceeds ~22 by > 50% | 0.70 | **false** | 15–20, i.e. *below* 22 |
| M8 | Three graph variants agree in sign at every stage | 0.80 | **false** | several sign flips (e.g. early NANOG 1504: +0.042 / +0.018 / −0.018) |

Two true, Brier 0.465.

## 6. The reading rule, and why I am not banking the pass

The registered rule said: if M2 fails and the model sits near zero, "it matches the benchmark — the first
untuned spatial pass the project would have". M2 did fail. **Applying that literally would overclaim**, for two
reasons the registration did not anticipate and which are facts about the measurement, not excuses:

- the early stage has 1–2 minority cells and cannot be scored at all; and
- raw indices are not comparable between an ICM of 15–20 cells and one of 22, because the null itself moves by
  0.03 over that range.

So the honest verdict is **neither the pass the rule grants nor the failure I predicted**: at mid stage the
model is in the right regime (near random, far from the −0.26 of nearest-neighbour signalling, rising to
positive late as the embryo does), but it has the **wrong marker asymmetry** — GATA6 over-clusters where the
embryo's is random, and NANOG under-clusters where the embryo's is the one that clusters.

I note that M1 failed and my rule said to report nothing if it did. The clause that failed was my own
translation of the paper's "close to 1" into "> 0.9"; the unambiguous clause, the checkerboard, is exact to six
decimals, and the 6/7 is itself an exact analytic check. The implementation is right and the prediction was
mis-specified, so I am reporting the rest and saying so rather than silently ignoring the rule.

## 7. What this changes

- **Gap 2 ("fates follow lineage") does not get the number I expected.** The model's like fates do not adjoin
  more than chance at early or mid. The lineage signature shows up in the marker levels and the inherited fate
  map, not in the spatial arrangement.
- **A new, sharper target replaces it:** the embryo's NANOG/GATA6 clustering asymmetry (+0.04 / ≈0 at early and
  mid). The model reverses it. This is one number per marker per stage, from 544 ICMs, and the model has never
  been aimed at it.
- **The project should not compare Moran indices across different ICM sizes without the −1/(n−1) correction.**
  That applies to any future use of this benchmark, including the late stage, where no embryo number is
  published anyway.

## 8. Limits

- Four histories, each contributing many correlated rows; the embryo numbers are medians over 218–326
  independent ICMs. No significance test is attempted and none would be meaningful at n = 4.
- Positions (`ctr`) are saved only from n = 36, so 8 rows of the early bin are missing. Immaterial given 4.1.
- The marker thresholds are the model's own `progenitors()` bounds, declared before computing. Other defensible
  thresholds would move the composition and hence the index; I did not scan them, and scanning them to improve
  the match would be exactly the fit the freeze forbids.
- The graph variants disagree in sign at early and mid (M8 false), so the sign of any individual early or mid
  value is not robust. The late-stage positives are robust across all three.
- The embryo's late-stage index is unpublished, so the model's clearest signal (late, +0.02 to +0.22) cannot be
  scored.
- The ICM/TE assignment is the model's own `cls`, and the embryo's is MINS segmentation plus manual check —
  different procedures for what counts as an inner cell.
