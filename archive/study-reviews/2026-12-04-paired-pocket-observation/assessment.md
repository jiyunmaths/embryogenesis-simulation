# When can two pockets be tracked through a change of lead?

**0/66 conditions qualified at one-minute sampling in all four September calibration embryos.** At half-hour sampling 0/66 qualified. Each condition specifies reference footprint radius, full axial thickness, edge gap and separation direction. The first two approximate centers were supplied in the first frame only. The strongest pooled examples below describe performance on these backgrounds. Each embryo had to yield at least 11/12 exact crossings and 11/12 correctly tracked unchanged orders, with zero false crossings. No condition reached this primary threshold, so the registered lower-contrast retest was unnecessary.

![Number of correct, continuously tracked crossing intervals](crossing_map.png)

## What could actually be recovered

| Frame spacing | Direction between pockets | Radius / full depth | Edge gap / center spacing | Correct crossings in e4, e1, e2, e3 | Pooled crossings | Correct no-cross controls |
|---|---|---:|---:|---|---:|---:|
| 1 min | Side by side | 4 / 8 µm | 2 / 10 µm | 2, 2, 10, 12 of 12 each | 26/48 | 28/48 |
| 1 min | Along optical axis | 9 / 10 µm | 5 / 15 µm | 0, 4, 10, 10 of 12 each | 24/48 | 24/48 |
| 30 min | Side by side | 4 / 8 µm | 2 / 10 µm | 0, 0, 11, 12 of 12 each | 23/48 | 23/48 |
| 30 min | Along optical axis | 4 / 8 µm | 5 / 13 µm | 0, 2, 8, 9 of 12 each | 19/48 | 24/48 |

These are the highest pooled crossing counts within each direction, with correct no-cross counts as the first tie-break. The embryo order is 200907_e4, 200909_e1, 200909_e2, 200909_e3. A trajectory counted only if the same two objects were correctly identified on all six frames and the predicted change had the correct direction and exact sampling interval. Ambiguous or missing observations remained failures. An unchanged rank required two correctly tracked pockets throughout.

The panel spans radii of 1.6–12 µm, full depths of 2–14 µm, and nominal equal-size gaps of 0.5, 2 and 5 µm. The tested lens volumes at equality span 9.09–3525.91 µm³. Depth is the lens thickness along the optical axis. The initial pair midpoints sampled six central sites, approximately 33–49 µm from the first optical plane. The full grid includes only the listed combinations. No spacing between tested values has been inferred. The distance below the local tissue surface was not measured independently, so these data give no maximum tissue penetration depth.

## Where the crossings were lost

| Sampling | Known exchanges | First pair or initial rank incorrect | Subsequent identity loss | Two correct tracks, but event missed or mistimed | Exact event |
|---|---:|---:|---:|---:|---:|
| 1 min | 3,168 | 2,498 | 235 | 40 | 395 |
| 30 min | 3,168 | 2,498 | 355 | 22 | 293 |

Counting continuous tracking alone, 0/66 one-minute conditions and 0/66 half-hour conditions correctly identified both pockets on every frame in at least 11/12 trials of each type in each embryo. This descriptive count drops the rank and event requirements. The eligibility rule is unchanged.

At one-minute spacing, 2,396 known-exchange trials yielded no starting pair, 88 yielded a pair that missed at least one true pocket, and 14 had the correct pair with a wrong or ambiguous initial leader.

Among 670 crossing trials that began with two truth-matched objects and the correct measured leader, 395 yielded the exact interval. The no-cross arms produced 11 apparent exchanges in 3,168 trials. The scorer correctly tracked 471 of those 3,168 stable-order pairs. On the 24 unaltered site windows the native candidate proposal gave 4 initial pairs, 3 complete tracks and 0 windows with confirmed exchanges. Overlapping windows do not identify independent natural events. The 144 no-added and 144 single-added checks produced 0 and 0 apparent exchanges, respectively. These backgrounds have no microscopic labels.

At half-hour spacing, 2,396 known-exchange trials yielded no starting pair, 88 yielded a pair that missed at least one true pocket, and 14 had the correct pair with a wrong or ambiguous initial leader.

Among 670 crossing trials that began with two truth-matched objects and the correct measured leader, 293 yielded the exact interval. The no-cross arms produced 13 apparent exchanges in 3,168 trials. The scorer correctly tracked 327 of those 3,168 stable-order pairs. On the 24 unaltered site windows the native candidate proposal gave 4 initial pairs, 0 complete tracks and 0 windows with confirmed exchanges. Overlapping windows do not identify independent natural events. The 144 no-added and 144 single-added checks produced 0 and 0 apparent exchanges, respectively. These backgrounds have no microscopic labels.

## Unaltered calibration movies

The broader retrospective native screen covered all 62 September half-hour volumes. In 252 overlapping six-frame site windows, 51 had an initial pair, 0 had both tracks through 150 minutes and 0 yielded a confirmed rank change. The same event can fall in more than one site or starting window. No independent biological label is available for apparent pairs.

After matching the two initial centers and all six measured volume pairs, the 3 complete one-minute windows reduce to 1 distinct candidate pair.
In 200909_e1, the two objects initially measured 330 and 467 µm³, with full optical-axis spans of 10 and 12 µm across the pair and 41.9 µm between centers. The same two masks could be followed for five minutes. Independent pocket labels are unavailable.

## Measurement controls and limits

On the uniform, noiseless background, 20/66 geometry conditions passed both directions, the no-cross test and the false-call criterion with exactly the same optics and tracking. This is useful for distinguishing optical sampling from additional tissue-background and tracking limitations. It does not add any embryos. In the separate ellipsoid control the scorer recovered the interval 2–3, retained the stable order, and censored a merger, boundary loss and singleton. Increasing lateral forward-model quadrature from 2× to 6× changed the blurred signal by at most 1.29% in relative norm on the checked lenses. The sixfold integrated deficit differed from analytic lens volume by at most 0.42%.

A known optical perturbation on real chronological frames supplies a correct answer for both identities and time. Natural pockets in these movies have neither an independent mask nor a verified time of exchange. The test assumes symmetric, aligned two-cap lenses, 75% contrast, assigned optical blur, modest translation, and about a 1.44-fold volume ratio directly on either side of the event. It does not establish a performance limit for other microscopes, orientations, fusing objects, a faster reversal, or an unseeded whole-embryo search. A smaller interval than the sampling cadence was never scored.

In the favorable uniform-background control, the passing radius/depth combinations were 4/8 µm, 6/8 µm, 9/10 µm, 12/14 µm. Passing lateral gaps were 0.5, 2, 5 µm and passing axial gaps were 2, 5 µm. These are limits of this particular observation procedure on its simulated optics.

## Frozen decision

The minute-spaced test does not authorize opening another embryo for a crossover forecast. The next useful comparison would be a calibration-only revision that improves separation of dark cavities from native tissue, checked against independent frame-by-frame annotations and known crossings. Retain this version as the baseline.

[Full grid with denominators](calibration_grid.csv) · [Frozen rule and release decision](frozen_observation_rule.json) · [Pre-score registration](registration.json) · [Protocol](protocol.md) · [Descriptive diagnostic](diagnostic_protocol.md) · [Numerical results](summary.json) · [Public calibration movies](https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD1193)
