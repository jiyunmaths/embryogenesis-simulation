# Sixteen-hour marker changes and first-hour ERK prediction

24 November 2026. Two retrospective tests used existing mouse embryo recordings. They answer different questions. The first follows NANOG and GATA6 reporters over time. The second uses ERK measurements to predict GATA6 staining at a later endpoint in a different set of embryos. The scoring rules and circuit limits were frozen before scoring the new comparisons. Earlier design work had inspected the circuit and some ERK contrasts. [Registered protocol](formation_and_erk_registration.md)

## How far did the two markers move in 16 hours?

Two test embryos provided 20 founders at the first scheduled frame with at least 32 tracked nuclei. All recorded descendants of each selected founder ended in the annotated inner cell mass. Each founder contributed one unit of weight, divided equally among daughters. All 20 units could be scored at entry and 16 hours. The calibration embryo, NG-2, contributed the reporter reference levels and was scored separately. No reserved movie was included. The comparison used 24 saved fixed-circuit preparations, sampled two at a time with observation noise and the same per-embryo cell counts. The circuit has 16 cells and no divisions. [Inputs and circuit references](../archive/study-launches/2026-11-24-calibrated-formation/registration.json)

Each marker was put on a scale where 0 and 1 represent its low and high reference levels. The contrast was scaled NANOG minus scaled GATA6. Movement was the absolute change in this contrast between the first and last three hourly readings, averaged over scored founder weight and then equally between embryos. An initially unresolved branch had absolute contrast below 0.5. An exit required its final contrast to reach +0.5 or −0.5. This measures the direction and size of a reporter change. Persistence after hour 16 and commitment to a lineage remain unmeasured.

| Registered comparison | Test embryos at nominal gains | Stricter circuit limit across ages 10 and 50 | Gain settings meeting comparison |
|---|---:|---:|---:|
| Lower combined starting marker level | 0.982 | Below 1.081 | 6/9 |
| Greater absolute contrast change | 0.599 | Above 0.268 | **9/9** |
| More initially unresolved weight exiting in either direction | 41.25% | Above 31.68% | 7/9 |
| More initially unresolved weight exiting toward GATA6 | 15.63% | Above 18.33% | 2/9 |

The two embryos behaved differently. In NG-5, 10 of 11 founder units began unresolved. Two units moved to the NANOG side, and zero moved to the GATA6 side. In NG-7, 8 of 9 units began unresolved. Of those, 2.5 units moved to each side. The resulting exit rates were 20.0% and 62.5%. Fractional counts arise when daughters of the same founder have different outcomes. The registered criterion for exits in both directions in each embryo failed at nominal gains. [Embryo scores and gain grid](../archive/study-reviews/2026-11-24-calibrated-formation/summary.json)

**The reproducible discrepancy is the amount of marker movement at the registered clock.** The two-embryo mean ranged from 0.479 to 0.749 across the nine reporter gain settings. Removing each embryo's mean signed shift gave movement of 0.303 in NG-5 and 0.796 in NG-7, averaging 0.550 at nominal gains. The larger of the two circuit upper references for this descriptive measure was 0.247. A common shift in brightness within each embryo therefore leaves much of the difference intact. Starting-level agreement and excess threshold crossing both depended on the gains. Two retrospectively selected embryos and a linear reporter map leave the frequency of stable identity formation open.

The clock and population also matter. At age 10 the circuit upper movement reference was 0.268 at the registered 2.3 hours per NANOG half-life, 0.501 at 0.5 hours and 0.214 at 6 hours. At the fastest clock the lowest movie gain combination falls inside the circuit reference. Including all usable nuclei gave nominal movement of 0.305 and 0.440 and exit fractions of 8.6% and 29.3%. All-nuclei coverage was 32/32 and 31.5/33 founder units. Self-scaling to terminal inner-cell-mass percentiles gave movie exits of 0% and 50%, and median circuit exits of 38% and 25% at ages 10 and 50. Using terminal non-ICM cells as the low anchor gave movie exits of 0% and 44%. That reference population exists only in the movies.

An independent backward walk from native movie nodes recovered all 190 recorded branches across the two test embryos and the calibration embryo. It verified track names, both raw reporter series, split weights, terminal ICM ancestry, and primary and sensitivity statistics. The stationary, noise-only check crossed the movement limit in 0/4,000 draws at each age. A planted split recovered the expected exits in both directions. Changing the random seed moved the four decision limits by at most 0.0075, and timestep refinement moved their interval endpoints by at most 0.0025. Five of 8,000 embryo samples at age 50 and zero at age 10 had no unresolved cells in the nominal circuit draws. The registered estimator assigns zero exit to those samples. [Independent recount and noise check](../archive/study-reviews/2026-11-24-calibrated-formation/audit.json) · [Contributions from individual founders](../archive/study-reviews/2026-11-24-calibrated-formation/founder_contributions.json)

## How many ERK readings were needed to predict later GATA6 staining?

The analysis linked 280 cells in 22 embryos to staining at minute 115. The primary endpoint was any GATA6 expression, including NANOG/GATA6 double-positive cells. ERK activity was ranked within each embryo at each frame. Duration was the time a cell spent above the median in the first 60 minutes. The full-hour average integrated the continuous rank at all 13 frames. We held out one entire embryo at a time. For a typical single reading or pair we averaged prediction loss across all 13 fixed times or all 28 fixed pairs at least 30 minutes apart. Each embryo had equal weight. [Methods and input pins](../archive/study-launches/2026-11-24-erk-reading-comparators/registration.json)

| Predictor compared with duration | Reduction in held-out log loss using duration, nats per cell | 95% paired embryo bootstrap interval |
|---|---:|---:|
| First reading (minute 0) | 0.0414 | 0.0108 to 0.0733 |
| One typical reading | 0.0203 | 0.0035 to 0.0375 |
| Two typical readings at least 30 minutes apart | 0.0152 | 0.0010 to 0.0305 |
| Minutes 0 and 60 specifically | 0.0313 | 0.0093 to 0.0564 |
| Full-hour mean rank, all 13 readings | 0.0091 | −0.0023 to 0.0211 |

Adding duration to a model that already had the mean improved log loss by 0.0074 nats, with an interval of −0.0035 to 0.0181. Thus the movies support repeated ERK measurement for predicting any later GATA6 staining. The data leave open whether cells respond specifically to the duration above a threshold. The endpoint records expression at fixation and cannot determine when it appeared.

The duration advantage over one typical reading was 0.0070 nats in 14 embryos at 32–64 cells (199 tracks) and 0.0434 in eight embryos at 64–128 cells (81 tracks). The late-minus-early difference was 0.0364, with an interval of −0.0030 to 0.0717. For **GATA6-only versus all other cells**, duration improved log loss by 0.0081 over a typical single frame, 0.0047 over a typical pair and 0.0018 over the full mean. Each interval included zero. Independently reconstructed native ranks and refitted logistic models reproduced all 32,736 held-out probabilities with a maximum absolute discrepancy of 1.64 × 10⁻⁸. [Stage, endpoint and schedule comparisons](../archive/study-reviews/2026-11-24-erk-reading-comparators/summary.json) · [Probability audit](../archive/study-reviews/2026-11-24-erk-reading-comparators/audit.json)
