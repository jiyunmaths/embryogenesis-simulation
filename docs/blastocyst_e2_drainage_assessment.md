# How fast does pocket A drain as B grows?

In the November e2 embryo, **A lost 0.157 pL/min and B gained 0.482 pL/min over the 25-minute interval containing the change of leader**. Over the following 30 minutes A's loss slowed to 0.108 pL/min while B's gain increased to 0.540 pL/min. A two-pocket model reproduced those interval rates and the observed crossover bracket when B received a greater water supply, B had lower effective tension, and the A–B channel started stronger and narrowed as A emptied. Strengthening a constant channel alone failed. This is a fitted explanation for one embryo with an unmeasured hydraulic connection. In two additional movie stacks scored after freezing the fit, both five-minute changes agreed at +35 minutes. By +65 the model overestimated both A’s drainage and B’s growth. [Registered comparison](../archive/study-reviews/2026-12-02-e2-drainage/protocol.md)

## Net rates in the images

Time zero is 08:35:13. The cells surrounding two enclosed fluid pockets were imaged in 3D. Each rate is the difference between spatially matched pocket volumes divided by elapsed time. Parentheses give the minimum and maximum rate calculated using the same threshold at both ends of each interval. They describe segmentation sensitivity. The original region-tracking records preserve the masks' spatial correspondence as the pockets exchange rank. [Source measurements](../archive/study-reviews/2026-12-02-e2-pocket-tracking/within_burst.json)

| Minutes since 08:35 | A (pL/min) | B (pL/min) | A and B combined, primary (pL/min) |
|---|---:|---:|---:|
| 0–2.5 | +0.080 (+0.070 to +0.150) | +0.190 (+0.097 to +0.235) | +0.269 |
| 2.5–5 | −0.234 (−0.248 to −0.234) | +0.317 (+0.222 to +0.397) | +0.083 |
| 5–30 | −0.157 (−0.182 to −0.125) | +0.482 (+0.394 to +0.549) | +0.325 |
| 30–60 | −0.108 (−0.123 to −0.066) | +0.540 (+0.446 to +0.604) | +0.432 |

A's net loss equaled 32% of B's net gain in the crossover interval and 20% in the next. Water could enter and leave A simultaneously. The movie measures the change in each pocket's contents and leaves the A-to-B flux unknown.

## Stronger paths

Each model used the earlier regularized pressure and surface-area-dependent water supply equations. A and B started at 10.40 and 2.73 pL. The clock remained fixed at 6.67 minutes per model unit. We tested a stronger path between A and B and, separately, an additional outlet from A to a reference-pressure compartment. In the narrowing variants the relevant conductance was proportional to A's remaining volume. We tested up to eight times the nominal conductance and up to 256 times as a wider diagnostic. A direct path starts at one times nominal in the reference case. For the separate outlet, the multiplier above one supplies the additional conductance. The width, gap and tension were not measured for e2.

The table gives the selected parameter set in each family over the wider search. Eight volume readings cover both pockets at +2.5, +5, +30 and +60 minutes. The four long-interval rates cover both pockets over +5→30 and +30→60 minutes. A joint pass requires all twelve comparisons inside their respective three-threshold bands, the first sustained crossover after +5 and by +30, and A still detectable. Fitting used only the five original time points. Multi-start searches covered bounded parameters and checked joint feasibility separately from best fit to primary volumes. [Frozen parameters, scores and predictions](../archive/study-reviews/2026-12-02-e2-drainage/predictions.json)

| Path and adjustable properties | Crossover (min) | Volume readings in band | Long rates in band |
|---|---:|---:|---:|
| Stronger A–B path alone, equal tension and baseline pumping | None | 4/8 | 0/4 |
| Constant A–B path, increased B pumping | 27.38 | 6/8 | 0/4 |
| Constant A–B path, increased B pumping and lower B tension | 19.38 | 8/8 | 1/4 |
| Narrowing A–B path, increased B pumping and lower B tension | **16.52** | **8/8** | **4/4** |
| Constant outlet from A, increased B pumping | 19.94 | 8/8 | 0/4 |
| Narrowing outlet from A, increased B pumping | 17.66 | 8/8 | 2/4 |

With identical tension and pumping, the two volumes obey interchangeable equations. At equal volumes their rates are equal, so increasing conductance alone cannot reverse their initial order. At the measured starting sizes, equal tension actually puts B at higher pressure and drives water toward A. For initial flow to go from A to B under this pressure law, B’s tension must be below 0.718 times A’s. The successful fit meets that condition. Among the asymmetric cases, all six families missed the full criterion within the eightfold conductance range. At wider bounds only the narrowing direct-path family passed. Constant drainage could match the volume snapshots and timing while getting the rates wrong. The screen does not establish uniqueness or a minimum conductance.

The passing fit started with **25.25× nominal conductance**, **5.18× baseline B pumping per area** and **B tension 0.428 times A tension**. At unchanged width, length and viscosity this starting conductance would correspond to a **147 nm slit**, above the earlier 50–100 nm comparison range. As A shrank, the path carried progressively less flow per unit pressure difference. At one hour the model gave **2.97 and 32.77 pL**, compared with **2.86 and 32.24 pL** measured. The modeled long-interval rates for A/B were −0.134/+0.419 and −0.117/+0.604 pL/min. B's late rate was near the upper segmentation limit. The fit also missed A's initial brief growth and matched only one of four short-interval rates.

In the fitted water balance, A received 2.26 pL from its own source and transferred 9.68 pL to B. B received an additional 20.35 pL from its own source. All three amounts are inferred from the model. Replaying the same parameters at the earlier 10 min/unit clock gave a crossover at +18.49 min, but B reached only 23.51 pL at one hour. The simultaneous volume and rate match therefore depends on the clock.

## Two additional five-minute measurements

We froze predicted volumes and changes before measuring the final stacks of the 09:05 and 09:35 acquisition bursts. Both pockets uniquely matched their starting masks at every threshold in both the tissue and microscope frames. The +35-minute image tests a previously unmeasured time between fitted readings. The +65-minute image tests five minutes beyond the fitted hour. Both come from the same embryo. [Frozen receipt](../archive/study-reviews/2026-12-02-e2-drainage/predictions.sha256) · [Additional images, spatial matches and scores](../archive/study-reviews/2026-12-02-e2-drainage/extra_images.json)

| Minutes after 08:35 | Pocket | Measured rate (pL/min) | Threshold range | Frozen model rate (pL/min) |
|---|---|---:|---:|---:|
| 30–35 | A | −0.142 | −0.156 to −0.074 | −0.135 |
| 30–35 | B | +0.549 | +0.457 to +0.619 | +0.529 |
| 60–65 | A | −0.038 | −0.039 to −0.018 | −0.087 |
| 60–65 | B | +0.564 | +0.564 to +0.601 | +0.705 |

At +35 the measured A/B volumes were 5.39/18.80 pL, against 5.82/17.29 predicted. At +65 they were 2.67/35.06 pL, against 2.54/36.29 predicted. All four absolute volumes lay within the segmentation ranges. Holding the preceding volumes fixed also passed all four absolute ranges, which illustrates why the measured changes matter.

The model matched **2/4** five-minute changes, both in the earlier window. The simple baseline extending the previous measured rate matched **1/4** bands and gave smaller mean absolute error on the four volume changes (**0.220 pL**, versus **0.271 pL** for the model and **1.617 pL** for persistence). The small sample and the two different comparison metrics give no consistent predictive advantage. By the last five minutes, A’s net loss supplied only about 7% of B’s net gain if one assigns all of A’s net loss to B. These adjacent-volume measurements cannot establish whether the pathway narrowed or whether additional sources or sinks changed. [Frozen comparison rules](../archive/study-reviews/2026-12-02-e2-drainage/prediction_baselines.md)

![Tracked pocket volumes and net rates compared with the frozen narrowing-channel simulation](../archive/study-reviews/2026-12-02-e2-drainage/e2_drainage.png)

The shaded interval marks the observed crossover bracket, the bars span the three segmentation thresholds, and purple diamonds mark additional images.

## Verification

Radau and BDF reproduced the classifications and crossing times. A third integration used the original pressure and pump implementation, independently counted crossings and integrated incoming water, A-to-B exchange and outlet loss. Across all 24 selected-model/clock comparisons, discrepancies were below 0.000001 pL. Eight existing regression tests passed. [Numerical audit](../archive/study-reviews/2026-12-02-e2-drainage/audit.json) · [Study code](../archive/study-reviews/2026-12-02-e2-drainage/)

### Reproduction

The [model runner](../archive/study-reviews/2026-12-02-e2-drainage/fit.py) fits the original data and writes a prediction receipt. A repeat in a clean directory gave byte-identical frozen predictions (SHA-256 `af47d9ea8aad62fa995877cde7960e6a8799cb9623834f0885d12470d4b04d51`). To reproduce without overwriting the published forecast, set `E2_DRAINAGE_OUTPUT` to a fresh directory and `E2_DRAINAGE_RAW` to the verified `raw` directory in the data4 study. From the repository root, with `PYTHONPATH=.`, run `fit.py`, `audit.py` and `score_images.py` in the study directory. The primary outputs and original images are under `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-e2-drainage-v1`.
