# What changed as pocket A drained in the last e2 burst?

**Pocket A accumulated fluid early in the burst and lost it late. Pocket B grew faster late.** These directions held at all three thresholds used to identify the pocket boundaries. With A’s water supply fixed to the preceding model, the inferred transfer from A to B increased between halves at every threshold. This weighs against progressive closure of A’s drainage path as the explanation for this five-minute event. Whether B’s external water supply slowed depends on where the pocket boundary is drawn. The observations come from one burst in one embryo. [Registered comparison](../archive/study-reviews/2026-12-02-e2-final-burst/protocol.md) · [Public source, Schliffka et al., S-BIAD1193](https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD1193)

## What the images show

The final e2 burst began at 09:35:13, one hour after the reference acquisition. Each of its 31 stacks contains 41 planes, with ten seconds between stacks. We recovered the 29 previously unmeasured stacks and linked both pockets through all 30 transitions. Every frame contained two pockets above the detection limit at all three thresholds. Consecutive matching and direct matching back to the first frame gave the same identities, both in tissue and microscope coordinates. At the primary threshold the weakest consecutive overlap, measured as intersection over union, was 0.569. The endpoint measurements reproduced the previous values. [Per-frame volumes, source identifiers and overlaps](../archive/study-reviews/2026-12-02-e2-final-burst/measurements.json)

| Primary measurement | +60 min | +62.5 min | +65 min | Rate, first half | Rate, second half |
|---|---:|---:|---:|---:|---:|
| A | 2.862 | 3.289 | 2.673 | +0.053 | −0.226 |
| B | 32.243 | 33.453 | 35.065 | +0.490 | +0.683 |
| A and B combined | 35.105 | 36.742 | 37.738 | +0.543 | +0.457 |

Volumes are in pL. The half-window rates are least-squares slopes in pL/min, using all 16 observations in each half with a free intercept. A fluctuated, reaching **3.733 pL at +62 min 40 s**. Its first-to-last change was −0.189 pL. A straight line fitted to all 31 readings had slope +0.009 pL/min, while the endpoint difference divided by five was −0.038 pL/min. The early gain and late loss explain why a single rate obscures the event. Across thresholds the first-half slopes for A ranged from +0.006 to +0.053 and the second-half slopes from −0.246 to −0.107. B grew faster in the second half at each threshold. [Window estimates, including median pairwise slopes and endpoint differences](../archive/study-reviews/2026-12-02-e2-final-burst/results.json)

![Tracked volumes of A and B and model-implied transfer and supply](../archive/study-reviews/2026-12-02-e2-final-burst/final_burst.png)

The upper panels show each volume relative to its own starting value. Lower-panel points represent one-minute slope estimates. Dashed horizontal segments represent the two half-burst estimates. Black marks the primary segmentation and the other colors give the two boundary sensitivities.

## What can be inferred about water movement?

If these two pockets exchange water only with each other and their respective external sources, their balances in pL/min obey

$$
\dot V_A=S_A-Q,\qquad \dot V_B=S_B+Q,\qquad \dot V_A+\dot V_B=S_A+S_B.
$$

Here positive $Q$ means flow from A to B. Transfer cancels in the sum. Assuming the previous surface-area law for the supply to A gives $Q=S_A-\dot V_A$ and $S_B=\dot V_A+\dot V_B-S_A$. We integrated the source and transfer laws along each measured trajectory before fitting slopes. The following are conditional rate estimates from those fits.

| Boundary threshold | A→B transfer, first half | A→B transfer, second half | B external supply, first half | B external supply, second half |
|---|---:|---:|---:|---:|
| 1.5 | −0.029 | +0.117 | 0.429 | 0.569 |
| **1.8** | **−0.030** | **+0.249** | **0.520** | **0.434** |
| 2.1 | +0.028 | +0.281 | 0.529 | 0.510 |

All rates are in pL/min. The first-to-second-half rise in inferred transfer passed the registered direction check for both ordinary and median pairwise slopes at all thresholds. Correcting for the model’s volume taper and pressure difference also gave a rise at all three. **At the primary threshold, A initially gained water faster than its modeled source could supply it.** Reproducing that gain would require reverse exchange under the assumed supply. The earlier model with a positive A-to-B pressure drop and nonnegative conductance cannot achieve that by changing the path width alone. A’s late loss is compatible with stronger effective drainage, but pressure, aperture and A’s own inflow remain unmeasured.

The primary estimate of B’s supply fell by 0.086 pL/min, about 17%. At the low threshold it **rose** by 0.140 pL/min. Both estimators reproduced this disagreement. Setting A’s assumed supply to zero or doubling it preserved the threshold-dependent direction of B’s supply and the rise in inferred transfer in the least-squares fits. The two volume traces constrain two balances for three unknown fluxes. Increasing A’s assumed supply and A-to-B transfer by the same amount while reducing B’s assumed supply by that amount preserves both volume traces. An independent pressure, channel or source measurement would discriminate between those explanations. [Sensitivity calculations](../archive/study-reviews/2026-12-02-e2-final-burst/results.json)

## Did constant reductions explain the unseen intermediate frames?

We restarted the previous hydraulic model at the measured +60 volumes. Only the already-known +65 volumes were used to fit the constant reductions, before scoring the 29 interior frames. A factor of one retains the preceding model. The two-factor fit reproduced both endpoints with **0.549 times the previous transfer law and 0.860 times B’s previous supply law**. These factors summarize this interval relative to the earlier model. [Frozen curves and receipt](../archive/study-reviews/2026-12-02-e2-final-burst/forecasts.sha256) · [Previous drainage assessment](blastocyst_e2_drainage_assessment.md)

| Frozen curve | A mean absolute error (pL) | B mean absolute error (pL) | Joint scaled RMSE |
|---|---:|---:|---:|
| Earlier model, restarted | 0.498 | 0.494 | 1.5979 |
| Reduce A–B transfer | 0.382 | 0.386 | 1.2600 |
| Reduce B supply | 0.498 | 0.224 | 1.5925 |
| Reduce both | 0.384 | 0.227 | 1.2616 |
| Straight line between endpoints | 0.383 | 0.233 | 1.2598 |

Reducing B’s supply improved the reconstruction of B. Each hydraulic curve still missed A’s mid-burst accumulation. A straight line between the same endpoints had a marginally smaller joint error than any hydraulic curve. The 29 interior readings test interpolation in this single event. They provide no independent embryo replication. [Frozen predictions](../archive/study-reviews/2026-12-02-e2-final-burst/forecasts.json) · [Interior-frame scores](../archive/study-reviews/2026-12-02-e2-final-burst/results.json)

## Reproduction

The [study directory](../archive/study-reviews/2026-12-02-e2-final-burst/) contains the protocol, scripts and compact records. From that directory, run `forecast.py` to verify the lock, `download.py` to stage missing stacks, then `measure.py`, `analyze.py`, `audit.py` and `figure.py` with the project Python environment. `recover_ranges.py` accepts frame indices for a resumable HTTPS recovery. The two previously archived endpoint stacks are reused. The other 29 raw TIFFs are in the [data4 study directory](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-e2-final-burst-v1/raw). All 31 acquisition identifiers and hashes were distinct. An independent calculation reproduced 126 slope estimates to within $5\times10^{-16}$ and all four hydraulic curves to within $1.3\times10^{-11}$ pL. The original overlap routine and an independent component-volume calculation agreed at the audited frames. Ten existing hydraulic, segmentation and Stage 5 tests passed. [Audit record](../archive/study-reviews/2026-12-02-e2-final-burst/audit.json)
