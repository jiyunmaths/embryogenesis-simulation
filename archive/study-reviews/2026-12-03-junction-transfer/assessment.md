# Did the e2 junction predict two pockets in another embryo?

**The transferred junction forecast put the crossover too early and overestimated the growth of pocket B.** The e2 pressure waveform, junction geometry, receiving stiffness and water supply were frozen. Only the starting volumes changed. We extended the comparison in a different mouse embryo, Schliffka 201123_e4, to minute 35. Both pockets could be measured for the first five minutes. B alone could be measured in the later burst. This gives a negative test of the predicted time and an independent test of B’s longer-term rate. A’s longer-term rate and the actual time of overtaking remain unknown. [Public movies](https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD1193) · [Protocol](protocol.md) · [Frozen predictions](forecast.json) · [Receipt](receipt.json)

## Both pockets while visible

The first minute supplied the starting volumes and each pocket’s early slope. The primary 3D observation put A at 4.174 pL and B at 1.531 pL at minute 1. The model predicted B would take and keep the lead at minute **4.23**. At the newly measured minute **4.5**, A still held **4.241 pL** and B held **1.921 pL**. The model had forecast 3.293 and 3.549 pL. A still led at the previously measured minute 5. The linear forecast put overtaking at minute **9.38**. No change predicted no overtaking. The later images cannot decide between those two crossover predictions.

The table gives **mean absolute error in signed average rate from minute 1**, in pL/min. Lower is better. The short comparison uses two new observations per pocket, at minutes 2.5 and 4.5. The longer one uses three new observations at minutes 31, 33 and 35. They are repeated readings of one embryo.

| Scored observations | Frozen junction | No change | Early rates |
|---|---:|---:|---:|
| Early A | 0.231 | **0.082** | 0.250 |
| Early B | 0.404 | **0.070** | 0.078 |
| Both pockets, early average | 0.317 | **0.076** | 0.164 |
| Late A | Unmeasurable | Unmeasurable | Unmeasurable |
| Late B | 0.195 | 0.186 | **0.039** |

![Two observed pockets in the early burst and the surviving B track in the later burst, with all three frozen forecasts.](e4_transfer.png)

## What the longer window adds

B grew from 1.531 to **7.956 pL** between minutes 1 and 35, an average of **+0.189 pL/min**. The junction forecast **+0.372 pL/min** (14.193 pL), continuation of B’s early rate forecast **+0.147 pL/min** (6.532 pL), and no change gave 1.531 pL. The early-rate forecast was closer than the junction for late B under all three segmentation thresholds. At threshold 2.1 the junction beat no change for B, while linear remained closer. For the early paired observations the junction had the largest joint rate error at all three thresholds. At 2.1, only minute 2.5 retained both identities, so the early paired sensitivity has a different denominator. [Measurements and full error tables](scores.json)

At minute 30 the previous analysis found the dark region at A’s location connected to the bottom imaging plane. At the new late observations a direct spatial match from minute 5 uniquely identified B at the primary threshold, with no match for A. Translating with the visible tissue and using fixed image coordinates gave the same scores. We never used a change of volume rank to recover a lost track. Invisible A was not assigned zero. The exact crossover time and any long paired advantage are unscorable. [Direct-overlap audit](audit.json) · [Earlier clipping analysis](../../../docs/blastocyst_same_pocket_hydraulics_assessment.md)

## Interpretation

The transferred external source alone adds 11.06 pL to B over the 34-minute forecast. B’s measured gain was 6.43 pL. With that source fixed, matching B would require about 4.64 pL of net outflow or another sink over the window. The simulated junction instead added about 1.60 pL of net inflow. This water balance explains the direction of the growth error without identifying the source or destination of water in the embryo. These images constrain **net changes**, so they cannot distinguish too much flow through the junction from excess water entering B or a different pressure history. The assumed 50 Pa waveform starts at the forecast origin. It has no independently measured onset in e4. We retained it unchanged to test transfer. One embryo is enough to reject this particular timing prediction. It cannot establish performance across embryos.

## Provenance and numerical checks

The calibration used e2. The independent e4 embryo had been studied with a different model. Its existing minutes 0–5 and clipped half-hour frame informed feasibility. Only minutes 2.5, 4.5, 31, 33 and 35 were new outcomes, and the numerical forecast was sealed before they were processed. Previously measured frames supplied initialization and tracking between observations. Five new stacks were verified against both the file and companion UUIDs, 41 optical sections, physical pixel sizes and the deposited clock. Each forecast used the same observations and censoring as its baselines.

Across three threshold initializations, 96- and 192-volume BDF and 192-volume Radau differed from the reference by at most 0.000168 pL/min in the scored rates. The greatest spread in predicted crossover time was below 0.00027 min. All pocket inventories remained positive and the largest water-balance residual was below 1.24 × 10⁻⁷ pL. The audit independently reconstructed rates from absolute volume error divided by elapsed time. [Solver and predictions](forecast.py) · [Tracking and scoring](score.py)

## Independent longer-movie screen

The second embryo, Dumortier 170907_e1, has 158 time points, 26 planes, 2 µm axial spacing, 0.1032 µm lateral pixels and 600.06 seconds between time points. We screened 52 possible starting stacks at roughly 30-minute intervals from frame 0 to 153, spanning 25.5 hours. No dark object qualified as an enclosed pocket at any of the three registered thresholds. This establishes a limitation of the fixed observation rule in this movie. It says nothing about whether biological pockets were present. We checked the plane offsets and time/z labels for all 4,108 planes against the original TIFF directory. The authors’ separate growth workbook tabulates areas and area rates. Two additional five-minute WT movies in the Schliffka archive had eight z sections each and lacked lateral pixel calibration in the inspected TIFF headers. Neither the area measurements nor those headers supplied an eligible calibrated pair for this test. [Dumortier image archive](https://ressources.curie.fr/frackening/) · [Screen](curie_screen.json) · [Last eligible starting time](curie_last_start.json) · [TIFF layout](curie_layout.json)

The next useful observation is a second embryo with both pockets enclosed and identifiable in successive calibrated volumes before and after a reversal. A linked tracer or pressure measurement would additionally distinguish a change in local supply from flow between pockets.

## Reproduce

Run with the project’s scientific Python environment. The immutable e2 fit and previous e4 initialization live in the adjacent study folders. Run `forecast.py`, stage the new movie files with `stage_e4.py RAW`, then run `score.py RAW`, `audit.py RAW` and `figure.py`. New stacks on data4 use the names expected by the runner. The earlier first-minute and registration stacks remain in their original archives. Source byte hashes accompany every measurement.

For Dumortier, use 170907_e1.tif from the linked archive. Save its bytes 0–468427 as `170907_e1.header_full` and 3839049356–3839714689 as `170907_e1.ifds`. Run `tiff_layout.py RAW`, `curie.py RAW` and `last_start.py RAW`. The original TIFF ETag and exact offsets are recorded. [Data4 archive](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-junction-transfer-v1)
