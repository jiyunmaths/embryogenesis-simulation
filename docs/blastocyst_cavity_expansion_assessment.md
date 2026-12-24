# How much inward movement follows from cavity expansion?

In **all four previously imaged embryos with a detected peak of at least 15 pL**, a sphere growing inward from its measured starting position estimated the cavity center more accurately than a center that stayed at the same relative position. Direct measurements of the fluid edges also showed preferential inward expansion. In three embryos the outer edge moved by less than 0.10 embryo radii. In November e2 both edges of the largest detected pocket shifted inward across the two readings. Subsequent tracking showed that different pockets were largest at those times. These comparisons explain why a large centroid shift can accompany inflation even when the outward-facing side barely moves. Each of the four measurements uses the center of the **visible** tissue. [Registered comparison](../archive/study-reviews/2026-12-02-cavity-observability/expansion_protocol.md)

The four-embryo comparison below uses the largest detected region at each time. Tracking individual pockets subsequently supported the fixed-tip estimate on uninterrupted e1 and e4 segments. There are missing detections in e1 and changes of measured leader in e2 and e4. [Same-pocket follow-up](blastocyst_same_pocket_hydraulics_assessment.md)

## A geometric benchmark with no fitted parameters

At each measured time we know the segmented cavity volume, its centroid and the visible tissue volume. Let $r$ and $R$ be the cavity and tissue volume-equivalent radii and let $e$ be their centroid separation divided by $R$. In a spherical cavity on one side of the embryo, the outer tip lies at $e+r/R$. Holding that tip at its initial normalized position gives

$$
\widehat{e}(t)=\left|e(0)+\frac{r(0)}{R(0)}-\frac{r(t)}{R(t)}\right|.
$$

Here $0$ denotes the first detection ≥1 pL. The benchmark uses the **measured** volume at each later frame. It asks whether the displacement follows from the amount of growth. It cannot predict the amount of fluid pumped, the growth schedule, or an active force. The reference calculation holds eccentricity fixed at its onset value. We scored mean absolute error over all measurable post-onset frames through maximum detected volume, including contractions within that window. We compared models within each embryo. The endpoint eccentricities had already been studied when we registered this comparison. [Per-frame values and source checks](../archive/study-reviews/2026-12-02-cavity-observability/results.json)

| Embryo | Post-onset readings | Measured shift | Predicted shift from growth | Mean error, growth / fixed center | Inner / outer edge shift |
|---|---:|---:|---:|---:|---:|
| November e1 | 4 | −0.292 | −0.347 | 0.043 / 0.189 | −0.741 / +0.002 |
| November e2 | 8 | −0.381 | −0.280 | 0.072 / 0.170 | −0.576 / −0.169 |
| November e4 | 7 | −0.386 | −0.320 | 0.047 / 0.229 | −0.672 / −0.097 |
| Bevilacqua Fig. 8b | 17 | −0.418 | −0.501 | 0.054 / 0.262 | −0.833 / +0.031 |
| September e1, fully covered early interval | 2 | −0.174 | −0.110 | 0.033 / 0.125 | −0.262 / −0.070 |

All distances are expressed in tissue-equivalent radii. Minus signs indicate inward movement. The separate September comparison retains the ten early frames verified clear on all six faces. Its peak was only 9.31 pL, so it supplies an early control and is excluded from the four-embryo count. The November series use the audited microscope-position assignments. [November registration audit](blastocyst_november_continuity_assessment.md) · [Independent 46-hour movie assessment](blastocyst_full_depth_mouse_assessment.md)

![Paired changes in the cavity centroid and the two sides of the measured fluid pocket](../archive/study-reviews/2026-12-02-cavity-observability/cavity_expansion.png)

The shaded band spans ±0.10 radii. The starred September series is the early control. To measure edges we projected the segmented fluid onto the radial direction of its centroid in each frame. The 1st and 99th percentiles locate the inner and outer edges while reducing the influence of isolated voxels. Repeating with the minimum and maximum projected voxels gave the same classification in all five series. These positions describe a moving fluid boundary and can change with tissue growth or rotation. They do not track individual membrane patches. When two pockets are present the scoring follows whichever is largest.

**November e2 is the informative exception.** For the largest pocket at each visit, the outer edge moved inward by 0.169 radii (0.121 using the extreme voxel), while the inner edge moved inward by 0.576 radii. Growth alone underestimated the centroid shift by 0.101 radii. A subsequent track of both pockets showed that the smaller pocket overtook the earlier leader. This changes the interpretation of the endpoints because the two edge measurements refer to different locations. [Pocket tracking in November e2](blastocyst_e2_pocket_tracking_assessment.md)

Three of the four late trajectories are from one acquisition series and every late trajectory has incomplete tissue coverage. Volumes and positions also come from the same segmentations. The comparison is retrospective and conditional on those measurements.

## Can another public movie test whole-embryo movement?

We checked field F001 of the CD9-labelled Mashiko collection before downloading a time series. The public ZIP directory lists **29,580 images at 493 times**. At every time C1 has 51 planes and C2 has only nine, with 2 µm spacing. In 18 prespecified images we verified the channel, section, acquisition spacing and ZIP CRC. Although the field name includes CD9-EGFP, C1 records 561 nm excitation and shows fluorescent nuclei. C2 reports wavelength zero and shows transmitted-light morphology. Its first and last focal planes are only **16 µm apart**. At the final time point the four embryos in the field remain visible at both ends. A full-volume fluorescent membrane channel is absent from the deposited field. It supplies **no whole-embryo cavity trajectory** for this test. The other fields were not screened. [Dataset 12382](https://ssbd.riken.jp/database/dataset/12382/) · [Mashiko et al.](https://www.nature.com/articles/s41598-022-13646-8) · [Registered screen](../archive/study-reviews/2026-12-02-cavity-observability/protocol.md) · [Image planes and channel comparison](../archive/study-reviews/2026-12-02-cavity-observability/ssbd_channel_check.png)

## Verification and reproduction

The assay remeasured the primary lumen volume and eccentricity from the original 3D images at all ten onset/peak readouts. Its separate readback recalculated each prediction, trajectory error and edge classification. The commands below assume the existing November, September and Bevilacqua archives remain in the project benchmarks directory. The download step retrieves the last 8 MiB of the F001 ZIP and the 18 individual TIFFs.

~~~bash
study=/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-ssbd284-coverage-v1
scripts=archive/study-reviews/2026-12-02-cavity-observability
python "$scripts/fetch.py" "$study"
PYTHONPATH=. python "$scripts/score.py" --out "$study" --zip-tail "$study/field-directory.zip.tail"
python "$scripts/verify.py"
~~~

[Measurement code](../archive/study-reviews/2026-12-02-cavity-observability/score.py) · [Independent score reconstruction](../archive/study-reviews/2026-12-02-cavity-observability/verify.py)
