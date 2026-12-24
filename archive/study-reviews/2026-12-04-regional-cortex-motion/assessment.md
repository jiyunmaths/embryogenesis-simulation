# Inward motion was unusually strong on the cavity-facing side of September e1

From hour 3 to hour 4, the cortex above the cavity moved **0.46 µm inward** relative to the embryo center. The opposite cortex moved **2.86 µm outward**. Across 96 matched cortical patches, the median was **1.49 µm outward**. Only **6/96** patches moved inward more than the cavity-facing patch. This places it in the most inward tenth of regions in this embryo. The 3.32 µm difference between the two sides exceeded the registered 2 µm imaging scale. The 1.95 µm difference from the regional median fell just below it.

![Motion on each side by interval and across all 96 reference patches](regional_motion.png)

Positive displacements denote motion toward the tissue centroid along each region’s own axis. The green diamond marks the cortex over the cavity and the orange diamond the opposite cortex. The dots are spatial samples of one embryo.

## When did the difference arise?

| Interval | Above cavity, µm | Opposite, µm | Regional median, µm | Above minus opposite, µm | Above minus median, µm | Reference patches farther inward |
|---|---:|---:|---:|---:|---:|---:|
| 3 to 3.5 h | −1.04 | −1.83 | −0.66 | +0.79 | −0.38 | 61/96 |
| 3.5 to 4 h | +1.51 | −1.03 | −0.86 | +2.54 | +2.37 | 6/96 |
| 3 to 4 h | +0.46 | −2.86 | −1.49 | +3.32 | +1.95 | 6/96 |

The above-cavity cortex initially moved outward. Its reversal during the second half-hour accounts for the full-hour result. Over the hour, 84/96 reference regions moved outward. The middle half of regional displacements ran from −2.80 to −0.46 µm and the full range was −6.54 to +1.43 µm. A descriptive check after scoring located the six patches with greater inward motion 36° to 77° from the cavity direction. The inward motion occurred elsewhere on the same hemisphere as well. The opposing patches' combined radial span **increased by 2.40 µm**, since outward motion on the opposite side exceeded the inward motion above the cavity.

## What changes when the embryo grows?

In instantaneous embryo radii over the same hour, the above-cavity cortex moved **5.59% inward**, the opposite cortex **2.67% outward**, and the reference median **0.22% inward**. Three of 96 reference regions moved farther inward in normalized units. These numbers measure shape relative to the embryo’s changing size. A region whose distance increases more slowly than the embryo radius can move outward in µm while moving inward in normalized coordinates. We used physical displacement for the primary comparison.

## What survived the checks?

We used only three previously exposed calibration stacks from September e1. Each cortical patch was sampled with a rotated or reflected copy of the cavity footprint in 3D. Opposite sides had exactly mirrored sampling. The 96 directions covered equal solid angle outside 20° around the two poles. No later cortex reading was used to choose these regions.

* Fixing directions and footprints to their hour-3 regions gave **0.48 µm inward** above the cavity, **3.02 µm outward** opposite, and a median of **1.58 µm outward**. Only 5/96 regions moved farther inward.
* Across all nine qualifying choices of registration, segmentation and sampling directions, the full-hour above-minus-opposite difference ranged from **3.32 to 3.79 µm**, and the difference from the median ranged from **1.84 to 2.17 µm**. Between 3 and 8 of the 96 reference regions moved farther inward. The lower cortex threshold of 1.75 was excluded in both registrations because the hour-4 outer mask reached the image boundary.
* Among the 18 primary controls with a similar inclination to the optical axis, one moved farther inward. Their median was **0.64 µm outward**, giving a smaller above-minus-median difference of **1.10 µm**. The magnitude relative to typical cortex depends on which orientations are compared.
* Recalculation from saved positions reproduced all interval comparisons. We reproduced the previous cavity-side displacement and halved the ray step on both poles and four reference regions in every frame. The largest change was 0.0013 µm. Synthetic stationary and translating spheres showed no spurious displacement. Uniform shrinkage moved both poles together and a local indentation ranked above all reference patches.

**Interpretation.** September e1 shows a regional asymmetry in the outer silhouette. The above-cavity patch was unusual in its direction and rank. Its absolute inward movement was small. The registered rule requiring a difference greater than 2 µm against *both* controls did not pass over the full hour. This criterion is one acquired axial step, not a confidence interval. The images cannot distinguish an active contraction confined to the cavity site from broader shape change, reorientation or other mechanics. The comparisons follow spatial regions relative to the tissue center and do not track material cortical patches. The next embryo remained unopened.

[Locked protocol](protocol.md) · [Per-region positions at all three times](regions.csv) · [All interval scores and exclusions](results.json) · [Numerical verification](verification.json) · [Previous cavity-to-cortex measurement](../2026-12-04-local-cavity-cortex/assessment.md)

With the project scientific Python environment, run `python run.py`, `python verify.py` and `python figure.py` in this directory. The measurement step verifies the original three raw-image identities, tissue coverage, tracking and the previous above-cavity readout. Verification and plotting use saved positions and synthetic data.
