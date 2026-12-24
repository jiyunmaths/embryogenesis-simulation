# The gap between the cavity and the nearby outer cortex stayed about 9 µm

In the three exposed stacks of September e1, the cavity edge and the local outer cortex both moved inward during the second half-hour. From hour 3 to hour 4 the **median surface-to-surface gap changed from 9.21 to 9.27 µm**. Following the same spatial region from hour 3 gave a similar change, **9.21 to 9.34 µm**. Neither comparison resolves sustained widening. These are distances from a segmented cavity to the *outer* cortical outline across the intervening tissue. They do not measure a fluid channel or cortical layer thickness.

![Oriented sections of the single tracked cavity with local outer cortex and cavity outlines](local_cortex.png)

The three sections are aligned to the current outward direction and pass through the mean transverse position of the tip samples. The horizontal scale is physical distance outward from the plane through the embryo centroid. The quantitative measurements use the 3D masks and multiple rays through the cap.

## Which structures moved?

All positions below are relative to the tissue centroid at that frame. The percentile edge is the definition used in the preceding study. It is the point beyond which only 1% of cavity voxel centers project. It can lie progressively farther inside a growing cavity’s visible surface.

| Elapsed time | Cavity percentile edge, µm | Nearby outer cortex, µm | Cortex minus percentile edge, µm | Median paired surface gap, µm |
|---|---:|---:|---:|---:|
| 3.0 h | 38.31 | 48.16 | 9.85 | 9.21 |
| 3.5 h | 38.63 | 49.21 | 10.57 | 9.74 |
| 4.0 h | 36.87 | 47.70 | 10.84 | 9.27 |

Over the full hour, the percentile edge moved inward by **1.45 µm** and the local cortex by **0.46 µm**. This gives **0.99 µm** of apparent widening when the percentile defines the cavity edge. Measuring between the two segmented surfaces along the same rays gives only **0.06 µm** of net widening. The gap rose at the middle frame and returned close to its starting value. During the second half-hour the percentile edge and cortex moved inward by 1.77 and 1.51 µm, respectively.

The earlier **6.98%** edge shift was expressed in *instantaneous embryo radii*. Measured in those same coordinates, the cortex moved inward by **5.59%** and the percentile gap increased by **1.39%** of a radius. Thus about 80% of the earlier *normalized* shift was shared with the nearby cortex. This is not the fraction of physical displacement in micrometers. The tissue-equivalent radius itself increased from 41.02 to 42.66 µm.

## Is the apparent widening resolved?

* All 23, 63 and 97 primary cap rays at the three frames reached both segmented surfaces. All 23 rays anchored to the hour-3 region continued to cross the cavity. The change in that region's median surface gap was +0.13 µm. The median within-ray change was +0.11 µm. Rays are repeated spatial samples of the same embryo.
* Across the 12 qualifying combinations of cavity and cortex thresholds and radial direction at the original 99th percentile, widening of the percentile gap ranged from **0.81 to 1.20 µm**. The paired surface estimate ranged from **0.03 to 1.14 µm**. The six combinations using cortical threshold 1.75 were ineligible because the outer mask touched the image boundary at hour 4. They were excluded from the endpoint comparison.
* Varying the measured cap footprint across the registered checks brought the overall surface-gap range to **approximately −0.07 to +1.15 µm**. No qualifying definition reached the declared 2 µm imaging scale, one acquired axial step. This scale is a descriptive criterion. It does not supply a statistical confidence interval.
* An independent trilinear surface-intersection calculation reproduced the primary gap estimates to within 0.00041 µm. Halving the ray sampling step changed them by at most 0.00025 µm. Synthetic stationary, co-translating and widening spherical surfaces gave the expected responses. These checks address computation. Optical and segmentation uncertainties are larger.

## Interpretation

The images support coordinated motion of the visible cavity and outer tissue boundary, particularly between hours 3.5 and 4. They leave room for small changes in the intervening gap. Following a fixed region checks sensitivity to shifting the measurement footprint, but it does not identify the same membrane patch through time. These three images do not establish that cortical contraction pulled the cavity inward. Only one exposed calibration embryo was used. The next embryo remained unopened.

[Registered design](protocol.md) · [All measurements](measurements.csv) · [Interval differences](intervals.csv) · [Raw-source fingerprints and fixed-region measurements](results.json) · [Synthetic and independent verification](verification.json) · [Earlier moving-edge result](../2026-12-04-moving-cavity-edge/assessment.md)

To reproduce from the project scientific Python environment, run `python measure.py` and then `python verify.py` in this directory. Both read only the allowlisted three image stacks and their exposure-matched source metadata when loading images.
