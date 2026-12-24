# The moving outer edge accounts for the extra inward shift in September e1

From hour 3 to hour 4, the enclosed cavity’s center moved inward by **17.43% of the embryo radius**. Its measured growth accounted for 10.95% under the original sphere calculation. The outer edge also moved inward by **6.98%**. Adding the two predicts **17.93%** and leaves a signed residual of **−0.51%**. The original 6.47% discrepancy therefore falls by 92% in absolute magnitude. The small overshoot is sensitive to how the edge is defined.

## How the result changes over the hour

All entries are percentages of the embryo-equivalent radius. Positive displacements point inward. Each row uses the same 3 h starting point. The residual is observed displacement minus the displacement predicted using the measured edge.

| Interval | Observed centroid shift | Growth alone | Outer-edge motion | Growth plus edge | Residual |
|---|---:|---:|---:|---:|---:|
| 3 to 3.5 h | 7.55 | 7.34 | 1.04 | 8.38 | −0.82 |
| 3 to 4 h | 17.43 | 10.95 | 6.98 | 17.93 | −0.51 |

The moving-edge calculation accounts for the hour-end discrepancy. It slightly worsens the original calculation at the intermediate frame, where growth alone was within 0.22% of the observed shift. The apparent edge moved inward mainly during the second half-hour.

## Why the small remainder changes sign

The previous comparison uses the full radius of a volume-matched sphere. The outer edge in the image is measured at the 99th percentile of the cavity voxel positions along the radial axis to reduce sensitivity to a single voxel. For a uniform sphere, this percentile lies at **0.8822 of its radius** from its center. Using that same percentile for the sphere gives a growth contribution of 9.66%. Together with the unchanged 6.98% edge motion, this predicts 16.64%, leaving **+0.79%** inward. The size of the small remainder is interpretable here. Its direction depends on the edge convention.

| Segmentation threshold | Original fixed-edge residual at 4 h | Moving-edge residual using full spherical radius | Moving-edge residual with percentiles matched |
|---|---:|---:|---:|
| 1.5 | +5.72% | −1.49% | −0.18% |
| 1.8 (primary) | +6.47% | −0.51% | +0.79% |
| 2.1 | +6.69% | −0.33% | +0.97% |

On the primary masks the radial direction rotated 5.86° between hours 3 and 4. Keeping the axis fixed at its starting direction and scoring the centroid along that axis left +0.04% with the full-radius rule and +1.33% with matched 99th percentiles. Across the three thresholds, both axes and the matched 95th percentile, 99th percentile and outermost voxel definitions, the largest absolute endpoint residual was **1.83%**. The earlier rounded-lens starting-size bounds at the primary threshold left a residual between −0.57% and −0.38% with the measured edge translation. None approached the pre-existing 10% descriptive margin.

## What the calculation tests

Let $e_t$ be the centroid position along the selected outward axis, $b_t$ the measured outer-edge position, and $s_t$ the volume-equivalent cavity radius. Each is divided by the embryo-equivalent radius measured at that same time. The observed inward shift since hour 3 is $e_0-e_t$. The growth-plus-edge prediction is

$$
(s_t-s_0) + (b_0-b_t).
$$

For the percentile-matched check, multiply the first term by the spherical coordinate of that percentile in units of radius. The signed remainder is exactly the change in the observed edge-to-centroid span minus the modeled growth of that span. The initial offset between the measured edge and spherical tip cancels. Nothing was fitted to the final position.

This is a geometric accounting of **one cavity in one exposed calibration embryo**. Expansion and motion of the visible fluid boundary suffice to reproduce most of the measured displacement. The edge and centroid come from the same mask. These data cannot identify why the edge moved, establish that a particular membrane patch moved, or demonstrate active migration. The test used only the three previously read e1 stacks. The next embryo remained unopened.

[Locked comparison](protocol.md) · [Frame positions and source fingerprints](results.json) · [All displacement scores](scores.csv) · [Numerical and synthetic checks](verification.json) · [Original fixed-edge comparison](../2026-12-04-enclosed-cavity-growth/assessment.md)

To reproduce with the project scientific Python environment, run `python measure.py` and then `python verify.py` in this directory. Both spatial registrations reproduced the original pocket track at every threshold. The independent edge-to-centroid calculation agreed with all 12 primary and percentile-matched scores to within 4 × 10⁻¹⁶ embryo radii. All 12 synthetic sphere controls passed.
