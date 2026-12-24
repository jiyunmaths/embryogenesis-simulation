# How much of an enclosed cavity’s inward shift follows from growth?

In one previously exposed calibration embryo, **the same cavity moved farther inward than its measured growth predicted**. Its center shifted inward by **17.43% of the embryo radius** between hours 3 and 4. A sphere growing against a fixed outer tip predicted **10.95%**. The remaining **6.47%** was below the prespecified **10%** margin for a substantial excess. Both the direction and the below-margin verdict survived the entire starting-radius bracket at all three image thresholds.

![Three sections of the same enclosed pocket and the measured and predicted radial positions](tracked_cavity.png)

Each image shows the section with the largest area of the tracked cavity at that time. Green marks the detector outline. Volumes, centroids and edge positions were measured in 3D. The lines connect the three measured times. Hours are elapsed acquisition time.

## What was observed

Only the three already exposed September e1 stacks at 3.0, 3.5 and 4.0 h were read. The cortex cleared all six faces at each time. The pocket had mutually unique overlap on both consecutive steps with and without registering to the embryo center. Across all thresholds and both registrations, at least 84.3% of the smaller mask overlapped and the minimum intersection over union was 0.261. The gates were 30% and 0.10. The previously reported spherical endpoint for this embryo was known. Tracking the same pocket and testing sensitivity to the starting lens were new. The independent evaluation embryo was not opened.

| Primary segmentation | 3.0 h | 3.5 h | 4.0 h |
|---|---:|---:|---:|
| Cavity volume (pL) | 2.19 | 6.01 | 9.31 |
| Tissue-equivalent radius (µm) | 41.02 | 41.83 | 42.66 |
| Measured distance from embryo center / radius | 0.7694 | 0.6938 | 0.5951 |
| Distance predicted from volume / radius | 0.7694 | 0.6960 | 0.6598 |
| Extra inward shift / radius | 0 | 0.0022 | 0.0647 |

During the first half-hour the size of the excess was near zero and its sign depended on the image threshold. Most of the endpoint excess appeared during the second half-hour. By 4 h the inner edge had shifted inward by 0.262 radii and the outer edge by 0.070 radii, measured at the 1st and 99th percentiles along the centroid’s current radial direction. The outer edge itself moved, which helps explain why holding it fixed underestimates the centroid shift. These edges do not track individual wall patches.

## Does the unobserved starting size matter?

We treated the starting footprint radius as unknown from 1.50 to 2.40 µm. The bracket covers the earlier 1.545, 1.635 and 2.357 µm [size scenarios](../2026-12-03-pocket-merger/assessment.md). We anchored every scenario at the *observed* first volume and centroid, allowed a lens-shaped seed to round as it grew, and used only tissue size and cavity volume to predict subsequent position. The ranges below cover the full continuous footprint bracket, all fixed radial orientations and three seed cap angles (45°, 60° and 90°). They are model-sensitivity bounds. They are not confidence intervals for segmentation or biological variability.

| Image threshold | Measured inward shift, % of radius | Predicted spherical shift, % | Extra inward shift at 4 h, % across rounded lenses |
|---|---:|---:|---:|
| 1.5 | 16.85 | 11.13 | 5.66–5.86 |
| 1.8 (primary) | 17.43 | 10.95 | 6.40–6.59 |
| 2.1 | 17.78 | 11.09 | 6.61–6.80 |

Bounds in the last column are rounded outward. Starting footprint has little influence on this comparison because the cavity is already visible and much larger than the candidate seeds when the prediction begins. This conclusion does not extend to the timing of early pocket growth or fusion. The model uses the volume measured at each time and cannot forecast when growth occurs.

## Calculation and verification

Let $a$ be the seed footprint radius, $\theta$ its cap angle, and $h=a\tan(\theta/2)$ its half-depth. Growth adds a layer of thickness $u$ around a symmetric two-cap lens. Its volume is

$$
V(u)=\frac{\pi h(3a^2+h^2)}{3}+2\pi(a^2+h^2)u+
\big[4\pi h+\pi a(\pi-2\theta)\big]u^2+\frac{4\pi}{3}u^3 .
$$

For a fixed orientation let $H$ be the seed's outward radial extent. Given the measured volume at each frame, solve for $u_t$. If the outward tip stays at its initial position in units of the embryo radius $R_t$, the predicted centroid eccentricity is

$$
\widehat e_t=\left|e_0+\frac{H+u_0}{R_0}-\frac{H+u_t}{R_t}\right|.
$$

The interior of the absolute value stayed positive throughout. The extreme orientations therefore occur at $H=h$ and $H=a$. At 90° the lens is a sphere and the starting size cancels exactly. For other angles increasing $a$ by $\delta$ nests the smaller seed inside the larger and places the larger seed within a layer of thickness $\delta$ around the smaller. Thus the fitted layer decreases by at most $\delta$, and the seed support increases by at most $\delta$. Their sum changes by at most $\delta$. We expanded the sampled envelope by $0.005(1/R_0+1/R_t)$ for a 0.01 µm radius grid. This bounds unsampled radii without assuming monotonicity of the final score.

Independent integration of cross-sections and numerical maximization of radial extent reproduced 3,276 extreme-orientation readouts within numerical precision. Another 630 off-grid radius and orientation comparisons fell inside the reported envelopes. Synthetic fixed-tip and extra-inward-shift controls passed. The spherical comparison reproduced the archived raw-image result to within $6\times10^{-16}$ embryo radii.

**Interpretation.** Growth about a relatively stationary outer region accounts for roughly 63% of the measured shift under the primary spherical comparison. The residual could include departures from the assumed cavity shape, movement of the enclosing tissue or uncertainty in where the fluorescent boundary lies. This is one embryo and one hour, with a peak below the earlier 15 pL full-size criterion. It provides a benchmark for later cavity position. It does not establish active migration, a site-selection mechanism, or a rate across embryos.

[Locked protocol](protocol.md) · [Frame measurements and overlap checks](results.json) · [Size sensitivity](sensitivity.csv) · [Independent geometry checks](verification.json)

Reproduce from this folder with the project scientific Python environment by running `python run.py` and then `python verify.py`. Both require the registered protocol hash. Only the measurement step reads the three allowed calibration stacks.
