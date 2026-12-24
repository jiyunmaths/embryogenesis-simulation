# Does the blastocoel move toward the center of an independently imaged mouse embryo?

In a 46-hour movie, the distance between the cavity center and the center of the visible tissue decreased from **0.544 to 0.127 embryo radii** as the cavity expanded. The primary estimate places the cavity closer to the center than the predicted peak range of 0.15–0.55. The segmented tissue reached the right-hand image boundary in **all 34 stacks**, including the first measurable cavity and the peak. This gives one independent observation of an apparent inward shift and **zero evaluable whole-embryo trajectories out of one**. The full-coverage prediction remains open. [Registered protocol](../archive/study-reviews/2026-12-02-full-depth-mouse/protocol.md) · [Score audit](../archive/study-reviews/2026-12-02-full-depth-mouse/audit.json)

## Recording and measurement

Bevilacqua and colleagues followed a mouse embryo from the late eight-cell stage to late blastocyst with simultaneous membrane and nuclear fluorescence. The two Extended Data Fig. 8b TIFF files cover consecutive parts of the same recording. We measured all 21 early stacks and all 13 late stacks. The fluorescence headers give 0.325 µm lateral pixels and 1.5 µm optical section spacing. Stacks were acquired every 77.25 minutes in the first segment and every 92.23 minutes in the second. We retained each segment's own clock. [Primary paper, Extended Data Fig. 8 and videos 5–6](https://pmc.ncbi.nlm.nih.gov/articles/PMC10172129/) · [Public 3D stacks](https://zenodo.org/records/7525851)

The protocol kept the November biological decision and registered a segmentation procedure for the fluorescence channels in this acquisition. In each frame we located the largest enclosed, membrane-dark pocket after excluding regions containing a bright nuclear center or substantial nuclear signal. Eccentricity is the distance between the pocket and segmented tissue centroids divided by the radius of a sphere of equal tissue-envelope volume. The primary score requires the entire segmented tissue to clear all six image faces. Within eligible frames, onset is the first pocket ≥1 pL and peak is the largest pocket. At least three measurements must reach 2 pL and peak must reach 15 pL. The movement prediction requires an eccentricity decrease of at least 0.10 and a peak eccentricity from 0.15 to 0.55. [November comparison](blastocyst_november_continuity_assessment.md)

## How the calls change with the measurement

The following values use all 34 frames and the filled tissue-envelope center. The dark-pocket threshold is in units of background noise. The 2- and 4-unit settings were registered alongside the primary 3-unit setting.

| Dark threshold | First detection, frame and pL | Peak detection, frame and pL | First → peak eccentricity | Change | Both position criteria met on visible tissue? |
|---|---:|---:|---:|---:|---|
| 2 | 11 · 1.91 | 30 · 174.30 | 0.545 → 0.163 | −0.382 | Yes |
| **3 (primary)** | **10 · 3.55** | **30 · 231.94** | **0.544 → 0.127** | **−0.418** | **No** |
| 4 | 10 · 8.12 | 29 · 200.87 | 0.520 → 0.125 | −0.395 | No |

On the primary setting, the visible centroid-to-centroid distance also fell in physical units, from 23.4 to 6.7 µm. Twenty frames had a pocket ≥2 pL. Using a convex hull to estimate the tissue center produced peak eccentricities of 0.181, 0.146 and 0.207 at thresholds 2, 3 and 4 respectively. All six combinations gave an inward shift. Three of six met the exact position criteria when boundary contact was allowed. Thresholds and reference centers are sensitivity checks on one embryo. [All twelve scores, including the full-coverage analyses](../archive/study-reviews/2026-12-02-full-depth-mouse/audit.json)

## What the images establish

- **Coverage.** The segmented cross-section on the right-hand image face was about 1,619 µm² at onset and 1,606 µm² at peak. At peak a further 2,183 µm² reached the last axial plane. Across the movie the tissue mask touched the first axial plane in 7 stacks and the last axial plane in 11. The image overlays show the right-hand truncation at onset and the incomplete envelope at peak. Some late outlines also extend into diffuse fluorescence outside the embryo. Both cropping and segmentation affect the estimate of its center.
- **Cavity identification.** No pocket reached 1 pL in the first three stacks. At onset and peak the overlay follows a dark, nucleus-poor space that expands on the same side of the tissue. The first segmentation captures part of that space. At frame 33 a large cavity is still visible and the algorithm returns no enclosed pocket. A zero detection cannot be interpreted as physical collapse. The volumes in the table are the detected volumes and the timing is resolved only to the imaging cadence.
- **Interpretation.** The visible-tissue result agrees in direction with the three evaluable, partially imaged November embryos. It also shows why testing the precise prediction needs a complete reference surface. The independent movie cannot determine whether its whole-embryo peak falls below or inside the predicted band. A further acquisition should show a margin around the tissue on both lateral and axial faces at onset and during expansion, with enough temporal coverage to identify the peak. [Clipping controls](blastocyst_clipping_assessment.md)

![Measured tissue in white and detected cavity in green at the first detection, largest detection and final frame](../archive/study-reviews/2026-12-02-full-depth-mouse/cavity_coverage.png)

Red shows the membrane reporter and blue the nuclear reporter. White outlines the tissue mask, green outlines the detected cavity, and each white bar spans 20 µm. Sections pass through the detected cavity centroid or, when there is no detection, the tissue centroid. Source images from Bevilacqua et al. are available under CC BY 4.0. Sections, contrast and contours were generated for this analysis. [Source data](https://zenodo.org/records/7525851)

## Reproduction

Place the deposited `ext_data fig8.zip` in the study output directory. The runner verifies the publisher's MD5, both TIFF members' CRCs and the protocol checksum. It records per-frame measurements, six-face coverage and three-plane QC panels. The audit independently reconstructs the twelve decisions from stored rows and remeasures the first detection, peak and final frame from the TIFFs. Run from the repository root with the project Python environment.

~~~bash
PYTHONPATH=. python -m benchmarks.blastocyst_full_depth_mouse --out /path/to/study
PYTHONPATH=. python archive/study-reviews/2026-12-02-full-depth-mouse/audit.py --data /path/to/study
~~~

[Measurement code](../benchmarks/blastocyst_full_depth_mouse.py) · [Audit code](../archive/study-reviews/2026-12-02-full-depth-mouse/audit.py) · [Per-frame measurements](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-full-depth-mouse-v1/score.json)
