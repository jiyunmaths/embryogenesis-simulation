# Inward displacement of an enclosed cavity conditional on its measured growth

Registered on 4 December 2026 before the new tracking and lens calculations. This is a retrospective calibration analysis. The spherical endpoint result in September e1 was already known. Size sensitivity and continuous pocket identity in this window are the new questions.

## Acquisition and eligibility

Use only the already exposed September 200909_e1 stacks at elapsed 3.0, 3.5 and 4.0 h from the existing complete-embryo interval. Read the three first-timepoint channel-1 TIFFs and their companion metadata. Do not examine another embryo, add windows, bridge gaps, or use a visible-tissue centroid from a truncated stack. The window ends before contraction and below 15 pL. It is distinct from a test on a mature cavity. Keep the next embryo sealed.

Require the archived hash, 41 z planes, calibration and TIFF/OME time mapping, cortex below or equal to 2 at all six image faces, an enclosed component of at least 1 pL at the start and unique consecutive overlap under both raw and tissue-centered registration. Use the archived mutual overlap gates of 30% of the smaller mask and IoU of at least 0.10. Follow the initial leading component even if its rank changes. If a gate fails, record the failure for that threshold and do not claim continuous identity there. Use the previous signal thresholds 1.8 (primary), 1.5 and 2.1.

## Two growth-only comparisons

Measure cavity and whole-tissue volume, centroid separation divided by tissue-equivalent radius R, and the 1st and 99th percentiles of the cavity along its current outward radial axis. Hold the normalized outward tip fixed at the first visible frame, then predict the later centroid distance from the measured later volume. First reproduce the archived spherical comparator. The unknown microscopic radius cancels in an anchored sphere, so varying this radius alone would be an empty sensitivity test.

For the second comparator start with a symmetric two-cap lens with footprint radius a from 1.50 to 2.40 µm, cap angle 60° (also 45° and 90°), and arbitrary fixed orientation relative to the radial direction. The bracket covers the earlier 1.545, 1.635 and 2.357 µm scenarios. Neither a nor the angle was measured in this movie. Expand the seed by adding an equal distance to its surface in every direction. Invert its volume at *each* observation including the first. Use the change in outward radial extent between those shapes to predict the centroid displacement at fixed normalized tip. Do not fit the later centroid or an initial site, change the orientation in time, or assume an unobserved trajectory before 3 h.

Score inward excess as the predicted minus observed endpoint eccentricity. Positive means more inward than predicted. Retain the historical 0.10 R magnitude screen for a material excess. Report whether the sign and the magnitude decision hold throughout the bracket and across segmentation thresholds. The screen is a descriptive margin, not a significance level. Evaluate radii every 0.01 µm including both endpoints, and bound the unsampled radii using the maximum possible change between grid points. Cover all orientations at each angle via the extreme radial supports, checking that the centroid stays on the original side in the model. Report tip and inner-edge displacements, intermediate-frame results, and the embryo as the unit of evidence. No parameter selection or held-out prediction.

## Verification

Check the old spherical score and raw volume/radius readouts, predicted spherical equivalence at 90°, volume and radial support against independent numerical integrations or maximization, and synthetic fixed-tip and added-inward-motion examples. Record input hashes, frame matches, readouts and radius bounds. Artifacts may be copied to the project data drive without copying raw images.
