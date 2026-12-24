# Graded rim subdivision: static assessment

The [post-result protocol](rim_graded_subdivision_protocol.md) tested five
face-preserving subdivision fractions on each of the two saved, stopped
high-tension meshes. This is an exploratory fixed-contact test, not a
mechanical trajectory, detachment, or evidence about embryos.

**Neither endpoint met the quality gate.** The selected fraction, 0.2, leaves
the minimum quality at 0.0500000004 for both clocks; the target was 0.055
with at least 0.005 improvement. The 0.025 and 0.05 fractions actually lower
minimum quality to approximately 0.0114 and 0.0233; 0.1 yields about 0.0491,
and 0.4 also leaves the original minimum. Choosing a different fraction from
this declared set therefore does not unblock the calculation.

Both original endpoints and both selected meshes pass the sampled exact
intersection and oriented closed-shell checks. The largest relative volume
change was 2.13e-16; each signed energy jump was -3.55e-15, relative
1.40e-16. The interface remained unchanged, and 96 vertices were inserted
per endpoint. All input and source pins were unchanged. The sampled check is
not continuous-time collision or positive-clearance evidence. The placement
check compares the inserted coordinates with the defining edge interpolation;
it is not an independent surface-distance estimate.

The limiting face is a child of an original sliver with two rim vertices.
Its edge-split points have the same interpolation fraction, leaving the outer
child geometrically similar to the parent. Its minimum angle and quality are
thus unchanged in exact arithmetic. This explains the failure of this
specific face-preserving subdivision family; it does not rule out coordinated
retriangulation across parent-face boundaries or bounded vertex relocation.
Because the quality gate fails, no continuation was launched. The next
candidate should allow a controlled change of the piecewise-linear surface,
and independently bound the resulting surface displacement, energy jump,
volume error and intersections before a moving trajectory.

An initial execution aborted while printing a NumPy boolean after saving one
candidate, before writing a complete report. The corrected second attempt is
separate and retained; no input trajectory was overwritten. Five tests cover
closed shells, surface area, volume and invalid fractions.

- [Implementation](../benchmarks/rim_graded_subdivision.py) and
  [tests](../tests/test_rim_graded_subdivision.py).
- [Complete report and candidate meshes](../archive/study-launches/2026-11-15-rim-graded-subdivision-v2/).
- Report SHA-256: `1955e120c715605317717e81189498b4d1bd56ec8750214c6164ea3ac318bed0`.
