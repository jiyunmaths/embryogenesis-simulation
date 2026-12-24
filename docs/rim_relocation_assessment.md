# Coordinated rim relocation: static assessment

The [declared proposal](rim_relocation_protocol.md) moved 48 free vertices
toward their incident rim neighbours, then corrected cell volumes without
moving the shared interface. It was applied once to each of the two saved
endpoints. The operation improves mesh quality but **fails its static gates**;
it has not been used in a moving simulation.

| Measure | Declared limit | dt = 0.01 | dt = 0.02 |
| --- | ---: | ---: | ---: |
| Minimum quality after relocation | ≥ 0.055 | 0.0554830 | 0.0554830 |
| Quality increase | ≥ 0.005 | 0.0054830 | 0.0054830 |
| Absolute relative energy jump | ≤ 0.0001 | 0.00018789 | 0.00018788 |
| Maximum vertex displacement / L | ≤ 0.06 | 0.04526 | 0.04526 |
| Maximum incident-normal displacement / L | ≤ 0.01 | 0.02139 | 0.02139 |
| Bidirectional sampled surface distance / L | ≤ 0.005 | 0.01842 | 0.01842 |

The signed energy jump is **positive**, about 0.004772 energy units; it is
mesh-operation accounting, not physical energy dissipation. Each cell's
relative volume change is at most 2.13e-16. Original and candidate meshes
pass sampled exact-intersection, closed-shell and interface-ownership checks.
The interface vertices are unchanged, and fixed rotation/translation
equivariance errors are below 6e-16 L. All parent and source pins match
before and after.

The normal-displacement and distance checks are complementary: the former
uses original incident face normals and the latter uses all vertices and face
centroids in both directions. Neither establishes continuous-surface
Hausdorff distance, positive clearance or intersection freedom between
timepoints. The two clock endpoints are matched numerical variants of one
engineered geometry, not independent tissues. These engineering tolerances
are not experimentally calibrated.

Compared with [face-preserving subdivision](rim_graded_subdivision_assessment.md),
the result shows that coordinated motion can recover the specified quality
margin, but this particular move changes the represented surface and energy
too much to qualify. No bounds were relaxed after seeing these results and no
trajectory was launched. A future method must control geometry and energy
while avoiding the small apex angle, possibly by coordinated retriangulation
across parent faces; this test does not establish that such a method exists.

- [Implementation](../benchmarks/rim_coordinated_relocation.py),
  [tests](../tests/test_rim_coordinated_relocation.py), and
  [complete saved output](../archive/study-launches/2026-11-15-rim-relocation-v1/).
- Result SHA-256: `f6b9ac4997f6f82d2183727588360d606f48dd595971f688b2b59b03a628a97c`.
