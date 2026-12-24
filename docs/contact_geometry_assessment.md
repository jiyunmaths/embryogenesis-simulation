# Curved interface reference: area and exchange pass under supplied topology

The [registered benchmark](contact_geometry.md) completes all 195 cases in
**8.17 seconds on four CPU workers**. All 180 shared/separated geometry cases
and all fifteen unknown-topology controls pass. The independent numerical audit
and all 47 focused tests pass.

**This qualifies supplied curved-interface bookkeeping, not contact discovery
from phase fields.** Cell ownership and material relationships are inputs.
The production solver and its contact estimator are unchanged.

## What was tested

Five open interface patches span a plane, spherical cap, saddle, elliptical
paraboloid and annular saddle. There are three mesh levels, three rigid poses,
and touching plus three positive vertical gaps. Shared patches have paired,
oppositely oriented cell sides; separated patches explicitly assert a medium
region. Fifteen controls have coincident meshes but no asserted material
relationship. Reference formulas/quadratures and generating shape parameters
are withheld from the candidate, which receives geometry and topology records.

| Registered check | Result |
| --- | --- |
| Supplied shared contacts | 45/45 resolve; every area within 1% |
| Supplied medium layers | 135/135 resolve with exactly zero direct-contact area |
| Unknown material relationship | 15/15 UNRESOLVED, with null area/conductance/P; exchange conversion rejected |
| Maximum area error, all levels | 0.234411% |
| Maximum area error, finest level | 0.014646% |
| Refinement sequences | 15/15 have nonincreasing error |
| Rigid-pose groups | 15/15 pass; maximum relative spread 2.855e-16 |
| Matrix exponential versus analytic transport | Maximum concentration difference 2.22e-16; relative amount error 3.47e-16 |
| Nodal-equivalence demonstration | Exactly identical sampled arrays; changed unsampled medium field |
| Operational errors | Zero |

The 1% supplied-geometry limit is the earlier explicit-face reference gate,
not a relaxation of the 5% diffuse-field extraction criterion. Three mesh
levels do not establish general moving-surface convergence. Holes and local
manifold topology are checked; global self-intersections and cell closure are
not certified. The medium-layer branch checks matched graph patches related
by a translation; it does not discover arbitrary separated surfaces.

## Curvature has a functional transport consequence

At fixed permeability and compartment volumes, exchange half-time is inversely
proportional to membrane area. Using a flat projected footprint in place of the
actual curved area therefore makes the half-time too long by A/A_projected - 1.

| Manufactured surface | Half-time bias from using projected area |
| --- | ---: |
| Flat disk | 0% |
| Spherical cap | +12.320% |
| Saddle disk | +8.522% |
| Elliptical paraboloid | +19.091% |
| Annular saddle | +9.874% |

These are consequences of the chosen synthetic geometries, not measured embryo
effect sizes or estimates of bias in every historical trajectory. No physical
permeability, length scale or time in hours is fitted. The test establishes that
curved membrane area can be measured without a global cylinder-profile fit
once the actual interface and its material relationship are available.

## Why the topology input cannot be hidden

The exact sampling construction uses a smooth bump supported between adjacent
voxel planes. It transfers cell phases into the medium while preserving the
simplex and all nodal values. At the unsampled midplane, phases change from
(0.5,0.5,0) to (0,0,1), while the sampled arrays have identical hashes.
Maximum sampled/dense simplex error is 2.22e-16.

This demonstrates ambiguity among unrestricted continuous embeddings of the
samples. It does **not** demonstrate two different states of the discrete
solver, ambiguity under a specified interpolant/profile, or real hidden films
in an embryo. The construction imposes no physical gradient, energy or minimum-
feature-size bound. A contact claim consequently needs an explicit topology,
surface-location law or validated regularity assumption; sampled values alone
do not supply that physical interpretation.

The shared/medium identifiers in this benchmark are trusted assertions. Their
presence and local geometric consistency are checked, but their external
provenance is not verified. Zero direct-contact exchange follows the asserted
medium region; it is not inferred merely because a pair of surfaces is nearby.
Extracellular signaling across that region remains a separate physical route.

## Decision and next gate

Use this mesh layer as an **independent curved-geometry reference**, alongside
the earlier supplied planar-face reference. Close the area-only validation
panel; do not extend it into another shape/mesh/fit sweep.

The next unresolved task is the **material-adjacency rule**: how cell mechanics
creates, preserves and removes a shared interface versus a medium layer. Test
that rule in a minimal contact-creation/removal case before any developmental
integration. If retaining phase fields, explicitly specify and independently
calibrate the surface-location/contact law. If adopting shared-interface
tracking, account for the extra topology maintenance. This area result alone
does not justify migrating the production mechanics.

Existing moving-material timestep, stationarity and extra-phase failures remain
open. No closed-cell mechanics, division, new developmental history, identity
claim or shape-symmetry result is added by this benchmark.

## Independent verification and reproduction

The audit imports no candidate measurement functions. It checks all four source
pins and 780 regenerated mesh-array hashes, recomputes areas with Kahan–Heron
triangle areas, and evaluates independent adaptive surface quadrature. Maximum
relative area disagreement is 2.21e-16; independent reference disagreement is
8.88e-16. All 180 unequal-volume Radau paths pass the original 1e-12 checks,
with maximum concentration discrepancy 1.53e-14 and relative amount error
1.62e-15. The ambiguity construction and the classification/coverage/refinement
outcomes are independently verified. The final audit takes 5.83 seconds and
binds the exact protocol, review and auditor hashes.

```bash
python benchmarks/contact_geometry.py prepare \
  --config docs/contact_geometry_config.json --output /path/to/new-run
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python benchmarks/contact_geometry.py run --output /path/to/new-run --workers 4
python -m pytest -q tests/test_contact_geometry.py
```

All results, source snapshots, test log, independent audit and explanatory PNG/PDF
figure are saved under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/curved-contact-geometry-v1/`.
Meshes are regenerated from pinned recipes rather than stored repeatedly.
