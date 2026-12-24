# Unseen four-cell mechanics preparation: revised criteria pass

The [registered panel](free_four_cell_unseen.md) completed all six paths and
passes its declared revised criteria. A separate structural reader reproduces
that decision, verifies every case and timestep pair, checks saved arrays and
all registered source pins, and finds no integrity issues. The producer took
446.20 seconds on four single-thread workers. These paths comprise **one
engineered, fixed-topology four-cell preparation** at three mesh sizes and two
timesteps; they are not six developmental histories.

The preparation uses $q=\gamma_{\rm contact}/(2\gamma_{\rm medium})=0.5$ (a contact-to-free
tension ratio of 1.0), a 120° reference Young angle and an initial distortion
different from the earlier q = 0.6 panel.
The same area-gradient mechanics and volume constraints evolve to model time
180. No chemistry, external experiment, contact creation or loss, division,
or new biological history is included.

## Results

| Refined mesh | Late quadratic rim residual (limit) | Late remaining speed / L (limit 1e-4) | Original raw rim residual (limit) | Original full speed / L |
| --- | ---: | ---: | ---: | ---: |
| 6 | 0.31894 (0.40) | 3.41e-6 | 0.48620 (0.40) | 6.42e-5 |
| 9 | 0.09019 (0.25) | 4.71e-6 | 0.32014 (0.25) | 2.44e-4 |
| 12 | 0.03780 (0.18) | 4.04e-6 | 0.22416 (0.18) | 3.73e-4 |

The revised quadratic rim and remaining-speed criteria pass on both clocks at
all meshes; quadratic residual decreases with refinement. The original raw
rim criterion fails on all six paths, and original full speed fails for both
clocks at meshes 9 and 12. Those original outcomes remain recorded and are not
retroactively passed.

Every retained case gate, all three paired-clock comparisons and every
registered mesh comparison pass, including the fitted-angle trend that failed
previously. The refined endpoint fitted Young-angle error decreases from
0.02710 to 0.00896 radians between meshes 6 and 12. Actual mean-step ratios
are 2.00, 1.97 and 2.00, above the registered 1.5 minimum. Energy falls over
the full window in all cases; the producer's stepwise energy, mesh-work and
volume checks pass. The largest reported relative volume error is 2.0e-13
against 1e-10. The producer's saved-frame check finds zero nonlocal
intersections across all 721 frames per path. A later independent reader
flags 18 pairs across 10 saved frames. As explained below, a separate exact
calculation finds that those pairs intersect only at their shared vertex in
the stored coordinates.

## Separate timestep comparison of surfaces

The producer treats vertex-position comparisons as diagnostic and does not
apply the parent study's independent surface-position audit. To address that
gap without changing the frozen panel decision, a separate comparison was
prepared while the paths were running, before completed-case outcomes were
available. It uses the parent's independent surface reader on all 721 saved
frames, aligning cell centroids and comparing each free and shared patch with
symmetric area-quadrature RMS distance. The parent thresholds below are
**supplementary comparators**, not additional unseen-panel gates.

| Mesh | Maximum paired surface RMS / L | Endpoint RMS / L | Prior maximum / endpoint comparators |
| --- | ---: | ---: | ---: |
| 6 | 6.39e-5 | 3.79e-7 | 0.005 / 0.002 |
| 9 | 2.20e-5 | 1.41e-7 | 0.005 / 0.002 |
| 12 | 1.55e-5 | 7.76e-8 | 0.005 / 0.002 |

All three paired surfaces meet both prior comparators. For context, the
mesh-12 maximum indexed-vertex RMS is 0.005119 L; it is a diagnostic sensitive
to differing mesh parameterizations, while the sampled surface RMS is much
smaller. A sampled area-weighted RMS comparison does not bound the maximum
pointwise distance between surfaces.

## Interpretation and limits

This is positive prospective evidence for the **registered revised
observables on a new fixed-topology preparation**. It does not establish that
all original failures were solely measurement artifacts. In particular,
projecting away instantaneous tangential velocity is a shape-speed proxy;
finite-mesh tangential movement can still change the represented surface and
energy. The separate nearest-facet redistribution candidate remains rejected.

The supplementary aggregate reader checks the complete six-case/three-pair
coverage, receipts, clocks, raw-array hashes, reported gate decisions and
all 15 source/input pins. It explicitly closes a producer decision-code
weakness: the producer records completion but does not directly include it
in every per-case pass expression, and `all([])` would accept an empty pair
list. The actual output has six complete, error-free cases and all three
declared pairs. Five manufactured guards test these failure modes.

## Supplemental literal mechanics and collision review

A post-result independent reader reconstructed sampled mechanics for all
six paths and audited all 32 accepted mesh representation maps. Its input pins
remained unchanged. The largest endpoint reconstruction discrepancy among its
reported components was 5.59e-16, and the largest sampled observation
discrepancy was 7.46e-14 in the reported units. All six independent mesh-work
checks passed; their relative physical work-budget defects range from 0.0014
to 0.0048. This accounting relies on archived internal-step dissipation:
internal-step vertex states were not saved and cannot be independently
reconstructed. The reader preserves the original raw-rim and full-speed
failures, and does not independently recompute the new quadratic-rim criterion.

The independent floating-point collision reader fails `all_sampled_embedded`
for mesh-9 refined and both mesh-12 paths: it flags 18 triangle pairs across
10 sampled frames. These are real failures of that reader, not removed from
its report. All 18 pairs share a vertex, and each has a nonshared vertex
within the floating reader's plane-distance tolerance of the other triangle's
plane. A separate
post-result implementation uses exact integer and rational arithmetic on the
stored IEEE coordinates to intersect the triangles' plane cuts: all 18 meet
only at their common vertex, with no unresolved flagged examples. The
registered producer's exact predicate also reports no nonlocal intersection
for those pairs. The exact-pair certificate addresses these specific flags;
it is not a new independent exhaustive collision search and does not bound
clearance or prove stability under small coordinate perturbations. Its five
analytic tests include actual crossing, legal vertex and edge contact,
disjoint, and unresolved coplanar cases.

The frozen panel decision remains unchanged. Collision checks apply at saved
frames, not continuously between them. More
preparations, contact creation/loss, general moving-surface convergence,
calibration, cytokinesis and fresh-zygote development remain unqualified.

The next mechanical prerequisite is contact creation and loss in a free,
curved multicell tissue, coupled to conservative chemical exchange and
explicit gap handling. The separately qualified confined power-partition
bridge already tests these events with planar faces and prescribed loading;
it does not qualify a free curved tissue. Physical division then needs its
own topology and amount-conservation audit.

## Evidence

- [Frozen method and protocol](free_four_cell_unseen.md).
- [Review registration and tools](../archive/study-launches/2026-11-15-free-four-cell-unseen/).
- Data root: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-unseen-v1/`.
- Producer result SHA-256: `632c2e2be56646a9d672dd098cdf7b6509c602e9b19f30554fe24595c4402aaf`.
- Structural review SHA-256: `59eec5d51de05b9ca86a8809ee8b311b918a67b02433a8f29ab2fe91c78dc7dd`.
- Surface comparison SHA-256: `89a9dab1fd59037d3cbeb91801bd6cddfe84327ae32a7295ecd610ee568f5593`.
- Literal audit receipt SHA-256: `abb592bd9fbbc5d397f9a89a3b2a2796923e8267fa4336852468e628b809ff7f`.
- Exact flagged-pair certificate SHA-256: `1ebd605ca8587bb725417e46bffb98d6ce0189306645efa08ed76eaec0f7af7e`.
