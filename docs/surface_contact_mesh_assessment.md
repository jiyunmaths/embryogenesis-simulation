# The 2× doublet candidate passes Cartesian mesh refinement

All **four refined-grid paths, two timestep pairs, four matched-mesh comparisons
and four saved-endpoint CPU/GPU checks pass** the
[registered test](surface_contact_mesh.md). The candidate retains separate cell
interiors, meets the stationarity threshold and recovers the imposed elliptical
distortion on both tested meshes. The refined perturbed and unperturbed paths
also pass both time-matched restoration comparisons.

This closes the bounded mesh-robustness check for the supplied doublet. It does
not establish a formal convergence order, general stability, experimental
calibration or spontaneous shape symmetry breaking.

## What changes with the mesh?

Spacing decreases from 0.014 to 0.0105, increasing the grid from 90 × 90 × 120
to 120 × 120 × 160. Physical domain, interface width, coefficients, target
volume, initial analytic construction and observation times are unchanged.
The unperturbed refined endpoint at the finer timestep has mean cap angle
137.78423 degrees and separation / target radius 1.2280364; the corresponding
coarse-mesh values were 137.75125 degrees and 1.2279503.

The table reports the largest discrepancies across both preparations, both
timesteps and all eleven saved samples in the late window [27,30].

| Mesh comparison | Maximum discrepancy | Registered limit |
| --- | ---: | ---: |
| Mean measured cap-angle proxy | 0.033021 degrees | 3 degrees |
| Centre separation / target radius | 0.00008614 | 0.03 |
| Relative volume | 0.000003849 (0.000385%) | 0.005 (0.5%) |
| Phase field | 0.003622 | 0.03 |
| Transverse ellipticity | 1.862e-9 | 0.005 |

Phase differences use trilinear interpolation of refined values onto coarse
voxel centers, without fitting or extrapolation. This is not an amount-
conserving transfer; volumes are compared independently on their native grids.
The field discrepancy includes interpolation error. Two meshes and fixed
interface width support bounded agreement, not a measured order of convergence
or a sharp-interface limit.

## Stationarity and recovery survive refinement

All four refined paths retain one connected high-phase core per cell with no
core overlap. The minimum core fraction is 19.318% of target volume, exceeding
the 5% gate. The largest late-window projected rate is **1.7472e-5**, below the
1e-4 stationarity threshold.

The perturbed preparations start at ellipticity 0.15272. Their maximum over
the entire late window is **2.5451e-8**, and their final value is approximately
4.76e-9. Late-window contraction exceeds 99.99998%. Perturbed and unperturbed
refined fields differ by at most 3.458e-7, their separation / radius by 2.114e-7,
and their mean angles by 4.156e-5 degrees. Endpoint angle spread across the
eight measured azimuths is about 0.138 degrees; negligible quadrupole alone does
not establish perfect rotational symmetry.

The earlier 1× baseline also recovered this distortion, although it failed
stationarity within the fixed horizon. No new baseline was run here. Recovery
is therefore not attributed uniquely to stronger free-surface tension.

## Numerical checks and provenance

The largest paired-timestep phase discrepancy is 3.685e-8, and the largest
paired angle discrepancy is 4.428e-6 degrees. All four saved-endpoint eight-step
GPU/NumPy comparisons pass with maximum phase discrepancy 3.33e-16; reconstructed
GPU continuations match exactly. These are short reference checks, not complete
CPU trajectory replays.

Sampled maximum volume error is 0.7558% against 5%; boundary occupancy is
1.0111e-10 against 1e-8; simplex discrepancy is 3.33e-16 against 1e-12.
Fractions remain nonnegative and sampled energy checks pass. These statements
refer to samples every 0.3 time units, not continuous-time extrema.

All paths and the automatic audit finished on **7 November 2026 at 22:59:35
EST**, after **811.68 seconds (13 minutes 32 seconds)**. There are no failure
records or report-recovery adapters. The study stores approximately 1.17 GB
under `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/surface-contact-mesh-20261108`.
Thirty-seven focused tests and all four actual-grid GPU preflight probes passed
before launch. There are **zero new developmental histories**; meshes, clocks
and deterministic preparations are technical comparisons.

A fresh read-only audit reloaded every refined late field, reconstructed its
observations and repeated all comparisons. It reproduced the saved assessment
exactly except for the review timestamp in **74.46 seconds**. All **60 pinned
inputs** and the consumed saved-artifact hashes verified. No source, threshold,
field or original report was modified; no simulation was rerun.

Evidence: [saved audit](../archive/study-reviews/2026-11-08-surface-contact-mesh/review.json),
[status](../archive/study-reviews/2026-11-08-surface-contact-mesh/status.json),
[source manifest](../archive/study-reviews/2026-11-08-surface-contact-mesh/source_manifest.json),
[fresh reproduction record](../archive/study-reviews/2026-11-08-surface-contact-mesh/verification.json),
[GPU qualification](../archive/study-runs/2026-11-08-surface-contact-mesh/qualification.json).

## Decision

Close this bounded refinement as a pass. The tested compact, stationary
configuration and its recovery do not depend materially on choosing the coarser
of these two grids. Do not automatically add more meshes or extend the baseline.

Next, calibrate the prototype's tension ratios and measured geometry against a
specified experimental target, keeping species, stage and angle conventions
explicit. Contact-area and transport calibration must follow before integrating
this different interface representation into developmental simulations. The
prototype still lacks chemistry, polarity, division and fluid pressure. Its
supplied pair axis and relaxation toward greater symmetry are not an emergent
embryonic axis. No production-backend promotion or new simulation follows from
this review alone.
