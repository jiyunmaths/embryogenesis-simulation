# Sampled reaction screening on bonded deformable meshes

The [registered diagnostic](mesh_reaction_sampling_protocol.md) re-examined
the 12 independently audited fixed-bond trajectories, using no new moving
trajectory or changed mechanics. In all 1,792 intervals the endpoint and
midpoint-stage reaction samples were positive, with the smallest recorded
sample 13.7670382245 in model units. The producer classified **every interval
unresolved** because no validated continuous-trajectory enclosure exists.
This is essential: the midpoint is a numerical stage rather than a certified
point on the exact trajectory, and sampled positivity cannot exclude a root.

On matched endpoint clocks, the maximum fine-to-finer reaction difference
was 2.94e-8, below the separately registered 1e-5 numerical comparison limit.
That confirms a finite-clock observation, not an error bound or a guarantee
that an event is absent between samples.

As stress controls, the actual 16- and 32-sector starting geometries were held
fixed. At a fixed geometry the KKT reaction is affine in force; synthetic
force histories were constructed to produce a transverse crossing, an
endpoint zero, a negative dip between samples, and a grazing zero. The
sample triage marked the crossing and endpoint, while the three-sample values
of the hidden dip and grazing examples stayed positive. Additional direct
solves at quarter times exposed the dip and the grazing point. All examples
remained uncertified by the helper. These are artificial frozen-geometry
controls, not moving-cell contact events or physical predictions.

The producer's 13 analytic unit tests passed and all numerical gates passed.
An [initial independent audit](../archive/study-reviews/2026-11-16-mesh-reaction-sampling/initial-independent-audit.json)
passed 117 checks, reconstructing every flag and clock comparison from the
source arrays and independently assembling frozen-geometry KKT solves. A
subsequent [expanded independent audit](../archive/study-reviews/2026-11-16-mesh-reaction-sampling/independent-audit.json)
passed 142 checks and independently re-solved the constrained KKT system at
every saved endpoint and midpoint stage. Its maximum reaction discrepancy was
5.16e-13. The expanded audit was single-threaded but did not impose the 6 GiB
virtual-memory cap specified for the producer; no memory problem was observed.
The saved data, flags, input signatures, thresholds and controls are at
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mesh-reaction-sampling-v1/`.
The unchanged 6 GiB/one-worker guard applied.

This test implements fail-closed observational triage, not the missing
continuous reaction bound. A stronger-load moving run, continuous event
localization, deformable opening, remeshing and open-gap transport remain
unvalidated. A validated bound would need a fixed-phase state enclosure,
bounded KKT solve and rounding/error treatment; finite samples alone cannot
provide one. Any future heuristic detector must remain explicitly empirical,
with its resolution and possible hidden events reported.
