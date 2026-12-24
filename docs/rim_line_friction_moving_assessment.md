# Moving contact-line friction: registered screen fails one mesh gate

The finite line-friction intervention reduced the dependence of the
manufactured doublet's shape response on mesh resolution, but it **did not
pass the preregistered three-mesh response screen**. At the 16→32-sector
comparison, the change in the paired shape response was 55.9–56.0% of the
smaller response, exceeding the declared 50% bound. The 32→64 comparison
passed at 33.2–33.3%. Two mesh pairs and a short time window do not establish
continuum convergence.

The [protocol](rim_line_friction_protocol.md) compares an unperturbed cap
with a determinant-one change of shape at each mesh, with the existing
surface-energy law and full volume constraints. The sole new dynamic
parameter is the fixed line-friction length `ell=0.20` in uncalibrated model
length units. The comparison baseline `ell=0` reuses previously audited
trajectories; the starts match the new runs bit-for-bit. With
`y=(Afinal−Ainitial)/Ainitial`, the table gives `S=y_shape−y_control` for
the finer of each resolution's two genuinely distinct timestep choices.

| Rim sectors | Baseline `ell=0` | New `ell=0.20` |
| ---: | ---: | ---: |
| 16 | −8.5498e−5 | −5.8683e−5 |
| 32 | −1.7564e−4 | −9.1516e−5 |
| 64 | −3.4016e−4 | −1.2195e−4 |

For the baseline, the relative response differences were 105.4% and 93.7%
across the same adjacent pairs; both fail. All 12 new paths completed and
passed the reported per-frame numerical gates. At each mesh both paired time
comparisons passed with disjoint full accepted steps: 1/512 and 1/1024 at
16/32 sectors; 1/4096 and 1/8192 at 64. The absolute branch comparisons
passed, as did all time-response gates. Across 240 accepted new steps, the
maximum reported relative volume error was 2.00e−13, minimum triangle
quality was 0.16717, and maximum energy-budget defect divided by its
per-step tolerance was 0.6573. An [independent saved-frame audit](../archive/study-reviews/2026-11-15-rim-line-friction/rim-line-friction-moving-final-independent-20261115.json)
checked all 12 paths and 240 steps, reconstructed the line metric, forces,
geometry, energy and clocks, verified all matching baseline starts, and
reproduced the failed 16→32 and passed 32→64 gates. Its maximum force-array
error was 7.40e−14 and maximum relative volume error was 1.96e−13.

The finite-friction law changes the model's dynamics. It is not a line-tension
energy term, an experimentally fitted parameter, a biological prediction, a
contact opening law or authorization to integrate chemistry. The observed
improvement is a comparison among three distinct faceted approximations, not
proof that further refinement converges. Every accepted endpoint was screened
for intersections, but the motion between them was not certified. The older
16/32 baseline files saved states but not nodal-force arrays; those forces
can be reconstructed from their pinned equations, not retroactively claimed
as original saved data.

The [static prerequisites](rim_line_friction_static_assessment.md) were
independently audited before the moving panel. An initial moving launch was
stopped before any case completed to correct an ambiguous reporting field;
the [interrupted-attempt note](rim_line_friction_interrupted_attempt.md)
records it and the unchanged scientific thresholds. The corrected panel's
full records and per-node arrays are in
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-line-friction-moving-v2/`;
result SHA-256 `b2313194b8b994c533134b573a41ea9494ff4d17f8a0f0e6d192ff8f51803769`.
