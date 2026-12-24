# Nested geometry: finer-time comparison

The independently audited 1/2048-to-1/4096 comparison passes the registered same-mesh time gates at the unchanged tolerance. This targeted follow-up was registered after the prior comparison failed; it does not erase the earlier failures or provide a blinded confirmation. The test retains the exact same starting faceted mesh, line-friction length 0.20, fixed mechanics and 1/128 horizon. That friction length remains an uncalibrated model parameter.

| Outcome | Control | Shape | Registered limit |
| --- | ---: | ---: | ---: |
| Difference in fractional contact-area change | 2.36536e-7 | 2.46060e-7 | <= 1e-5 |
| Difference in fractional energy loss | 6.75563e-7 | 6.68170e-7 | <= 1e-6 |

The shape-minus-control response is −9.2595512e-5 at 1/2048 and −9.2585988e-5 at 1/4096, a 0.01029% difference relative to the smaller magnitude. The responses exceed the specified floor and share the same sign. Both new paths reached the endpoint using their requested steps, all steps on the two schedules were distinct, starts and connectivity were identical, and the smallest interface-triangle quality over all new and reused sampled frames was 0.730921, above 0.5. The geometry, volume, energy and energy-accounting checks pass on the audited sampled frames; they do not exclude collisions between frames.

The [protocol](rim_line_friction_nested_finer_time_protocol.md) fixed these conditions before this run. The [independent audit](../archive/study-reviews/2026-11-15-rim-nested-geometry/rim-nested-finer-time-independent-20261115.json) reconstructed saved fields and frames, checked provenance, matched starts, the clocks and quality gates, and reproduced the numerical comparison. The new result is stored in `output/benchmarks/rim-line-friction-nested-finer-time-v1` on the designated data4 drive; its `result.json` SHA-256 is `fc3dbefbf71414e9719f262bc343f8993c99902fdcf9ee6f5c4596619adfa0de`.

This qualifies only the particular short-horizon same-mesh time comparison. Earlier tests failed the energy and/or clock screens and remain documented in the [nested-geometry assessment](rim_line_friction_nested_geometry_assessment.md). The coarse 16-sector and independently generated 32-sector reference paths use 1/1024, not 1/4096, so their comparison with this nested result remains descriptive and mixed-clock. The prior independent-mesh spatial convergence gate remains failed. This test does not establish a unique geometric cause for the difference, calibrate the friction law, qualify changing contacts or transport, or support conclusions about development or cell identity.
