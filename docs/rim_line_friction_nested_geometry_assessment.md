# Nested-geometry diagnostic: static checks pass; time screen fails

The exact-facet subdivision test shows that **additional mesh degrees of freedom have a strong instantaneous effect even when the represented surface and both cell volumes are unchanged**. Neither of its moving panels passed all preregistered numerical gates, so the study does not establish how much of the original 16-to-32 moving-response discrepancy comes from geometry rather than from discretization. The older failed spatial gate remains open.

The [protocol](rim_line_friction_nested_geometry_protocol.md) splits every triangle of the saved 16-sector faceted surface into four coplanar triangles, sharing midpoint vertices across both cells and their interface. It retains the original energy, two volume constraints, mobility and fixed, **uncalibrated** friction length 0.20. The exact nested surface and independent 32-sector mesh are different approximations; changing between them also changes triangulation, degrees of freedom, metric and initial volumes. The nested moving comparison therefore provides a path-dependent diagnostic, not a unique attribution to physical geometry.

## Static test

Both shape and control pass the registered geometric, energy, volume, gradient-pullback, total-friction-metric, force and dissipation-order checks. The [independent static audit](../archive/study-reviews/2026-11-15-rim-nested-geometry/static-independent-audit.json) reconstructed the two cases and their full saved forces, velocities, metrics and constrained projections; maximum reported field difference was below 9.6e-15.

| Case | Original coarse dissipation | Same fine metric, coarse-representable velocities | All fine velocities |
| --- | ---: | ---: | ---: |
| Control | 0.003308 | 0.004942 | 1.938002 |
| Shape | 0.007128 | 0.009280 | 1.934833 |

The middle and right columns use **the same refined geometry, energy forces, volume constraints and fine metric**. Their difference isolates the effect of allowing the additional instantaneous fine-mesh velocity directions for this faceted fixture. Comparing the coarse and middle columns also changes the friction quadrature. These static observations do not establish moving-response convergence, and they do not calibrate any embryonic parameter.

## First moving panel

All four nested paths reached the intended horizon and passed their individual sampled-frame geometry, volume, energy and energy-accounting checks. But both requested `1/512` paths backtracked: they included `1/1024` steps, overlapping the finer paths' accepted timesteps. Their energy-loss time differences also exceeded the registered `1e-6` bound. The original registered comparison is **unresolved**. The [independent audit](../archive/study-reviews/2026-11-15-rim-nested-geometry/moving-independent-audit.json) reconstructed the frames and reproduced these failed clock checks; a passed audit means the findings were verified, not that the scientific gates passed.

## Separately registered timestep follow-up

The [follow-up protocol](rim_line_friction_nested_clock_protocol.md) was registered after observing the clock failure. It reuses the independently audited `1/1024` paths and runs the same nested starts at `1/2048`; it is a targeted numerical repair, not a blinded independent confirmation. The newly requested steps were all accepted as requested. The matched shape response changed by only 0.0205% of the smaller magnitude, passing that response-relative screen. However, the changes in fractional energy loss were **1.359e-6** and **1.344e-6** for control and shape respectively, exceeding the unchanged `1e-6` bound. Thus the overall follow-up also **fails**. The [independent follow-up audit](../archive/study-reviews/2026-11-15-rim-nested-geometry/rim-nested-clock-independent-20261115.json) reconstructed the new frames, verified matched starts and distinct clocks, and reproduced both failed energy gates.

The following values are descriptive and **not qualified for attribution**:

| Reference | Shape-minus-control contact-area response |
| --- | ---: |
| Original 16-sector, `1/1024` | −5.8683e-5 |
| Exact nested 16-sector, `1/2048` | −9.2596e-5 |
| Independently generated 32-sector, `1/1024` | −9.1516e-5 |

The nested-minus-coarse increment is −3.3913e-5; independent32-minus-nested is +1.0799e-6. These add to the observed −3.2833e-5 difference between the original independently generated meshes. This arithmetic is path dependent; the references have different starting surfaces and volumes and the nested clock differs from the reference clocks. The failed energy screen prevents using these increments as a qualified scientific decomposition.

The first launch's failed clocks and the separately registered failed energy check are retained. Before any chemistry–mechanics coupling, a possible next numerical step is a **separately registered finer-time audit** on these same starting meshes, with unchanged thresholds, to determine whether energy-loss differences fall below the existing limit. A pass would qualify only the narrow time comparison; the independent-mesh spatial gate, calibration, changing-contact mechanics, transport and division gates would remain open.

Static and moving records are stored on the designated data4 drive in `output/benchmarks/rim-line-friction-nested-static-v2`, `rim-line-friction-nested-moving-v1` and `rim-line-friction-nested-clock-v1`. The earlier static `v1` attempt is retained: after it ran, prelaunch review identified two omissions in moving-stage provenance and floor checks, and the corrected source was pinned for static `v2` before the moving tests. Their result SHA-256 values are respectively `9ef3993a810d4782d92b28858f2e96c0046f38eb70355baf29e3ea00551ed5e8`, `530c969cf66ee7b72ae75ceb54ea21717e69014b353807e3e9d02f8326e4fa21`, and `ecd73c39008e241a0d8967b759a9a60e14f28a9df0d96795bab8527cd72d8aad`.
