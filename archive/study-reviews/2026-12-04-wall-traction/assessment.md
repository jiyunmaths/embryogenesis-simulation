# Normal wall forces on the same fixed t=16 slit

**No on the final two intervals.** 12/16 material patches met the strict 5% wall-reaction criterion on both refinements, from factor 6 to 8 and then to 10. No two intervals passed on every patch simultaneously.

![Patchwise relative differences and signed forces](patch_forces.png)

## What the refinements resolved

| Factor per edge | Tetrahedra | Patches below 5% since previous | Below 5% twice | Worst latest force change | Flow (µm³/s) |
|---:|---:|---:|---:|---:|---:|
| 1 | 16,776 | — | — | — | 3.00353e-13 |
| 2 | 19,452 | 10/16 | 0/16 | 5.38% | 4.43442e-13 |
| 4 | 27,804 | 12/16 | 8/16 | 7.51% | 6.75136e-13 |
| 6 | 48,252 | 12/16 | 12/16 | 7.35% | 8.85757e-13 |
| 8 | 86,556 | 12/16 | 12/16 | 6.73% | 1.09158e-12 |
| 10 | 148,476 | 12/16 | 12/16 | 6.19% | 1.29752e-12 |

On the final interval, 6/8 left-end and 6/8 right-end patches passed. The largest force change on that interval was 6.19% on the right floor outer edge patch. Upper and lower walls were scored separately. All forces use the same +0.5 and −0.5 Pa reservoir gauge.

## Can the forces drive a moving wall?

The pressure-plus-viscous trace and the constrained wall reaction agreed to within 5% on 4/16 final patches. Their largest difference was 32.0% of the corresponding wall reaction. The earlier flow-qualified axial mesh and the new finest joint mesh agreed on 8/16 wall reactions within 5% when the archived force is the denominator. On the old axial sequence itself only 4/16 forces passed from level 4 to 5, although the flow changed by just 4.935%. Its saved velocity and pressure were sufficient to recover the weak reactions. A round trip on the new factor-4 mesh reproduced the directly assembled patch forces to 7.6e-09 relative.

The new finest flow was 1.2975e-12 µm³/s, 1.0% above the earlier axial mesh’s 1.2843 × 10⁻¹² µm³/s. The two mesh sequences concentrate resolution differently. The test of consecutive updates is specific to the stated sequence. Agreement across sequences and force estimators is a stronger check.

**Decision.** Keep these patch loads out of a moving-wall closure calculation for now. A useful next comparison starts with the mesh that passed the flow test, adds transverse and through-gap resolution at the outer port edges, and checks the same signed patch reactions against an independently reconstructed wall stress. Retain the present pressure reference and patch boundaries.

## Patch-level results

![Top views of the physical triangles next to both ports](patch_map.png)

The map shows roof projections. Each number is the larger absolute change across the matched roof and floor patches and the final two refinement intervals. Green indicates a strict pass on both walls and both intervals.

Forces are in attonewtons (1 aN = 10⁻⁶ pN). A positive change moves the signed force in the outward direction. Percentage denominators are magnitudes. The two interval columns use the previous joint-mesh force, and the trace column uses the final wall reaction.

| Matched patch | Final reaction (aN) | Penultimate change | Final change | Trace minus reaction | Passed twice? |
|---|---:|---:|---:|---:|:---:|
| left floor inner edge | +4.901 | -1.40% | -1.62% | +31.96% | yes |
| left floor inner vertex | +7.377 | -0.98% | -1.16% | +0.00% | yes |
| left floor outer edge | +141.224 | -6.15% | -5.66% | +10.92% | no |
| left floor outer vertex | +6.481 | -0.23% | -0.52% | +13.93% | yes |
| left roof inner edge | +4.886 | -1.41% | -1.63% | -18.09% | yes |
| left roof inner vertex | +7.377 | -0.98% | -1.16% | +0.00% | yes |
| left roof outer edge | +141.224 | -6.15% | -5.66% | +12.41% | no |
| left roof outer vertex | +6.458 | -0.18% | -0.48% | -9.11% | yes |
| right floor inner edge | +7.756 | -0.69% | -0.85% | +11.95% | yes |
| right floor inner vertex | +7.088 | -0.98% | -1.16% | -0.00% | yes |
| right floor outer edge | -128.249 | +6.73% | +6.19% | -13.81% | no |
| right floor outer vertex | +7.950 | -1.64% | -1.73% | +7.59% | yes |
| right roof inner edge | +7.741 | -0.70% | -0.86% | -21.21% | yes |
| right roof inner vertex | +7.088 | -0.98% | -1.16% | -0.00% | yes |
| right roof outer edge | -128.249 | +6.73% | +6.19% | -11.91% | no |
| right roof outer vertex | +7.928 | -1.61% | -1.70% | -11.65% | yes |

## Numerical controls

All 16 areas, centroids and normal directions remained matched. Each patch contained 100 subtriangles on the finest mesh. All channels retained their source volume, exterior area and port areas and remained connected. Independent cuts disagreed with the end rate by at most 0.000823% over the sequence. A manufactured spatial pressure gradient gave the correct wall loads on 72 wall facets to 2.4e-15 Pa in force per unit area. A uniform 1 Pa pressure produced the expected positive force of one patch area on each wall.

The in-memory factor-8 process ended before it saved its result. Its termination signal was recorded, but its cause was not established. The matched disk-backed solve reproduced every factor-4 force within 3e-09 relative difference. Factors 8 and 10 were then completed one at a time with identical equations and meshes. The largest run used 5.66 GiB resident memory and 28.59 GiB of temporary disk storage.

[Protocol](protocol.md) · [Mesh, traction definition and reproduction](method.md) · [Per-patch numerical results](verification.json) · [Independent mesh comparison](independent_comparison.json) · [Matched patch coordinates](patches.json)
