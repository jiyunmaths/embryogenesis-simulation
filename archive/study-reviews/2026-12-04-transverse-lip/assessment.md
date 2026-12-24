# Does transverse refinement stabilize the four outer wall forces?

**4/4** signed wall reactions changed by less than 5% on both successive refinements. On the finest mesh **4/4** direct stress estimates agreed with their corresponding wall reaction within 5%. **4/4 passed both requirements.** The stress trace itself changed by less than 5% twice on 4/4 patches.

![Successive changes and estimator differences for four patches](four_patches.png)

## Signed forces on the same physical surfaces

The positive sign denotes an outward force on the wall. An attonewton (aN) is 10⁻¹⁸ N. The two change columns divide the signed change in reaction by the magnitude of the preceding reaction. The mismatch column is absolute and uses the final reaction magnitude.

| Patch | Base reaction (aN) | R1 reaction (aN) | R2 reaction (aN) | Base to R1 | R1 to R2 | R2 stress trace (aN) | R2 mismatch |
|---|---:|---:|---:|---:|---:|---:|---:|
| left floor | +176.788 | +180.656 | +181.395 | +2.188% | +0.409% | +181.391 | 0.002% |
| left roof | +176.787 | +180.656 | +181.395 | +2.188% | +0.409% | +182.822 | 0.787% |
| right floor | -165.174 | -168.230 | -168.723 | -1.850% | -0.293% | -169.973 | 0.741% |
| right roof | -165.174 | -168.230 | -168.723 | -1.850% | -0.293% | -168.903 | 0.106% |

## What was refined and checked

| Mesh | Tetrahedra | Largest width span | Largest depth span | Boundary faces per target | Flow under 1 Pa (µm³/s) |
|---|---:|---:|---:|---:|---:|
| base | 303,823 | 1.0000 | 0.1667 | 33 | 1.284307e-12 |
| R1 | 317,929 | 0.5000 | 0.0833 | 55 | 1.284561e-12 |
| R2 | 380,457 | 0.2500 | 0.0417 | 97 | 1.288556e-12 |

The width and depth fractions refer to local cross-sections of the triangular wedges. Their maxima were halved on each update. All old vertices stayed fixed and the complete channel remained in the solve. Relative to the starting flow, the finest estimate changed by +0.33%. The worst discrepancy between the two ends and 48 interior cuts was 4.78e-06% over the three meshes.

All four physical areas, centroids and normals matched their parent triangles. The unit-pressure reaction test passed on every patch. The second calculation of stress from the stored velocities and pressures reproduced the original trace integrals to 3.3e-16 relative difference. That check verifies quadrature and arithmetic only.

The earlier joint refinement started on the original 16,776-element triangulation of the same polyhedron. Its finest outer-edge reactions were +141.22 aN on the left floor and -128.25 aN on the right floor, with matching roof values at this precision. The final reactions here differ in magnitude by 28.4–31.6% of those earlier estimates. This cross-mesh diagnostic falls outside the present two-change rule.

## Scope

These scores apply to four outer-edge triangles on a single stationary polyhedron. They do not establish pointwise wall stress, the behavior of the other twelve patches, or whether the moving junction closes. The optional 8-width/48-depth subdivision exceeded the 650,000-tetrahedron ceiling during mesh construction. No value from that mesh enters either test.

[Registered test](protocol.md) · [Definitions and reproduction](method.md) · [Per-mesh forces and solver checks](summary.json) · [Independent geometry and stress audit](independent_audit.json)
