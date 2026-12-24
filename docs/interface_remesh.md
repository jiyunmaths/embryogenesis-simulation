# Contact-patch remeshing for the shared-shape doublet

Claude session, 20 November 2026.

**Why it is needed.** Both centroid-load studies stopped every loaded path on the interface quality guard (0.5) at about the same contact shrinkage, roughly 21% of the area:
- [centroid_load_release_assessment.md](centroid_load_release_assessment.md)
- [centroid_small_load_assessment.md](centroid_small_load_assessment.md)

Inspecting the guard-stopped shapes (post hoc) showed three things:
- The contact patch stays exactly planar: z = 0 to 1e-15.
- The only triangles that degrade are the 16 patch triangles with an edge on the rim. Their quality falls from 0.73 to 0.51.
- Free-surface triangles hardly change, and some improve.

The cause: the rim moves inward (radius 0.80 → 0.71) while the interior patch vertices barely move. Tangential motion of interior vertices costs drag and buys no energy.

## Method

`embryo/interface_remesh.py`, class `PlanarPatchRemesher`.

**Why moving interior vertices is free.** Interior patch vertices (patch vertices not on the rim) belong only to patch faces; this is checked at construction. Moving them within the patch plane, with the rim fixed and no triangle inverted, leaves the patch as a point set unchanged. As a result these are all exactly unchanged:
- patch area;
- both cell volumes;
- both volume moments, and therefore the centroid load;
- every free face.

Only the parameterization changes, and with it the P1 drag metric.

**Where the vertices go.** New interior positions solve a cotangent-Laplace problem in the patch plane:
- The weights come from the starting patch.
- The current rim positions are the boundary values.

On a planar mesh, cotangent weights reproduce linear functions exactly. So if the current rim is an affine image of the starting rim (scaled, rotated or sheared), the interior is restored to the same affine image of the starting interior, at the starting quality.

**Refusals.** The remesher raises an error for:
- a non-planar patch (deviation > 1e-10 × patch size);
- a free face that uses an interior vertex;
- a degenerate or mixed-orientation starting patch.

`apply_if_needed(x, trigger)` remaps only when the minimum patch quality is below `trigger`, and keeps the result only if no triangle inverts and quality improves.

**In dynamics** (draft runner `benchmarks/centroid_remesh_release.py`):
- The remap is tried at the start of each regular grid step, with trigger 0.6.
- The state is re-solved after a remap. The integrator is one-step and keeps no velocity history, so nothing else needs transferring.
- Remaps are not attempted inside near-release refinement, bisection or the post-release partial step; any remap due then is deferred to the next regular step.
- A path is identical to an unremeshed path until its first remap.

## Checks

**Unit tests:** `tests/test_interface_remesh.py`, 6 passing, on a synthetic doublet (two cones on a shared planar disk):
- exact linear precision under an affine rim map, to 1e-13;
- volumes, volume moments and patch area unchanged, to 2e-15;
- only interior vertices move;
- independent of the plane's orientation (tilted patch);
- refusal of non-planar patches and of free faces on interior vertices;
- a scaled rim is restored to the starting quality, to 1e-12.

**Static checks on saved peeled shapes:** `benchmarks/interface_remesh_static.py`, output `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/interface-remesh-static-v1/result.json`. These use the last saved snapshot of each guard-stopped path in the two centroid studies, including the F40 open phase. All gates pass:

| Snapshot | Patch quality before → after | Energy jump | Volume, load and area jump | Bond force before → after |
|---|---|---:|---|---|
| v1 F12, t = 1.5 | 0.515 → 0.712 | −7e-15 | 0 | 6.0351 → 6.0306 |
| v1 F24, t = 0.81 | 0.512 → 0.706 | 7e-15 | 0 | 0.5652 → 0.5568 |
| v1 F40 open, t = 0.5 | 0.532 → 0.703 | 2e-14 | 0 | (open) |
| small F0.5, t = 32 | 0.571 → 0.728 | 2e-14 | ≤ 2e-16 | 13.5660 → 13.5660 |
| small F1, t = 22.25 | 0.500 → 0.727 | −7e-15 | 0 | 11.7284 → 11.7283 |
| small F2, t = 9 | 0.502 → 0.725 | 2e-14 | 0 | 10.9067 → 10.9061 |
| small F4, t = 4.25 | 0.510 → 0.721 | −2e-14 | 0 | 9.8690 → 9.8675 |

- The starting patch quality is 0.732. The remap falls slightly short of it because the peeled rims are not exactly affine images of the starting rim (RMS misfit 2–7e-3).
- Interior vertices move by about 0.1. The interior had lagged the rim by about that much.
- The instantaneous bond force changes by at most 0.0085, because it includes drag cross-coupling and the drag metric changed. At rest, the bond force 8A − F does not depend on the parameterization.
- The dissipation rate drops 0.5–1.3%, since the interior no longer carries spurious tangential motion.
- Whole-mesh quality after the remap is 0.57–0.60, and the embedding audits pass.
- The zero-load continuation smoke (64 steps at dt 1/1024 from the remapped F4 shape) conserves energy to 2.1e-9 and volume to 2e-16.

**Runner smokes** (scratch only, zero load):
- An applied remap inside a step (quality 0.51 → 0.72, energy jump 2e-14) followed by 32 steps: budget 1e-9.
- The full stepping loop with a trigger above the starting quality, so the remap fires: 25 remaps applied, energy jumps ≤ 3e-14, no load or volume jump.

## Limits

- **Only the contact patch is remeshed.** The rim keeps its 16 vertices, and free-surface triangles are not touched. If peeling continues far enough, the free triangles next to the rim will stretch radially. That is the expected next limit, and it is not measured here.
- **The remap is exact only for a planar patch.** That holds by symmetry in this equal-cell shared-shape model, not for unequal cells or independent surfaces.
- **It changes the dynamics slightly.** Because the drag metric depends on the parameterization, a remeshed path is not the unremeshed path continued. The two are identical until the first remap.
- **Nothing is calibrated.** As before, friction length, mobility, tensions and cohesive depth are uncalibrated.
