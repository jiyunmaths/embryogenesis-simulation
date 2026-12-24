# DRAFT: peeling to release with contact-patch remeshing (superseded)

**Superseded on 20 November 2026.** This draft was registered as
[centroid_remesh_release_protocol.json](centroid_remesh_release_protocol.json)
with the forecast below fixed. It has not been run yet. This file is kept as
the pre-registration draft.

This draft has not been registered or run. The runner
`benchmarks/centroid_remesh_release.py` refuses to run until
`docs/centroid_remesh_release_protocol.json` exists. That file must list each
case with its load, clocks and horizon, and must be accompanied by pinned
hashes and a fixed forecast.

## Question

Once the interface-mesh limit is removed, does peeling continue until the
bond force reaches zero, so that the bond releases? At what contact area does
that happen, and what stops the paths next?

## Design

The model, integrator, event policy and gates are unchanged from
centroid-load-release-v1. The one addition is planar patch remapping
(trigger 0.6, regular steps only); see [interface_remesh.md](interface_remesh.md).

| F | Clocks | Horizon | Parent result (no remeshing) |
|---:|---|---:|---|
| 1 | 1/512, 1/1024 | 32 | still slowing at the guard stop, t = 22.3 |
| 2 | 1/512, 1/1024 | 32 | steady peeling, guard stop at t = 9.1 |
| 4 | 1/512, 1/1024 | 32 | steady peeling, guard stop at t = 4.4 |
| 12 | 1/1024, 1/2048 | 4 | peeling, guard stop at t = 1.56, bond force 5.9 |
| 24 | 1/1024, 1/2048 | 4 | bond force 0.49 at the guard stop, t = 0.84; trend crosses zero near t ≈ 0.99 |

**Added gates:**
- **Prefix reproduction:** up to the first remap, each path matches the parent study's path on the same clock to 1e-12.
- **Remap jumps:** at every remap, |energy jump| ≤ 1e-12·max(1, |E|), load jump ≤ 1e-13, and relative volume jump ≤ 1e-13.

**Added readouts:**
- number and times of remaps;
- bond-force jump at each remap;
- at the stop or release: contact area, rim radius, minimum quality of the free triangles touching the rim, and which guard fired.

## Draft forecast (to be fixed at registration)

| Item | p |
|---|---:|
| Prefix reproduction and remap-jump gates pass on all paths | 0.9 |
| F24 released within t = 4 on both clocks | 0.65 |
| F12 released within t = 4 | 0.25 |
| F2 or F4 released within t = 32 | 0.10 |
| At least one path goes past an area deficit of 0.6 (the parent limit was about 0.42) | 0.60 |
| On paths that stop on a guard, the next stop is the whole-mesh quality guard (free triangles at the rim), not the interface guard | 0.60 |
| F1 meets the small-load rest rule (\|qv_ex(32)\| ≤ 0.05 × plateau start) | 0.30 |
| Energy gates pass on all paths | 0.75 |

**Main risk.** The rim keeps 16 vertices. As the contact shrinks, the free
triangles touching the rim become radial slivers, so the whole-mesh guard may
fire before the bond force reaches zero, except at F24.
