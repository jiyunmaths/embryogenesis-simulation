# DRAFT: peeling to release, remaining arms (v3; superseded by registration)

**Registered on 20 November 2026**, after Codex's v2-corrected runs finished
and all 66 of its pins were rechecked unchanged. The protocol is
[centroid_remesh_release_v3_protocol.json](centroid_remesh_release_v3_protocol.json),
with pins in `centroid-remesh-release-v3/registration_pins.json` on data4. The
forecast below was fixed unchanged. Nothing has been run. This file is kept as
the pre-registration draft.

**Status, 20 November 2026.** This draft first targeted
`docs/centroid_remesh_release_v2_protocol.json`. Codex registered that file
for `centroid-remesh-release-v2-corrected`: F4 (t ≤ 32) and F24 (t ≤ 4) with
the loop-state remap. Those runs are in progress, so F4 is dropped from this
draft.

The remaining arms, F12 to t = 8 and F2 to t = 64, form a separate study. It
would use its own protocol file, `docs/centroid_remesh_release_v3_protocol.json`,
run through `benchmarks/centroid_remesh_release_v3.py`. That wrapper points the
unchanged, Codex-pinned v2 runner at the v3 file; the runner itself is not
edited.

The draft is not registered and nothing has been run. Register only after
Codex's v2-corrected runs have finished and their pins have been rechecked.

## Runner

The runner is `benchmarks/centroid_remesh_release_v2.py`. I wrote it and
Codex extended it. It copies the shared loop with one hook: the loop state is
remapped at the top of each iteration, before the step, classification,
refinement and bisection. Codex added three things:

- a stop, labelled unresolved, if a remap flips the bond force from positive
  to nonpositive;
- reuse of the positive refined chain, so the same substeps are not
  integrated twice;
- progress checkpoints.

**Pre-registration checks** (scratch, run with the runner before Codex's
edits, compared only with existing outputs):

| Check | Result |
|---|---|
| A: remeshing off, F24 dt 1/1024 to t = 0.25, against centroid-load-release-v1 | all 257 rows bitwise identical |
| B: remeshing on, F12 dt 1/1024 to t = 4, against centroid-remesh-release-v1 | all 4097 rows bitwise identical, 6 remaps |
| C: remeshing on, F24 dt 1/1024 to t = 1.25, against centroid-remesh-release-v1 | identical through t = 0.9697, the first remap that v1 discarded; then 1 remap applied during near-release refinement, minimum patch quality 0.5998, energy residual 2.6e-7, remap jumps ≤ 3.2e-14 |

**Disclosure about check C.** It also produced a scratch release at
t = 1.00944, against 1.01053 in v1. That is an unregistered outcome on an arm
Codex later registered in v2-corrected. It ran before that registration
(16:21 start; registration 16:22:59), with the runner before Codex's edits.
It is not part of any registered result.

## Arms

| F | Clocks | Horizon | Wall per path | centroid-remesh-release-v1 status |
|---:|---|---:|---:|---|
| 12 | 1/1024, 1/2048 | 8 | 1800 s | completes t = 4 with bond force 1.10, falling about 1.8 per unit time; peeling accelerating |
| 2 | 1/512, 1/1024 | 64 | 4800 s | completes t = 32 with bond force 5.2; steady peeling (excess load velocity about 0.0146) |

**Primary endpoint: release.** The open phase after release is reported but
not gated for completion, because rim vertices bunch up there (a known limit).

## Gates

- **Prefix reproduction:** each path matches its centroid-remesh-release-v1
  counterpart to 1e-12, through the step before the first near-release
  interval that contains an applied remap.
- **Remap jumps:** at every applied remap, |energy jump| ≤ 1e-12·max(1,|E|),
  |load jump| ≤ 1e-13, relative volume jump ≤ 1e-13, no inverted triangle,
  and |bond-force jump| ≤ 0.01. This adopts the reaction-jump rule from
  Codex's v2-corrected protocol.
- **Unresolved events:** a remap-induced sign change is reported as
  unresolved, not as a release.
- **The fix is operative:** any path with a near-release interval and patch
  quality below 0.6 must log at least one remap applied during a near-release
  interval.
- **Energy, volume, KKT, embedding and clock agreement:** as in v1.

## Registration block (draft)

```json
{
  "version": "centroid-remesh-release-v3",
  "remesh_policy": {"trigger": 0.6, "where": "loop state at the top of every iteration, before step, classification, refinement and bisection; never inside a step", "accept": "no inverted patch triangle and minimum patch quality improves", "reaction_jump": "|jump| <= 0.01; a remap-induced sign change stops as unresolved"},
  "cases": [
    {"load": 12.0, "clocks": [1024, 2048], "horizon": 8.0, "wall": 1800.0, "parent": "centroid-remesh-release-v1/F12"},
    {"load": 2.0, "clocks": [512, 1024], "horizon": 64.0, "wall": 4800.0, "parent": "centroid-remesh-release-v1/F2"}
  ]
}
```

## Draft forecast (to be fixed at registration)

| Item | p |
|---|---:|
| Prefix, remap-jump and fix-operative gates pass on all paths | 0.90 |
| F12 released within t = 8 on both clocks | 0.75 |
| If F12 released: release time in [4.2, 5.5] | 0.55 |
| F2 released within t = 64 | 0.50 |
| Every released arm releases with 8A − F < 0 | 0.90 |
| Every released arm has shape speed at release ≥ 0.5 × plateau-start speed | 0.85 |
| No path stops on a guard while still bonded | 0.70 |
| No remap-induced sign change | 0.90 |
| Energy gates pass on all paths | 0.75 |
| Release yes/no and release times agree across clocks | 0.80 |

**Risk.** F2 must peel down to an area of about 0.2 before release. At that
size the free triangles at the rim become slivers, so the whole-mesh guard
(0.15) may fire first.

**Cost:** the F2 path at 1/1024 alone is about 65,000 steps, roughly 40–60
minutes. Run it only when Codex's jobs are finished, to avoid competing for
CPU.

**Dimensional note**, following Codex's correction to the earlier
assessments: 8A is a force (the normal gap derivative of the cohesive energy
at zero gap), while 0.8 is an energy per area. They must not be compared
directly. Both opening and peeling release the same 0.8 per unit area. The
difference is that normal opening must first overcome a peak cohesive stress
of 8 over the whole contact at once, while peeling does its work at the
contact edge.
