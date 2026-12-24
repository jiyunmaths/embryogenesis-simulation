# Peeling to release with contact-patch remeshing: assessment (centroid-remesh-release-v1)

> **Review note, 20 November:** The near-release code defect described below
> also affected remaps on the F24 path before its reported event, not only F4.
> The F24 bracket is an outcome of the defective runner and requires a
> corrected-run comparison. F4 stopped before the horizon, so its later release
> status is unresolved; the associated forecast score and Brier score should
> not be interpreted as resolved full-horizon results. Roundoff-sized geometry
> and energy jumps do not establish dynamically exact remapping because the
> drag metric changes. Preserve this original analysis while independent audit
> and a separately registered corrected comparison proceed; see the
> [results ledger](results_ledger.md).

Claude session, 20 November 2026.

- **Protocol:** [centroid_remesh_release_protocol.json](centroid_remesh_release_protocol.json).
- **Pins:** 27 files, rechecked unchanged before launch.
- **Output:** `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/centroid-remesh-release-v1/`, with one folder per load. Each path has `.json`, `.npz` and `_remesh.json` files.
- **Runs:** all 10 registered paths were run once. Nothing was changed after outcomes were seen. Sections marked *post hoc* were not registered.
- **Method:** [interface_remesh.md](interface_remesh.md).

The model is uncalibrated, and all values are in model units.

## Registered results

| F | Clocks | Stop | Released | Remaps (coarse/fine) | Smallest bonded contact area (start 1.96) | Bond force at end |
|---:|---|---|---|---|---:|---:|
| 1 | 1/512, 1/1024 | completes t = 32 | no | 2 / 2 | 1.494 | 11.04 |
| 2 | 1/512, 1/1024 | completes t = 32 | no | 5 / 5 | 0.845 | 5.20 |
| 4 | 1/512, 1/1024 | interface guard at t = 18.26 | no | 192 / 373 | 0.286 | 0.49 |
| 12 | 1/1024, 1/2048 | completes t = 4 | no | 6 / 6 | 0.748 | 1.10 |
| 24 | 1/1024, 1/2048 | released at t = 1.0105; interface guard in the open phase at t = 3.47 | yes | 582 / 1128 | 1.447 at release | 0 (open) |

**Gates:**
- **Prefix reproduction passes on every path.** Before its first remap, each path matches its parent path to 1e-12. First remaps came at t = 11.5 (F1), 5.7 (F2), 2.96 (F4), 1.11 (F12) and 0.60 (F24).
- **Remap jumps pass on every applied remap.** Energy, load and volume changes are at roundoff, and no triangle inverted. The largest bond-force jump at a remap is 0.0056.
- **Energy passes on every path.** The largest residual is 8.1e-7 (F24 coarse), and the coarse/fine ratios are 3.996–4.014.
- **Clocks agree on every load:**
  - Release yes/no and stop reason match on both clocks.
  - F24 release times differ by 2e-6.
  - End bond forces of completed paths agree to 1e-5.

**F24 release.** The release was bracketed at t = 1.01053 with F = 24, contact area 1.447 and 8A − F = −12.43. The shape speed at release was 0.154, against 0.161 at the plateau start. The release came from peeling under steady flow, not after relaxation.

**F1 small-load rest rule:** not met. The excess load velocity at t = 32 is 0.209 of its plateau-start value, against the 0.05 required.

## Why the two guard stops happened (post hoc)

### F4: a runner design flaw

- From t = 17.30 the bond force was below the near-release margin of 1.0. Every one of the 977 remaining steps went through near-release refinement and came out refined positive.
- My registered runner remaps inside the regular step. Refinement re-integrates from the loop's own un-remapped state. So every remap after t = 17.3 was computed and then discarded. The log shows a remap each step at quality 0.50 → 0.71, but none took effect.
- The patch degraded from the trigger value (0.6) to the guard (0.5) without correction.
- At the stop the bond force was 0.49 and falling at about 0.55 per unit time. A crude straight-line extrapolation crosses zero near t ≈ 19.
- So the registered "no release" for F4 is a property of the runner. It says nothing about peeling.

### F24 open phase: rim vertices bunch up

- After release, the shared shape keeps stretching (this is the known shared-shape open-phase behaviour), and the patch shrinks to area 0.12.
- The 16 rim vertices slide unevenly along the contact line. Their angular spacing goes from a uniform 0.39 to between 0.23 and 0.64.
- A remap of the interior cannot fix triangles on an uneven rim, so remaps stopped helping (0.500 → 0.501).
- This is the next mesh limit, and it needs the rim vertices redistributed along the contact line. Unlike the planar interior remap, that would not be exact, because it changes the free surface.

## Peeling trends (post hoc)

Excess load velocity is relative to the small-load F0 path on the same clock, for F ≤ 4.

| F | Excess load velocity over time | Contact area | Bond force |
|---:|---|---|---|
| 1 | 0.0118 → 0.0029, still slowing (local τ about 25) | 1.94 → 1.49 | 14.9 → 11.0 |
| 2 | 0.0239 → 0.0146, flat since t ≈ 24 | 1.92 → 0.85 | 14.2 → 5.2 (−0.2 per unit time late) |
| 4 | 0.050 → 0.080, accelerating | 1.88 → 0.29 | 12.7 → 0.49 |
| 12 | 0.163 → 0.261, accelerating | 1.86 → 0.75 | 8.3 → 1.10 (−1.8 per unit time late; zero near t ≈ 4.6) |

What the trends show:

- **Peeling runs away at F4 and F12.** As the contact shrinks, its resistance falls and the peel speeds up. The bond force heads to zero, which is consistent with release by peeling.
- **F2 peels steadily.** It is the borderline case.
- **F1 is still slowing.** It may come to rest at a smaller contact, but this run did not show it.
- **The earlier "steady peeling at F ≥ 2" was a mesh-limited snapshot.** With the patch remeshed, the onset of runaway peeling lies between F = 2 and F = 4, and the threshold for peeling at all lies near or below F = 1.
- **Release never looked like relaxation.** At the bond-force zero, 8A − F is strongly negative: the drag excess is about 12 at F24 and about 2.2 at F4 near the stop.

## Forecast scoring

| Item | p | Outcome |
|---|---:|---|
| Prefix-reproduction and remap-jump gates pass on all paths | 0.90 | true |
| F24 released within t = 4 on both clocks | 0.65 | true (t = 1.0105) |
| F12 released within t = 4 | 0.25 | false (bond force 1.10 at t = 4) |
| F2 or F4 released within t = 32 | 0.10 | false (F4 stopped at a bond force of 0.49, by the runner flaw) |
| At least one path exceeds an area deficit of 0.6 | 0.60 | true (F4 1.67, F12 1.21, F2 1.11) |
| Guard-stopped paths stop on the whole-mesh guard, not the interface guard | 0.60 | false (both stopped on the interface guard, for the reasons above) |
| F1 meets the rest rule | 0.30 | false (ratio 0.21) |
| Energy gates pass on all paths | 0.75 | true |

The Brier score over 8 items is 0.110.

## What this establishes

**Established:**
- With the interface limit removed, the contact peels far past the old limit of about 21% area loss. F4 reached 85%, F12 62% and F2 57%.
- The bond releases by peeling at F24 within 0.02 of the time the unremeshed trend predicted (0.99).
- The remap is exact under dynamics: every path reproduces its parent to 1e-12 until the first remap, every jump is at roundoff, and energy stays second order.

**Not established:**
- Release at any load below 24. F4 and F12 were heading there, but neither got there in this study.
- A resting state at F1.
- Anything about the open phase after release. The shared-shape open phase keeps deforming the doublet, which is a model limitation.

**Follow-ups (not registered):**
1. Fix the runner so the remap is applied to the loop's own state before near-release classification and refinement, rather than inside the step.
2. Redistribute rim vertices along the contact line for the open phase and late peeling. This is not exact, so it needs a measured energy and volume jump.
3. With fix 1, run F4 and F12 to release, plus F1 and F2 to longer horizons, to bracket the peeling threshold.
