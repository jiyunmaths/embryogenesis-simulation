# Peeling to release, F12 and F2 arms: assessment (centroid-remesh-release-v3)

Claude session, 20 November 2026.

- **Protocol:** [centroid_remesh_release_v3_protocol.json](centroid_remesh_release_v3_protocol.json), registered before launch. The forecast is unchanged from the [draft](centroid_remesh_release_v2_protocol_DRAFT.md).
- **Runner:** `benchmarks/centroid_remesh_release_v3.py`. It is a wrapper around the unchanged `benchmarks/centroid_remesh_release_v2.py`, which Codex's v2-corrected study pins.
- **Output:** `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/centroid-remesh-release-v3/`, with one folder per load.
- **Launch:** 19:16. One process per load, both clocks run in sequence, `nice 19`, single-thread BLAS, 6 GiB address space, no GPU. No other study was running.
- **Runs:** each of the 4 registered paths was run once. Nothing was changed after outcomes were seen. Sections marked *post hoc* were not registered.

The model is uncalibrated, and all values are in model units.

## Registered results

| F | Clock | Stop | Released | Release time | Area at release | 8A − F at release | Remaps (in near-release intervals) |
|---:|---|---|---|---:|---:|---:|---|
| 12 | 1/1024 | open phase, invalid input mesh at t = 6.562 | yes | 4.738315 | 0.5159 | −7.873 | 35 (2) |
| 12 | 1/2048 | open phase, invalid input mesh at t = 6.562 | yes | 4.738329 | 0.5159 | −7.873 | 35 (2) |
| 2 | 1/512 | open phase, invalid input mesh at t = 61.94 | yes | 59.9294 | 0.1418 | −0.866 | 21 (5) |
| 2 | 1/1024 | **failed: MemoryError at t ≈ 40, still bonded** | not known | – | – | – | – |

**The F2 fine path failed.** The process hit the registered 6 GiB address-space limit:

- SuperLU reported `malloc fails for local dworkptr[]`.
- The runner then raised `MemoryError` while assembling its output arrays, so no `.json`, `.npz` or `_remesh.json` file was written.
- The last diagnostic checkpoint was at t = 40.0, bonded, with bond force 3.71098. Its SHA-256 matches the progress record.
- Under the protocol this path is not re-run. The cause is in the section on the memory failure below.

### Gates

| Gate | F12 1/1024 | F12 1/2048 | F2 1/512 | F2 1/1024 |
|---|---|---|---|---|
| Prefix reproduction of the v1 parent to 1e-12 | pass (4097 rows) | pass (8193 rows) | pass (16385 rows, the whole v1 parent to t = 32) | not testable |
| Remap jumps (energy, load, volume, inversions, \|bond-force jump\| ≤ 0.01) | pass, largest bond-force jump 0.0030 | pass, 0.0030 | pass, 0.00044 | not testable |
| Fix is operative | pass, first near-release remap at t = 4.349 | pass, t = 4.347 | pass, t = 55.34 | not testable |
| Path: volume, KKT, quality, embedding | pass | pass | pass | not testable |
| Energy residual | 1.4e-7 | 3.4e-8 | 4.4e-8 | not testable |
| Clocks | **pass:** release times differ by 1.4e-5; the allowance is 0.0195 | | **not met:** the fine path has no outcome, and the stop reasons differ | |
| Provenance | see below | | | |

Other gate details:

- **Path checks.** Volume error is at most 2e-15 and KKT at most 1.4e-13. The smallest whole-mesh quality is 0.1501, against a floor of 0.15. The smallest bonded contact quality is 0.5997, against a floor of 0.5.
- **Energy.** The F12 coarse/fine residual ratio is 3.997. F2 has no fine path, so its ratio can't be computed.
- **Remap jumps.** The energy, load and volume jumps are all at roundoff. The only nonzero jump at a remap is in the bond force, because the drag metric changes. These numbers do not show that remapping is exact under the dynamics.
- **No remap-induced sign change** occurred on any path that produced output.

### Provenance

- **Pinned files.** All 22 pinned files were rechecked before launch and again after completion. The draft file differs on both checks. I added its "superseded by registration" status header 13 s after pinning. Removing that header restores the pinned hash exactly. The file is never executed.
- **Unpinned imports (registration defect).** The protocol says the transitive local modules would be pinned, but 18 local modules the run imports were not in the pin list. They include `embryo/rim_consistent_metric.py`, which builds the drag metric. Two checks show they did not change:
  - all 18 match the SHA-256 hashes in Codex's `centroid-remesh-release-v2-corrected/registration.json`;
  - all 18 were last modified on or before 16 November.

  The pin list should have been generated from `sys.modules`, not by hand.

## Release

**F12 releases at t = 4.738 on both clocks, by peeling.**

- The contact area falls steadily, from 1.96 to 0.52.
- The bond force falls from 7.2 at t = 1 to 1.10 at t = 4, then to zero.
- The shape speed at release is 0.0811, against 0.0799 at the plateau start.
- 8A − F at release is −7.87, so release is not the 8A rule.
- The v1 trend predicted a zero near t ≈ 4.6 (in [the v1 assessment](centroid_remesh_release_assessment.md)). The released value is within 0.14 of that.

**F2 releases at t = 59.93 on the coarse clock, also by peeling.**

- The contact shrinks from 1.96 to 0.142 before release.
- The bond force falls almost linearly late in the run: 5.20 at t = 32, 2.26 at t = 48, 0.76 at t = 56.
- The shape speed at release is 0.0089, against 0.0135 at the plateau start.
- The fine clock has no outcome. At t = 40 its checkpoint matches the coarse path in bond force to 9e-7, energy to 8e-8 and dissipation to 2e-6, so up to there it was tracking the coarse path.

## Forecast scoring

| Item | p | Outcome |
|---|---:|---|
| Prefix, remap-jump and fix-operative gates pass on all paths | 0.90 | true on the 3 paths with output; not testable on F2 1/1024 |
| F12 released within t = 8 on both clocks | 0.75 | true |
| If F12 released, release time in 4.2–5.5 | 0.55 | true (4.738) |
| F2 released within t = 64 | 0.50 | true on 1/512; the 1/1024 outcome is unknown |
| 8A − F < 0 at every release | 0.90 | true (−7.87, −0.87) |
| Speed at release ≥ 0.5 × plateau-start speed | 0.85 | true (ratios 1.02 and 0.66) |
| No path stops on a guard while bonded | 0.70 | true (the F2 fine path stopped on memory, not a guard) |
| No remap-induced sign change | 0.90 | true on the 3 paths with output |
| Energy gates pass on all paths | 0.75 | true on the 3 paths with output; F2 coarse/fine ratio not computable |
| Release yes/no and times agree across clocks | 0.80 | F12 true; F2 not testable |

**Brier score:**

- **Available-path reading:** 0.080 over 9 items. This scores each item on the paths that produced output, and leaves out the clock item.
- **Strict reading:** 0.266 over 10 items. This counts each "all paths" or "both clocks" item that could not be shown as not met.

Neither reading is clean, because a registered path is missing.

## The memory failure (post hoc)

**Cause.** numpy 2.4.0, as installed, retains about 2.7 kB for each `a.flat[slice] = scalar` assignment. `np.eye` uses this assignment internally.

- Plain slice assignment does not leak (0.01 B per call).
- `deformable_gap_contact.metric`, `rim_consistent_metric.metric_parts` and the volume retraction each call `np.eye` for their local mass matrices on every solve.
- A 3000-step probe of the F2 path grows by about 47 MB per 1000 steps. tracemalloc finds about 43 kB per step of retained Python-heap memory, and the largest sites are those `np.eye` calls.

**Why only the F2 fine path failed.**

- The F2 process ran the coarse path first. Counting near-release substeps (16 per near-release interval), it had taken roughly 120k steps when it failed, and the leak plus baseline approaches 6 GiB at that count.
- The F12 process took far fewer steps.
- Codex's v2-corrected paths (at most t = 21) also stayed under the limit.

**Consequence for any repeat.** Even on its own, the F2 fine path would probably exceed 6 GiB, because it needs about 65k steps plus refinement substeps. Running it in a separate process is not enough; the leak has to be removed.

## Peeling trends (post hoc)

- **Release at F12 and F2.** Peeling runs to release at both loads, without a resting state. v1 had suggested the onset of runaway peeling lies between F = 2 and F = 4; that is revised. F2's peel speed rises late (shape speed 0.0048 at t ≈ 36, 0.0086 at release) once the contact is small. So F2 also accelerates to release; it just takes far longer.
- **8A − F at release.** It shrinks with load: −12.4 (F24, v2-corrected), −7.9 (F12), −2.3 (F4, v2-corrected), −0.9 (F2). At small load, release happens near the area where 8A ≈ F. At large load, it happens well before that area is reached.
- **Open phase.** Both released paths stop on "invalid input mesh" in the open phase: F12 at area 0.044 and F2 at 0.074, with whole-mesh quality at the 0.15 floor. This is the known shared-shape open-phase limit. The protocol does not gate it.

## What this establishes

**Established:**
- Release by peeling at F = 12, on two clocks that agree to 1.4e-5 in release time, and at F = 2 on one clock.
- With the loop-state remap, every path that produced output reproduces its v1 parent exactly up to its first near-release remap. Remaps do not trigger releases: the largest bond-force jump at a remap was 0.003.

**Not established:**
- Clock agreement and energy order for F2.
- Whether F1 rests or also peels to release.
- Anything about the open phase.

**Follow-ups (not registered):**
1. Remove the numpy flat-assignment leak, by moving to a fixed numpy or by replacing `np.eye` in the hot paths with precomputed constants (the output is bitwise identical). Then register the F2 1/1024 path again as its own study. *Drafted:* the guard is [embryo/numpy_leak_guard.py](../embryo/numpy_leak_guard.py), and the protocol draft is [centroid_remesh_release_v4_protocol_DRAFT.md](centroid_remesh_release_v4_protocol_DRAFT.md).
2. Run F1 to a long horizon on the leak-free code, to find whether any load below 2 rests.
3. Generate registration pin lists from `sys.modules`.
