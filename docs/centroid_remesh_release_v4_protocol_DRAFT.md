# DRAFT: F2 fine-clock path with the numpy.eye leak removed (centroid-remesh-release-v4; not registered)

Claude session, 20 November 2026. This draft is not registered and nothing has been run.

## Why

In [centroid-remesh-release-v3](centroid_remesh_release_v3_assessment.md), the F2 path on time step 1/1024 died at about t = 40, while still bonded, with a MemoryError under the 6 GiB address-space limit. As a result, F2 has a release only on time step 1/512 (t = 59.93), and both its clock gate and its energy-order gate are unmet.

**The cause** is in numpy 2.4.0 as installed here. It retains about 2.7 kB for every `a.flat[slice] = x` assignment. `np.eye` uses that assignment, and the path calls `np.eye` on every solve, so the path leaks about 47 kB per step.

This study runs that one path again with the leak removed. Nothing else changes.

## The fix and its checks

[embryo/numpy_leak_guard.py](../embryo/numpy_leak_guard.py) provides an `np.eye` replacement that sets the diagonal by integer-array indexing instead of `.flat`. `install()` swaps it in for the whole process. Every call site looks up `np.eye` when it runs, so no pinned module is edited.

Checks done before drafting (post hoc to v3, scratch only):

| Check | Result |
|---|---|
| `tests/test_numpy_leak_guard.py` | 4 pass: bitwise identical to `numpy.eye` (shape, dtype, memory order, bytes) over 3,400 argument combinations; reaches `np.identity`; retains less than 8 B per call |
| F2 at 1/1024, 3000 guarded steps, against the v1 parent `centroid-remesh-release-v1/F2/F2_dt1024.npz` | time, bond force, energy, work and dissipation are all **bitwise identical** (largest difference 0.0) |
| Memory over the same 3000 steps | resident memory 195 → 197 MB, against 195 → 336 MB unguarded; leftover Python heap about 44 B per step, under 7 MB for the whole path |

## Runner and pins

**Runner:** [benchmarks/centroid_remesh_release_v4.py](../benchmarks/centroid_remesh_release_v4.py). It installs the guard before importing anything else. It then points the unchanged, Codex-pinned `centroid_remesh_release_v2.py` at `docs/centroid_remesh_release_v4_protocol.json`. Beside the outputs it writes `runtime_guard.json`, which records the numpy version, whether the guard is installed, peak resident memory and the exit status. It refuses to run until the protocol is registered.

**Pins:** generated with [benchmarks/pin_imports.py](../benchmarks/pin_imports.py) from the modules the wrapper actually imports. This fixes the v3 hand-listing gap. The extra pinned files are:

- the protocol;
- the guard test;
- the initial data file;
- the v1 parent `F2_dt1024.npz`;
- the v3 F2 1/512 outputs (`.json`, `.npz`, `_remesh.json`);
- the v3 F2 1/1024 checkpoint and progress files.

A dry run pins 35 files. `--check` rechecks them after completion.

## Arm

| F | Clock | Horizon | Wall | Address space | Paired with |
|---:|---|---:|---:|---|---|
| 2 | 1/1024 | 64 | 7200 s | 6 GiB (set by the runner) | v3 F2 1/512 (released at t = 59.9294) |

**Cost:** about 65,500 steps, plus about 80,000 refinement substeps in the near-release phase after t ≈ 55. At the 21 ms per step of the crashed run, that is roughly an hour. It runs as a single process at `nice 19`, with single-thread BLAS and no GPU.

**Primary endpoint:** release. The open phase is reported but not gated, as in v3.

## Gates

- **Guard:** `runtime_guard.json` shows numpy 2.4.0, the guard installed and status finished. No MemoryError.
- **Prefix:** every row of the v1 parent (t ≤ 32, 32769 rows) matches to 1e-12 (absolute, or relative to max(1, |value|)) in time, bond force, energy, work, dissipation and area, up to the step before the first near-release interval that contains an applied remap.
- **Checkpoint identity:** at t = 40 (step 40960), the row and periodic snapshot match the v3 crashed checkpoint to 1e-12 in x, gap, work, dissipation, bond force and energy. This shows directly that the guarded path is the same path the leak killed.
- **Remap:** at every applied remap, the energy jump is at most 1e-12·max(1, |E|), the load jump at most 1e-13, the relative volume jump at most 1e-13, no triangle inverts, and the bond-force jump is at most 0.01. A positive-to-nonpositive sign change across a remap stops the path as unresolved.
- **Fix operative, path checks and energy residual:** as in v3.
- **Clocks, paired with v3 F2 1/512:**
  - release yes/no and stop reason match;
  - if both release, |t_coarse − t_fine| ≤ max(2/512, 0.02·t_fine);
  - the coarse residual is 4.4e-8, which is above 1e-9, so the coarse/fine residual ratio must be at least 3.
- **Provenance:** run `pin_imports --check` before launch and after completion.

## Draft forecast (to be fixed at registration)

This forecast is **informed**: the v3 coarse outcome and the t = 40 checkpoint (which agrees with the coarse path to 9e-7 in bond force) are already known. The run is a completion and convergence check, not a new prediction.

| Item | p |
|---|---:|
| Guard, prefix and checkpoint-identity gates pass | 0.95 |
| No MemoryError, and peak resident memory below 1 GiB | 0.90 |
| Released within t = 64 | 0.90 |
| If released: \|t_fine − 59.9294\| ≤ 0.01 | 0.85 |
| Clock gate passes, including a matching stop reason | 0.75 |
| Remap gates pass, with no remap-induced sign change | 0.90 |
| Energy gates pass, including a coarse/fine ratio ≥ 3 | 0.85 |
| Finishes within the 7200 s wall | 0.85 |

## Registration block (draft)

```json
{
  "version": "centroid-remesh-release-v4",
  "runner": "benchmarks/centroid_remesh_release_v4.py (installs embryo/numpy_leak_guard.py, then runs the unchanged benchmarks/centroid_remesh_release_v2.py)",
  "cases": [{"load": 2.0, "clocks": [1024], "horizon": 64.0, "wall": 7200.0,
             "parent": "centroid-remesh-release-v1/F2/F2_dt1024", "pair": "centroid-remesh-release-v3/F2/F2_dt512",
             "checkpoint": "centroid-remesh-release-v3/F2/F2_dt1024_checkpoint.npz"}],
  "remesh_policy": {"trigger": 0.6},
  "stop": "Run the one registered path once; no load, clock, horizon, trigger or criterion changes after any outcome."
}
```

**Not in scope:** F1 to a long horizon (to test whether any load below 2 rests). That needs the same guard. It could be added as a second case at registration, or registered separately.
