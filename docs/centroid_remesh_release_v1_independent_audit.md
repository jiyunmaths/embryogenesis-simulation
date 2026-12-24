# Independent saved-data audit of centroid remeshing v1

The registered v1 study was already run before this audit. Its original data,
registration and assessment were preserved. The read-only reconstruction is
[`benchmarks/audit_centroid_remesh_v1.py`](../benchmarks/audit_centroid_remesh_v1.py);
it reads the saved arrays and logs, so it is not an independent full trajectory
replay or a continuous-time event certificate.

## Reproduced checks

- All 27 registration pins and all 10 reported NPZ hashes match the current
  files. All 10 saved trajectories match their parent trajectories exactly at
  recorded times, for reaction, energy, work, dissipation and area through the
  interval before the first logged remap.
- The saved work-energy budgets recompute exactly from the stored arrays;
  their largest absolute residual is 8.06e-7. The worst volume and KKT/tangent
  residuals are 3.67e-15 and 2.0e-13. Logged remap energy, load and volume
  jumps satisfy the registered limits, and no logged remap inverts a patch
  triangle. These logged remaps include attempted remaps that were later
  discarded by the runner defect described below.
- F1, F2 and F12 reach their registered endpoints with positive *sampled*
  bonded reactions. F4 and F24 have matched-clock mesh-quality stops and do
  **not** satisfy the full-path completion gate. The stored snapshots report
  no sampled embedding failure; they are not a continuous geometry guarantee.
- F24 has stored discrete-map reaction brackets at t = 1.0105260281 and
  1.0105279827 for the coarse and fine clocks. Their agreement is real as a
  property of this implementation, but both trajectories are affected by the
  remap/refinement defect. The event is a **provisional numerical model event**,
  not a qualified physical detachment or continuous-time certificate.

## Verified remap/refinement defect

The v1 remap lives inside `RemeshingCentroidPath.step`. The caller's loop keeps
its original start state; if the trial is near release, it re-integrates from
that original state. Consequently an applied remap inside the initial trial is
logged but discarded from the accepted refined chain. Counting logged applied
remaps at the same time as a near-release refinement gives 181 and 362 affected
steps at F4, and 43 and 87 at F24, for the coarse and fine clocks respectively.
Both F4 paths stop around t = 18.26 with reaction around 0.49 at the interface
quality guard. Their later fate is unresolved.

The v2 runner moves the remap into the loop state before classification and
refinement. On the saved F4 fine-clock snapshot at t = 18.25, a physical
regression test applies a remap: patch quality rises from 0.50229 to 0.71215,
reaction changes from 0.49311 to 0.49290, and after 16 refined substeps the
quality remains 0.71200. This tests the affected code path, not the long-run
v2 outcome. A remap can itself change reaction because the discrete drag
metric changes. The corrected runner stops if that jump changes the reaction
sign, labeling it unresolved rather than claiming a time-localized release.

The v2 path also reuses the already computed positive refined chain. A
regression test confirms that this yields exactly the same saved state, work,
dissipation and reaction as recomputing that chain for the tested snapshot.
The separately registered F4/F24 matched-clock follow-up is described in
[`centroid_remesh_release_v2_protocol.json`](centroid_remesh_release_v2_protocol.json).

All material parameters and rates remain uncalibrated. In the stated energy,
`8A` is a normal gap derivative of energy (force), while `0.8` is an energy
per area. Comparing their numerical values directly is not a valid estimate
of the relative energy costs of peeling and opening.
