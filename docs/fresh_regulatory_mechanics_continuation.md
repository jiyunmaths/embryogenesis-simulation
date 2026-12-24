# Continue the two unrun mechanical controls

The [material-only assessment](fresh_regulatory_material_assessment.md) accepts
the completed branch's aggregate measurements in fresh history 1201. Both
GPU paths and all eight chemical references are retained. The original
coordinator stopped while serializing a NumPy boolean; its status and outputs
remain preserved. This continuation executes only the already registered
polarity-only and combined branches, with two mechanics clocks each.

## Fixed scope

Reuse the original job records, chemistry, material laws, lineage-keyed inputs,
grid 120 cubed, t=0–24 window and 32-cell cap. Polarity-only has
c_gamma=c_A=0, chi=0.35; combined has c_gamma=0.25, c_A=0.35, chi=0.35.
The clocks remain dt=0.000234375 and 0.0001171875. There are **four new GPU
trajectories and sixteen CPU references**, all nested in history 1201.
Together with the completed material branch, this completes the six-path
comparison against the two reused feedback-off paths. Independent histories
1202/1203 are not queued. Inheritance, longer windows and a backend campaign
are outside this continuation.

## Reporting recovery and validation

Keep the previously pinned GPU worker, amount-reference worker and scientific
audit unchanged. A scoped output adapter converts NumPy scalars to equivalent
Python scalars and permits only the auditor's two registered output paths.
False flags, numerical values and failed scientific checks must survive
serialization. Existing outputs cannot be overwritten. Unsupported values or
unregistered destinations fail rather than being coerced to strings.

Before launch, replay the full completed material audit into a local validation
directory through this adapter. Require exact equality of every resulting
review field except its generation timestamp with the accepted saved audit.
Also test serialization failures, false gate preservation, inventory selection,
and actual grid-120 starting states for both remaining branches. No new
scientific integration is part of validation.

Run one GPU trajectory at a time on the GTX1080Ti, using PyTorch arrays and the
existing custom CUDA kernels. After each branch's two trajectories, run its
eight Radau/BDF references with two fresh, single-thread CPU workers, followed
by the independent saved-data audit. All original numerical and physical gates
remain in force; stop before the next branch if acceptance fails. Full
within-cell trajectory qualification remains separate from aggregate acceptance.

## Storage and provenance

New data go to
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-mechanics-continuation`.
The new protocol pins the accepted material audit, its consumed artifacts,
the failed attempt, execution adapters and successful preflight. It references
completed arrays in their existing location instead of copying or repeating
them. Status reports distinguish four newly scheduled paths from six overall
paths, and sixteen new references from twenty-four overall references. The
service uses a 48-GiB aggregate memory ceiling and no swap; independent CPU
reference processes retain their 12-GiB virtual-memory limit. No such virtual
limit is applied to the GPU processes.
