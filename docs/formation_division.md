# Sparse cleavage during regulatory-profile formation

This pilot asks whether sustained N-high/G-high profile coexistence can become
established while progressive cytokinesis and conservative birth events are
still changing the chemical transport network. The preceding 32-to-34 assay
tested profiles that were already resolved. The original fresh 1-to-32 cohort
formed profiles only after reaching its cell cap.

## Fixed source and intervention

Reuse **history 1203, material feedback**, at **t=16.2**, with both accepted
clocks (0.000234375 and 0.0001171875). At this observation all 32 cells are
intermediate at every threshold, and no furrow is active. Intermediate labels
do not imply identical concentrations: the inherited chemical trajectory is
retained without a reset. This supplies no new independent history.

Recover the t=16.2 source by continuing each intact `active-generation-4.npz`
checkpoint with its original fresh-regulatory solver. Compare every replayed
saved observation and all native geometry knots/birth events with the accepted
source. Preserve phase carry, regulation, capacities, corrections, cumulative
budgets and RNGs. Stop if reconstruction differs. Do not reverse-integrate,
interpolate a mechanical state, or rebuild a checkpoint from diagnostics.

Select the lexicographically first two living lineage addresses with distinct
immediate mothers, using only the unresolved entry at both clocks. This fixes
**`00000` and `00010`**; no later profile, signal extremum or outcome selects
the cells. Compare:

1. **No division:** all future due times disabled.
2. **Staggered division:** `00000` due at **16.8**, `00010` due at **17.85**;
   everyone else disabled, including all new daughters. The count grows 32 to
   34 through the existing shape-directed spindle, progressive ring and
   conservative birth maps. Do not force or reschedule abscission.

The known baseline primary onset/confirmation is 17.55/18.60. These prior
observations motivate the fixed timing; new outcomes cannot change it. Both
arms retain c_gamma=0.25, c_A=0.35, chi=0, the same chemistry, zero partition
noise, no growth and the accepted PyTorch/custom CUDA kernels. Continue to
**t=24**, recording every 0.15. Both new births must finish by **20.7**, leaving
at least three units for the later daughter observation; otherwise preserve a
failed window without forced cleavage or extension.

## Primary question and secondary readouts

Use the existing primary profile threshold **0.2/0.8** and sustained coexistence
of both classes for at least one time unit. Record its first onset and first
confirmation, each observation's active furrows, and all actual birth times.
The strongest registered overlap result requires **onset and confirmation
during active cytokinesis, with confirmation before the last new birth**, at
both mechanics timesteps. A passing numerical experiment can have a negative
or uninformative overlap outcome; do not change the schedule to obtain success.

Report the 0.15/0.85 and 0.25/0.75 thresholds separately, including partial or
absent temporal overlap. Compare onset, confirmation, continuous contrast,
endpoint composition, transport spectra and geometry with no division. Report
onset differences at the 0.15 observation resolution; do not invent a new
effect-size or significance threshold. An onset is not a frozen-spectrum
prediction or proof that division causes differentiation.

For both selected families, record maternal profiles just before abscission,
birth copies and first saved daughter observations at least one and three units
after birth. Report unresolved mothers, switches and censoring explicitly.
These are secondary conditional-retention observations; initial maternal
labels are intermediate and no number of daughter identities is prescribed.
Report individual-cell source-clock agreement separately from aggregate
acceptance. Do not infer autonomous memory, lineage commitment or biological
identity from coexistence, copied state or later retention.

## Execution and unchanged gates

The complete scope is **two source reconstruction jobs, four scientific GPU
paths, sixteen independent CPU references and two branch audits**. One reused
history, two selected families; numerical repeats and daughters are nested.
Use the already accepted 32-to-34 force/update/event methods; a separately
named checkpoint adapter changes only the declared entry and due-time schedule.
The old adapters, kernels and protocol files remain unchanged.

Before science, require focused CPU/GPU tests, exact restored/uninterrupted
source replay, an actual-source original-versus-new continuation, complete
checkpoint preservation and actual-state original-force prefixes. Source
preparation runs first. Then no-division paths/references/audit must pass,
including **exact reproduction of the original accepted t=24 endpoint and
trajectory after normalizing only the explicitly changed due times**. Only
then run the staggered division arm. Probe both active furrows, every new
completed-step count visited (including 33), and the final state. Conditional
daughter trajectory qualification retains log error <0.01 and matching labels.

Retain every prior physical, positivity, conservation, geometry-substep,
mechanics-clock and reference gate: volume error <5%, radius >=4 voxels,
connected nondividing cells and transport graph, boundary occupancy <0.01,
zero clipping, conservative amount/capacity transfer and cumulative budgets.
Independent Radau/BDF at both accepted tolerances use maximum step 0.0046875
on the complete t=0–24 native geometry, with all 31/33 events. Require native
solver disagreement <1e-5 and online/reference log error <0.001. Observation
count is 161, with 223/227 observed-or-birth comparison records per reference.
Numerical acceptance does not require a positive scientific outcome.

Run one GTX1080Ti path and two single-thread CPU reference workers, under the
existing 48-GiB/no-swap service and 12-GiB reference limits. Pin only directly
consumed sources and actual code. Fail closed without relaxing gates, selecting
replacement families or queuing a cohort. Source preparation is not a new
scientific replicate. No 32-to-64 continuation or population claim is included.

Save new data under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/formation-during-division`.
