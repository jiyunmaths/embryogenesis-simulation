# Resolved regulatory profiles through a selected division

This bounded pilot asks whether an already resolved maternal expression profile
persists after actual cytokinesis and subsequent coupled evolution. It follows
the completed fresh cohort 1201–1203, whose profiles appeared after the 32-cell
cap and therefore supplied zero eligible inheritance observations.

## Source and fixed intervention

Use **history 1203, material feedback**, at t=24, with its accepted fine/refined
checkpoints. This is the condition in that history that passes both continuous
and categorical individual-cell timestep qualification. The selection is an
explicit numerical prerequisite, not a representative sample of embryos.
There is **one reused history and no new developmental replicate**.

Select the lexicographically first lineage address in each of the N-high and
G-high classes whose label is stable at all three observation thresholds over
t=23–24 in both source clocks. Pin that pair before the new trajectories run.
Source arrays, corrections, budgets, capacities, chemical states, polarity,
native geometry and RNGs are retained without reinitialization.

Compare two conditions at dt=0.000234375 and 0.0001171875:

1. **No division:** all cell-cycle due times are disabled.
2. **Selected division:** the two selected mothers become due at t=24.30;
   every other due time is disabled. Each selected mother divides once, using
   the existing shape/lineage-address spindle rule and progressive furrow.
   Daughter cycles are disabled. The tissue increases from 32 to 34 cells.

Both conditions use a declared capacity of 34 and unchanged material feedback
c_gamma=0.25, c_A=0.35, chi=0. The prescribed mitotic challenge is not a prediction
of endogenous cycle timing. Use zero chemical partition noise and the existing
conservative amount/capacity birth maps. No concentration reset, extra growth,
new force law, extracellular reservoir or altered transport is introduced.

Continue through **t=30**, recording every 0.15 units. Both new divisions must
finish by t=27, leaving three units for the later readout. Incomplete cleavage
is a failed assay window and is preserved without forced abscission, history
replacement or automatic extension.

## Readouts and interpretation

Record each mother's state immediately before abscission, each daughter's
copied birth state, and daughter profiles at the first observation at least
**one and three units after birth** (no more than 0.15 units later). Report
continuous N/G/F and log changes from birth; retain all three profile thresholds.
Compare with the same mother's no-division trajectory at the same physical
observation times. Report unresolved mothers, switches, censored daughters and
both/one/neither-daughter retention per family. Do not omit unresolved outcomes
from denominators or treat four daughters as independent histories.

The numerical inheritance interpretation additionally requires matching
daughter labels across clocks and homologous concentration error below 0.01
over the common post-birth observation window. Otherwise report the observed
retention descriptively and leave the inheritance comparison unqualified.
Birth copying alone is not a later retention result. Even successful late
retention is conditional on the continuing tissue environment; it establishes
neither autonomous memory nor biological lineage identity.

## Numerical scope and execution

Keep the accepted PyTorch arrays and custom CUDA mechanics, geometry, polarity,
ring and partition kernels. A separately named adapter permits only 32–34 cells
and the declared families; the old adapters and their count restrictions remain
unchanged. Require force comparisons against original CUDA at 32/33/34 cells,
an actual source-state checkpoint/prefix test, and live active-furrow/new-count
and final restart/force probes. Ring prefixes exercise the unchanged ring
implementation; they are not an independent validation of ring mechanics.

Retain every previous physical, conservation, positivity, birth, checkpoint,
online geometry-substep and mechanics-clock limit. Require volume error <5%,
minimum equivalent radius four voxels, connected nondividing cells/contact
graph, boundary occupancy <0.01 and zero clipping. The selected daughter radius
is expected to remain resolved but must be measured in the actual run.

Each condition has two GPU trajectories, eight independent amount references
(Radau/BDF at rtol=1e-12/1e-13, atol=1e-14/1e-15, maximum step 0.0046875), twelve
solver comparisons and a separate saved-data audit. References retain the
original t=0–24 native prefix and continue over every new geometry knot and
birth, preserving cumulative budgets. Require solver disagreement <1e-5,
online/reference disagreement <0.001 and the preceding clock gates unchanged.
Only event/observation counts and the declared endpoint differ in the auditor.

Run no-division first; its pair/references/audit must pass before selected
division. Use one GTX1080Ti trajectory and two single-thread CPU workers, the
same 48-GiB service/zero-swap and 12-GiB reference-worker limits. Pin only the
actual checkpoints, accepted source reports, code and configuration consumed;
do not rescan unrelated historical arrays. A failure stops without changing
gates or launching a larger cohort. Four GPU trajectories and sixteen CPU
references are the full scope; no 32-to-64 extension is queued.

Save new data under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-post-pattern-division`.
