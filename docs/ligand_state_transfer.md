# Cross intracellular priming with inherited ligand conditions

## Fixed question and design

The [common-state control](common_state_transport_assessment.md) showed that
local exchange retains a shared-cue-established profile, although the original
local-cue profile faded. We now separate two inherited state blocks at cue
withdrawal: intracellular G/N/R/E and ligand conditions. The
[protocol](ligand_state_transfer_protocol.json) fixes the four combinations,
source hashes, numerical limits and interpretation rules before execution.

Take each solver variant's own saved time-10 states from the accepted short
pulse assay. Donors underwent the same alternating ±3% reception cue over
time 0–10, with either local or shared transport. For each cue orientation,
combine each donor's entire intracellular block with each donor's ligand:

| Intracellular G/N/R/E donor | Ligand donor | Role |
|---|---|---|
| Local-cue history | Local-cue history | Exact native local replay |
| Local-cue history | Shared-cue history | Replace ligand conditions only |
| Shared-cue history | Local-cue history | Replace intracellular priming only |
| Shared-cue history | Shared-cue history | Exact prior common-state local replay |

All four combinations continue under **the same local ring transport** and
equal reception, with unchanged source kinetics. Endogenous ligand production,
loss and exchange remain dynamic. This is a surgical theoretical intervention,
not a naturally occurring transfer or experimentally calibrated manipulation.
No new prefix, cue dose, initial perturbation, mechanics or division is added.

## State and mass accounting

Copy every intracellular G/N/R/E entry from the cell donor. Copy the ligand
donor's pool values and cumulative total production/loss budgets. Shared F is
uniformly represented in sixteen unit-capacity pools. Thus

$$
Q(10)=\sum_{i=1}^{16}F_i^{\mathrm{ligand\ donor}}(10),
\qquad (P,D)(10)=(P,D)^{\mathrm{ligand\ donor}}(10).
$$

The budgets refer to ligand history, so they follow the ligand donor. Its total
amount and original time-zero reference (16 times 0.066) remain intact; no
reset or compensating addition is used. Intracellular variables here are
activities, not mass-conserved ligand pools. Production after the transfer
uses the recipient hybrid's N values. For a fixed ligand donor, changing the
cell donor leaves initial ligand and budget values unchanged but may alter
subsequent secretion. For a fixed cell donor, changing ligand initially alters
only the ERK derivative among intracellular variables; G/N/R equations do not
read F directly.

Ligand conditions include **both mean concentration and spatial heterogeneity**.
Intracellular priming includes all four activities, their means and contrasts.
This design separates those two blocks, not the mechanisms within each block.
No mass-conserving homogenization or mean-matching intervention is implied.

## Registered outcomes

Use the previous criterion: both G/N ranges normalized by invariant activity
bounds exceed 0.001 and centered covariance is negative throughout time 80–100.
Retention additionally requires resolved opposing profiles at time 10 and
preserved signs of the two alternating projections. Report continuous ranges,
projections and final ligand heterogeneity for every numerical variant.

For the tighter-Radau primary orientation, with confirmation from the reverse
orientation and other variants:

- If outcomes follow cell donor across both ligand donors, support an effect
  of inherited intracellular priming for this tested comparison.
- If outcomes follow ligand donor across both cell donors, support an effect
  of inherited ligand conditions for this tested comparison.
- If both crossed starts retain while local/local erases, changing either
  block suffices to rescue retention; neither uniquely explains the difference.
- If both crossed starts erase while shared/shared retains, both shared blocks
  are needed among these four tested starts.
- Preserve other outcomes or numerical failures without forcing a binary story.

These are finite-window decisions, not proofs of an attractor, biological
identity, irreversible commitment or independent memory without signaling.
Alternating groups and reversed orientations are not independent histories.

## Numerical gates and budget

Execute **32 local continuations**: four combinations × two orientations × four
solver variants. Two single-thread CPU workers integrate time 10–100 at the
existing Radau/BDF tolerances, maximum step 0.25, with 361 observations at
spacing 0.25 and accepted internal states retained. No new uniform control is
integrated: the accepted no-cue controls remain contextual evidence; manufactured
uniform fixtures verify that the mapping does not introduce asymmetry.

Require exact block, budget and start continuity, physical-box and cumulative
mass gates, four-variant path/log agreement, rotation, and the two native/sham
source replays. Test independent RHS/Jacobian equations and secretion/amount
accounting on manufactured hybrid states. A separate saved-array audit checks
all outcomes and numerical gates without additional integration or importing
the assay's analysis helpers. Source snapshots precede execution.

Stop at this bounded result. Do not add donor blocks or extend the horizon to
find a desired outcome. State-space theory or growing graphs require a
separate decision after this comparison is interpretable.

```bash
python -m embryo.ligand_state_transfer --execute --output /new/immutable/root
```
