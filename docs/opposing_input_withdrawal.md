# Withdrawal after qualified opposing-input switching

The [qualified positive control](opposing_input_accuracy_assessment.md) establishes
held-input regulatory reversal in one engineered 32-node preparation. This next
[fixed protocol](opposing_input_withdrawal_protocol.json) asks whether that
reversal persists when the imposed input is removed.

## Common-state fork and controls

Reuse the full time-280 endpoints of the bounded opposing-input assay. They
already underwent a 90-unit challenge (190–280). For each source orientation
and solver, fork **maintained** and **withdrawn** from exactly the same physical
state, including G/N/R/E, actual ligand amounts and cumulative budgets.
Maintain the same occupancies at the same selected cells in the maintained
branch. Copy targets and occupancies from the source; do not reselect targets
using their now-reversed profiles. Withdrawal restores the natural input
u=F/(Kd+F) at both cells without resetting any physical state or budget.

Native and sham continue their own native time-280 endpoints with natural
inputs. Their paths must agree bitwise. All branches retain actual ligand
secretion, loss and conservative exchange; chemistry in the other cells is
responsive. Capacities (0.5 each), total capacity (16), contacts (ring edge 0.165),
kinetics and target identities are unchanged. Inputs are interventions on
receptor activation, not added ligand mass. The bounded input ceiling is not
an experimentally calibrated treatment or proof of reachable ligand delivery.

Follow 280–370, with observations/maximal steps 0.25 and 361 observations.
Assess 350–370. Native references for both selected sites are computed over
this same window. Each branch is initialized from its own matching source
variant; the primary is tighter Radau. BDF_corrected uses rtol=1e-10,
atol=1e-15 throughout this study, as qualified for the near-zero ERK problem.
The other variants retain their prior tolerances. Explicit parent-variant
mapping resolves the older case key BDF_original.

## Profile readout and interpretation

Let x0(t) be the native profile at the original site and x1(t) the native profile
at the opposite selected site. Normalize G/N/R/E by fixed invariant bounds B.
Define four-variable RMS distances d0 and d1. G/N directed midpoint margins
are computed as in the [positive control](opposing_input_control.md).

- **Returned toward original:** both G and N lie beyond their reference
  midpoints by >0.01 of their bounds toward x0, and d1-d0>0.01 at every late
  observation.
- **Retained reversed profile:** both markers pass the same rule toward x1,
  and d0-d1>0.01 throughout the late window.
- **Mixed or unresolved:** neither complete rule passes. Also report marker-only
  and nearness-only booleans and all distances/margins; do not force a class.

These rules cannot both pass. Neither implies exact native-profile recovery or
a biological fate. Also report distance from the challenged time-280 profile,
actual ligand, initial receptor-input change, and maximum untargeted-cell
response relative to native. No first-crossing or recovery-time claim is a
registered outcome. Interpret withdrawal only alongside maintained inputs,
native/sham behavior and the verified time-280 reversed source profiles.
Maintained loss of reversal is a scientific outcome, not a numerical error.

## Numerical gates and budget

Exactly 32 new continuations: four arms × two rotated orientations × four
solver variants, on two single-thread CPU workers. No new prefix is integrated;
16 matching native/challenged source endpoints are reused. Check initial states,
common-state forks, source hashes, observation times, boxes, full-history amount
budgets, exact input law, rotational symmetry, source/reversal validity,
initial intervention locality and four-variant path/log agreement. Retain the
existing thresholds and log-eligibility floor. Native/sham must be exact.
Independently reconstruct gates and readouts from saved arrays without solving.

Freeze this method and protocol before outcomes. No dose, timing, additional
challenge, saturation arm, division or mechanical integration follows
automatically. Stop and preserve any numerical or scientific failure. A positive
retention result supports finite-window history dependence in a coupled network,
not isolated-cell memory, multigeneration inheritance or embryonic identity.

```bash
python -m embryo.opposing_input_withdrawal --execute --output /new/immutable/root
```
