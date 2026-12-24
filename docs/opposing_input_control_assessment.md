# Opposing-input positive control: provisional switching, numerical qualification open

11 November 2026. Protocol: `opposing-input-control-v1`.

**Both selected daughter profiles reverse under each held opposing-input control,
but the assay fails its full numerical acceptance gate.** All four solver
variants and both rotated orientations give the same switching classifications.
Four original-tolerance BDF paths exceed the registered positive-log error limit
while ERK decays toward zero. Do not promote this to an accepted identity or
withdrawal result.

## Question and design

The preceding daughter-exchange experiment did not supply a verified opposing
chemical instruction: its recipient signals initially reinforced donor G
activity. This test instead asks whether the unchanged regulatory kinetics can
reverse both profiles when the signaling axis is driven in the opposite
direction. It qualifies a positive control before interpreting resistance to a
challenge.

Start from the native time-190 post-cleavage preparation: 32 effective cell
compartments, capacity 0.5 each, total capacity 16, fixed ring edge conductance
0.165. The more G-rich selected daughter receives zero receptor activation;
the more N-rich daughter receives either the closed-pool concentration bound
or ideal receptor saturation. No state exchange is performed. Actual ligand
amounts, secretion, degradation, exchange and cumulative budgets remain fully
dynamic. Only the selected ERK activation inputs are overridden.

Four arms (native, sham, bounded opposing, saturated opposing), two rotated
orientations and four solver variants give 32 continuations. Inputs are held
from time 190 to 280. There is no withdrawal. The registered assessment window
is 260–280. Switching requires both G and N to cross the dynamic native-reference
midpoints by more than 0.01 of their invariant bounds, and the full G/N/R/E
profile to be opposite-nearer by more than 0.01 normalized RMS throughout that
window. These are operational reference-relative criteria, not biological
lineage labels. See the [method](opposing_input_control.md) and
[fixed protocol](opposing_input_control_protocol.json).

## Saved-trajectory results

The source concentration bound is 0.1355067673, giving receptor-input occupancy
0.06345415027. Saturation sets occupancy to 1; it represents the infinite-ligand
limit, not a finite or measured ligand treatment. Even the bounded intervention
is an imposed input ceiling, not demonstrated physical delivery through the
closed ligand pools.

Tighter Radau, plus orientation, at time 280:

| Held input | Original profile | Final G margin | Final N margin | Minimum late opposite-nearer margin | Distance from opposite native profile |
|---|---|---:|---:|---:|---:|
| Bounded | G-rich, site 1 | 0.34390 | 0.22910 | 0.45335 | 0.03240 |
| Bounded | N-rich, site 2 | 0.62627 | 0.75649 | 0.44256 | 0.41622 |
| Saturated | G-rich, site 1 | 0.34390 | 0.22910 | 0.45335 | 0.03240 |
| Saturated | N-rich, site 2 | 0.64203 | 0.76239 | 0.42238 | 0.49979 |

Both opposing arms meet the observation rule for both targets in every solver
and orientation: 32 nested target readouts, not 32 independent biological
replicates. Native and sham do not reverse; their paths are bitwise identical
and reproduce the prior native reference exactly. Relative reversal is not
exact replacement by the opposite profile: the N-rich targets move substantially
beyond their opposite native references under the held high input.

![Provisional opposing-input trajectories](images/opposing-input-control.png)

## Numerical gate and independent reconstruction

All 164 targeted tests passed. The 32 integrations completed in 67.7 seconds on
two single-thread CPU workers. Of 616 registered numerical checks, 612 pass and
four fail. The independent saved-array auditor reconstructs every gate and
classification; its 3,147 checks include the same four failed numerical gates.
There are no reconstruction or classification disagreements. The audit's
`passed: false` and the producer's `numerical_checks_passed: false` are preserved.

Failed positive-log path checks against tighter Radau, limit 1e-5:

| Arm | BDF original, plus | BDF original, minus |
|---|---:|---:|
| Bounded opposing | 4.58884e-5 | 4.58884e-5 |
| Saturated opposing | 6.38938e-5 | 6.38951e-5 |

In the plus orientation, the worst discrepancies occur at time 193.5 in site-1
ERK, whose activity is about 2.94e-8. Absolute errors are 1.35e-12 and 1.88e-12.
These values remain above the predeclared 1e-8 log-eligibility floor, so they
cannot be dismissed by changing that floor after inspection. Maximum
positive-log errors are 4.39e-7 for original Radau and 1.40e-6 for tighter BDF,
both within the existing limit. This localizes the unresolved issue to the
original BDF accuracy near zero; it does not justify waiving its gate.

Across all paths, the maximum invariant-bound-normalized path difference is
7.31e-9, the maximum internal ligand-budget residual is 1.01e-14 and the maximum
rotation discrepancy is 6.34e-12. Physical boxes, input bounds, unchanged initial
pools/budgets, intervention locality, native replay and signed initial opposing
ERK drives pass. No source kinetics, doses, windows, targets or tolerances were
changed after seeing outcomes; no additional scientific integrations were run.

## Decision and limits

The saved outcomes provisionally demonstrate that this fixed circuit has the
capacity for bidirectional regulatory reversal through its input axis. They do
not yet qualify the complete assay numerically, establish resistance to a
physically attainable cue, prove autonomous identity, or measure recovery after
withdrawal. No movement, new division, 3D mechanics, fresh developmental history
or experimental comparison is included. Evidence comes from one engineered
post-cleavage preparation and one target pair; rotations and solvers are controls.

**Next bounded step:** register a numerical correction confined to the four
original-BDF positive-control continuations, keeping states, inputs, kinetics,
observation windows and error thresholds fixed. Tighter absolute accuracy is the
candidate indicated by the saved discrepancy. Reuse the accepted reference paths
and preserve this failed original assay. Only after qualification should a
separate held-versus-withdrawn experiment ask whether switched profiles recover
or persist under restored native signaling. Do not infer that answer here.

Artifacts: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/opposing-input-control-v1/`.
