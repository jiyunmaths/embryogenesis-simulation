# Induced regulatory profiles persist after input withdrawal

11 November 2026. Protocol: `opposing-input-withdrawal-v1`.

**Both challenged daughters retain reversed G/N profiles for the registered
90-unit follow-up after natural signaling is restored.** Maintained-input
controls retain reversal; native/sham retain their original profiles. All
numerical gates and independent saved-array checks pass. This establishes
finite-window history dependence in one coupled network, not cell-autonomous
identity or biological fate commitment.

## Common-state experiment

Reuse the numerically qualified bounded-input challenge from time 190–280.
At 280, fork maintained and withdrawn branches from the **same complete state**:
G/N/R/E, actual ligand amounts and cumulative production/loss budgets. Maintained
branches keep the original target occupancies (0 and 0.0634542). Withdrawn
branches restore natural u=F/(Kd+F); no physical state or budget is reset and no
ligand mass is added. Targets are copied from the source, not reselected using
their now-reversed profiles. Actual ligand production, loss and conservative
exchange remain dynamic in every cell and branch.

Native/sham continue matching native time-280 states. Follow all arms to 370
and assess every observation in 350–370. Both G and N must remain beyond their
dynamic native-reference midpoints by more than 0.01 of their invariant bounds,
and the full G/N/R/E profile must be opposite-nearer by more than 0.01 normalized
RMS to qualify retained reversal. The mirrored rule assesses return toward the
original reference. Partial or conflicting responses remain unresolved.
Native controls satisfy original-profile criteria by construction; they did not
undergo a challenge and are not interpreted as having recovered.

Thirty-two continuations cover four arms, two rotated orientations and four
solver variants. BDF_corrected uses the previously qualified absolute tolerance
1e-15 with rtol=1e-10; other variants retain their specified tolerances. The
32-node ring, capacities (0.5 each), conductances (edge 0.165), kinetics, 0.25
step/observation spacing and 90-unit horizon are fixed before integration.
See the [method](opposing_input_withdrawal.md) and
[protocol](opposing_input_withdrawal_protocol.json).

## Result and plasticity

All withdrawn targets retain the reversed classification throughout the late
window, agreeing across every solver and rotated orientation: 16 nested
withdrawn-target readouts. All 16 maintained-target readouts also retain
reversal. These are controls and cell-level observations from one engineered
preparation and one selected pair, not independent developmental histories.
Native/sham remain bitwise identical with their original profiles.

Primary tighter-Radau, plus orientation, at time 370:

| Branch | Original profile | Distance from original native | Distance from opposite native | Minimum late opposite-nearer margin | Change from own time-280 profile |
|---|---|---:|---:|---:|---:|
| Maintained | G-rich, site 1 | 0.48574 | 0.03240 | 0.45335 | <1e-12 |
| Maintained | N-rich, site 2 | 0.85878 | 0.41622 | 0.44256 | <1e-12 |
| Withdrawn | G-rich, site 1 | 0.47424 | 0.00265 | 0.47159 | 0.02985 |
| Withdrawn | N-rich, site 2 | 0.75635 | 0.30857 | 0.44779 | 0.16378 |

Distances and margins use invariant-bound-normalized four-variable RMS.
After withdrawal, the two cells retain positive directed G/N margins of
0.34094/0.22473 and 0.53919/0.71559. Thus the result is not an ERK-only response
or a nearness sign without marker reversal. Nevertheless, both cells adjust
after release, particularly site 2. Retaining a reversed classification is not
an unchanged molecular profile or exact adoption of the opposite reference.

Actual final ligand concentrations in the withdrawn targets are 0.0732034 and
0.0640214; natural receptor inputs are active. At release, occupancy changes
by +0.0355534 and -0.0322958. This verifies a real change in the modeled pathway
input, rather than a nominal withdrawal that leaves the clamp in place.
Maximum untargeted-cell profile response relative to native is about 0.32394
in both challenged branches. The surrounding network was also changed by the
challenge and remains responsive during the follow-up.

![Common challenge and matched withdrawal branches](images/opposing-input-withdrawal.png)

## Numerical acceptance and provenance

All 175 targeted tests pass, including natural-input RHS/Jacobian restoration,
common-state forks, inherited intervention targets and mutually exclusive
readout rules. The 32 continuations complete in 26.94 seconds on two
single-thread CPU workers. All **600 numerical gates** and **2,770 independent
saved-array checks** pass. The independent reader reconstructs every gate and
readout without additional integrations.

Maximum normalized physical path discrepancy is 4.21e-10, positive-log error
6.43e-9, internal ligand-budget residual 6.19e-15 and rotation discrepancy
2.05e-11. Initial states and budgets are exact source copies, maintained and
withdrawn starts match bitwise, native/sham paths match bitwise, and withdrawal
changes only the intended receptor-input contribution at the initial fork.
All occupancy, physical-box, initial-reversal and reference-separation checks
pass. Parent artifacts, producer sources and case hashes are preserved.

No new prefix, root finding, fit, dose/timing sweep, division, mechanical run,
fresh history or experimental comparison was added. The source challenge is
reused, not reintegrated. Data and immutable receipts are on data4.

## What this establishes and what remains open

The same natural input law and contact graph support distinct observed outcomes
after different chemical histories over this window: the native network keeps
its original profiles, while the challenged network retains reversal after the
external occupancy override is removed. This is evidence for history dependence
in the coupled regulatory–ligand system. A finite trajectory does not prove
asymptotic multistability or indefinite commitment.

The environment is not restored to its prechallenge state when the input is
withdrawn. Other cells and ligand pools carry challenge history, so persistence
cannot yet be assigned to the selected cells' intracellular feedback alone.
The imposed bounded occupancy is also an input ceiling, not a calibrated or
proven physically attainable ligand treatment. No observation model connects
these G/N activities to measured embryo fate, and geometry remains fixed.

**Next discriminating test:** cross the selected cells' intracellular states
(native versus reversed) with the rest of the coupled network's starting state
(native versus challenge-remodeled), then let full natural ligand dynamics
operate. That bounded common-graph comparison would separate the sufficiency
of target state from dependence on a remodeled background. It would still be a
network-context test, not an isolated-cell or living-embryo identity claim.
Further duration refinement alone would not resolve this attribution question.

Artifacts: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/opposing-input-withdrawal-v1/`.
