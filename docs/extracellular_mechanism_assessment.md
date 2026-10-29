# What extracellular removal changes: completed mechanism test

**Both clearance and transport routes matter, with different consequences in
different histories.** Removing ligand decay from empty spaces restores the
four selective recoveries in history 1101. In history 1103, the indirect routes
through those spaces suffice to remove the two recoveries seen after deleting
space. A single universal clearance-only explanation is therefore unsupported.

## Scope and numerical acceptance

This [registered study](extracellular_mechanism.md) uses the same three frozen
mature preparations, histories 1101–1103, with broader transport and fast
responses (tau_G=tau_F=0.1). Thirty-six selected removals include high, low and
mixed pairs; each receives two new controls. All **72 paired comparisons**,
144 new population paths and three baseline replays pass. There are **three
existing histories, zero new histories**, not 72 independent biological trials.
The earlier excluded source-clock comparison remains excluded.

The three-worker CPU run completed 294 integrations in **39.6 seconds**
and saved 22.0 MB on data4. Sixty-one focused tests pass.
The [separate saved-data audit](../archive/study-reviews/2026-10-28-extracellular-mechanism/review.py)
reconstructs all 147 new paths, amount accounting, matching interventions,
RHS/Jacobians, endpoint stability, categorical outcomes and expression distances.
It uses 576 independent transport linear programs for the continuous metric.
Maximum solver log discrepancy is 1.24e-06 (limit 1e-5),
source-clock discrepancy 0.000833312 (limit 0.01), and
replay discrepancy 6.66e-15. No horizon, pairing or tolerance changed.
All three threshold-band outcomes and final labels agree across numerical repeats.

## Four comparisons separate the effects

- **D: delete space**, the accepted parent intervention; remove cells, their
  extracellular sites and incident edges.
- **R: retain space**, the accepted reference; remove cells and secretion,
  keeping extracellular routes, capacity, ligand and decay.
- **Z: zero vacant decay**, new; identical to R except that ligand no longer
  decays at the two empty sites. Remaining occupied sites still degrade it.
- **K: reduced routes**, new; identical initial state and capacities to D, with
  indirect connections through empty sites added by exact stationary network
  elimination (Kron reduction).

R versus Z isolates vacant-site degradation. D versus K isolates the additional
routes. Z versus K preserves stationary occupied-cell equations but changes
transient storage in the empty sites. The reduction is exact at steady state;
it is not an exact reduction of finite-time dynamics.

Each entry below is **categorical / continuous improvements out of eight
selected high- or low-profile removals**. Mixed removals are separately included
in the full audit. The fractions describe nested cases, not population rates.
Categorical improvement means restoration or partial improvement of the N-high
fraction relative to the sham counterfactual. Continuous improvement means a
settled joint log-N/log-G distribution closer to the sham than unchanged
survivors would be, by the declared positive margin at all four numerical repeats.

| History | D: delete | R: retain | Z: no vacant decay | K: indirect routes |
| --- | ---: | ---: | ---: | ---: |
| 1101 | 4 / 4 | 0 / 0 | 4 / 4 | 4 / 4 |
| 1102 | 0 / 1 | 0 / 0 | 1 / 1 | 1 / 1 |
| 1103 | 2 / 2 | 0 / 0 | 0 / 0 | 0 / 0 |

**History 1101:** all four selected G-high removals regain recovery when decay
in the empty compartments is disabled. All four new recoveries also pass the
continuous metric and all three type-threshold bands. The reduced-route model
reaches the same outcomes. Retained decay is therefore sufficient to block these
recoveries in this matched comparison; indirect routes alone do not block them.

**History 1102:** removal [21,27] becomes categorically restored in Z and K,
with improvement under all thresholds. Its deleted-space endpoint already moved
closer in continuous expression but was categorically unresolved. This is an
improvement in categorical resolution, not the first evidence of any continuous
compensation in this history. The other seven selective removals do not recover.

**History 1103:** deleting space produces two recoveries, [15,21] and [21,25].
Neither recovers in Z or K, and their expression distributions move farther
from the sham. D versus K changes only the transport routes, so those routes
are sufficient to remove recovery here. The [21,25] new endpoint is stationary
but unresolved under the primary binary thresholds; it is not a numerical
failure or a continuously improving distribution hidden by the cutoff.

Across all 36 removals, including mixed pairs, each new arm has five continuous
improvements and 31 movements farther from the sham. There are
8 threshold-sensitive new paired classifications.
All continuous endpoints are settled. The ten new categorical restorations
(five in each arm) are also continuous improvements. Preserved composition
counts can still accompany expression moving farther away.

## What the equations establish

For fixed secretion, eliminating vacant extracellular variables from the
linear amount balance gives an exact operator on living-cell sites. With zero
vacant decay, this is a conservative Laplacian with added indirect routes. With
vacant decay, the stationary signal response decreases entrywise: a positive
source supplies less ligand to every receiving cell than on the same network
without vacant decay. The reduction with decay changes both effective routes
and loss; its difference is not merely a diagonal sink.

The inequality follows directly from the resolvent identity. Let H_0 be the
full amount operator without vacant decay, B=M_E C the source injection, and
Q the diagonal matrix containing the vacant capacities (zero on occupied sites).
Then H_1=H_0+Q and

$$
F_1-F_0=-H_1^{-1}QH_0^{-1}BN\leq 0.
$$

Both inverses are entrywise nonnegative for this connected diffusion network
with positive loss on occupied sites; Q, B and N are nonnegative. This proves
the fixed-secretion comparison without fitting the nonlinear outcomes.

The audit checks both source clocks in all 276 previously qualified removal
contexts: **552 matrix checks**, many sharing the same geometry. Full and reduced
stationary responses agree to maximum absolute error
2.22e-16. The removed sites contain 12.42–12.59% of
extracellular capacity. Preserving their indirect routes adds 6.23–13.16% to the
total conductance among surviving sites, relative to deleting the sites. Under
unit secretion by each survivor, retained decay lowers stationary received
signal by 0.53–21.63% across sites in these local and extended preparations.
These are mathematical checks and model effect sizes, not measured embryo values.

The signal inequality holds at **fixed N**, not for the final self-consistent
nonlinear circuit. Feedback can change secretion and select different states.
That is why the nonlinear controls, rather than the inequality alone, are
needed to explain the different history-level outcomes.

## Storage changes transients but not the reached endpoints here

Z and K reach the same occupied-cell N/G endpoints in **all 36 tested contexts**;
maximum endpoint gene-log difference is 1.21e-10. Their transient gene-log
difference reaches 0.02977. Every endpoint is locally stable in its own full
system. Substituting the full zero-decay endpoints into the reduced equations
gives maximum residual 1.47e-09.

Thus finite vacant-site storage does not change the attained endpoint in this
mature fast-response sample. This does not prove equal basins or identical
transients, and does not override the earlier slow-signal, early-stage finding
that initial ligand can select different endpoints.

## Interpretation and next decision

The supported claim is **context-dependent collective regulation whose outcome
depends on where ligand is transported and removed**. It is stronger than simply
noting sensitivity to the ablation convention, but it is not autonomous cellular
memory or validated embryonic identity. These frozen N/G/F comparisons remain
separate from the live developing GM model.

Before moving this circuit into development, explicitly distinguish extracellular
ligand degradation from cell-associated uptake. Empty spaces can retain the former;
removing cells should remove the latter. The current dimensionless decay combines
them, so neither d_v=0 nor d_v=1 is established as biological truth. Define that
physical interpretation and how extracellular capacities/routes change during
movement and division; preserve both limiting conventions as structural
uncertainty until calibrated. No larger memory grid or longer horizon is justified
by these completed controls alone.

Provenance and all nested outcomes are in the [machine-readable assessment](extracellular_mechanism_assessment.json)
and [audit](../archive/study-reviews/2026-10-28-extracellular-mechanism/review.json).
