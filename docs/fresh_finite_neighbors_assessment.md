# Finite evolving neighbors: completed assessment

**Distinct stable chemical outcomes persist when the neighboring cells evolve rather than being held fixed.** In the preselected contexts, two target preparations lead to different stable states in 6 of 9 withdrawal schedules for each of histories 1101/1102 and in all 9 for history 1103. The qualitative target outcomes match the clamped counterparts, although concentrations and neighbor inputs change.

[Registered design](fresh_finite_neighbors.md), [results](../archive/study-runs/2026-10-14-fresh-finite-neighbors/summary.json), [independent BDF/conservation review](../archive/study-reviews/2026-10-14-fresh-finite-neighbors/review.json), [implementation](../embryo/fresh_finite_neighbors.py).

## What is now finite and evolving

All 16 cells evolve under the model's activator–inhibitor reactions and conservative transport. The selected target is surrounded by 15 cells with their measured finite volumes and chemical concentrations. No cell concentration is clamped and no external chemical reservoir holds the neighbors at their initial state. Geometry and volumes remain fixed.

To weaken target coupling, multiply conductances on its contacts symmetrically and update the transport losses at both ends of every affected edge. Contacts among the other cells remain unchanged. With neighbors frozen this yields exactly the old target equation; letting them evolve is the new intervention. Internal transport conserves volume-weighted chemical amounts. Reactions can still produce and consume chemicals, as in the existing model.

This is a **finite reactive environment**, not a finite nutrient or energy budget. The reaction law still assumes sustained biochemical activity; depletion of an explicit metabolic resource is not modeled. Replacing the clamp therefore tests the need for externally fixed chemical concentrations, not energetic independence.

## Matched design

Use the same first selected target in each history's untouched polarity context, both source clocks, and both original stable target preparations. Neighbor concentrations start identically for the low and high preparations. Initial target preparation can change total chemical amounts; those changes are explicitly recorded, with no silent rescaling.

Cross final coupling fractions 1, 0.01 and 0.001 with ramp durations 0, 10 and 100 units. Each trajectory receives 960 units at final coupling. There are **108 new full-network trajectories**, matched to 108 accepted clamped trajectories, nested within **three independent developmental histories**. Low/high names identify the initial preparations, not prescribed identities or assumed finite-network equilibrium branches.

## Results

The primary comparison asks whether the two initial target preparations produce distinct final target states under the same finite environment and schedule. Both resulting full networks must have stationary chemistry and locally stable full chemical Jacobians. The table uses D for distinct stable target outcomes and C for convergence of the two target preparations.

| Final coupling | Ramp duration | History 1101 | History 1102 | History 1103 |
| --- | ---: | --- | --- | --- |
| 100% | 0 | D | D | D |
| 100% | 10 | D | D | D |
| 100% | 100 | D | D | D |
| 1% | 0 | C | C | D |
| 1% | 10 | D | D | D |
| 1% | 100 | D | D | D |
| 0.1% | 0 | C | C | D |
| 0.1% | 10 | C | C | D |
| 0.1% | 100 | D | D | D |

Both source clocks agree. Every trajectory settles to a locally stable chemical equilibrium. In the C cases the whole-network states also converge: fine-clock volume-weighted log RMS distances are below 8.8e-13. **Convergence does not mean a uniform tissue**: the network retains a chemical pattern, but loses the distinction between these two initial target preparations.

As a secondary comparison, every finite target remains nearer the same clamped low/high reference as its matched clamped outcome. These are nearest-reference descriptors, not assertions that the old equilibrium branches are unchanged. Finite-versus-clamped target log RMS differences reach 0.446; neighbor input changes reach approximately 37.6% relative to the initial input in fine-clock cases. These input comparisons use the same final coupling at both times; species diffusivities cancel in the relative changes. Thus labels agreeing does not mean neighboring chemistry is unaffected.

Final population contrast, SD(log activator), ranges from 1.635 to 3.333 in the fine-clock cases. The counts above are nested schedules within three selected history contexts, not independent replicate counts or a population estimate.

![Finite-neighbor outcomes](../archive/study-reviews/2026-10-14-fresh-finite-neighbors/finite-neighbors.png)

## Mechanistic implication

At full coupling, the same finite network supports distinct stable outcomes from the two target preparations in all three histories. At reduced coupling, gradual withdrawal can preserve distinct outcomes where abrupt withdrawal causes convergence in histories 1101/1102. History 1103 retains distinct outcomes across this tested subset. The earlier conditional-memory and withdrawal-rate findings therefore do not require neighbors to be held at fixed concentrations in these contexts.

This strengthens the case for **collectively sustained chemical states** in the model. It still does not establish an autonomous cell identity: the target remains coupled to other reactive cells, the entire network can reorganize, and the initial preparations are interventions. The evidence concerns frozen geometry and selected mature contexts, not inheritance through division, biological function, or full mechanical stability. General geometric transport-closure limitations also remain unresolved.

## Numerical review

Two focused tests verify symmetric incident-edge scaling, row sums, volume-weighted conservation and exact matching of the target equation to the clamped equation at identical neighbor concentrations. DOP853 and Radau independently integrate each complete two-stage trajectory, carrying their own ramp endpoints. Maximum log disagreement is 4.92e-10.

A separate implementation rebuilds transport from volume-weighted conductances and reruns **all 108 trajectories with BDF**. It independently verifies starts, initial amount changes, full-network stationarity/stability, target and network distances, reference descriptors and final classifications. Maximum BDF log discrepancy is 1.16e-8, below 1e-5. The largest tested volume-weighted net transport residual before the species diffusivity factor is 3.89e-16. This is a transport-conservation check, not a conservation claim for reactions.

All three source-clock pairs agree; maximum full-network endpoint log discrepancy is 4.83e-6, below the 1e-3 gate. Source and parent-input hashes remain unchanged. Production took 49.8 seconds with two one-thread CPU workers; review took 30.6 seconds. Original pending-review production records remain preserved; acceptance is recorded separately. Manuscript and results ledger remain unchanged. The moving GPU backend was not modified.

## Next priority

Test the decisive comparisons with **chemistry and geometry evolving together**, using the qualified GPU backend and matched frozen-geometry controls. Prioritize full-coupling maintenance and the abrupt/gradual withdrawal contrast, with a separately registered rule for applying contact modulation as geometry changes. Check actual-start backend agreement and timestep sensitivity before scientific interpretation. Broader context sampling, division/inheritance and explicit metabolic resource limits remain separate questions. No follow-up is launched here.
