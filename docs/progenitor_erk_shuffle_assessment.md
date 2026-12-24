# Does two-way replenishment depend on which cells carry the ERK gains?

**Yes. In the adapted simulations, preserving which marker classes carried which ERK sensitivities retained most of the native two-way response.** The native gain assignment replenished either depleted state in 50.0% of eligible preparations. Reassigning the very same gains freely among cells reduced success to 14.8%. When the same gains were reassigned only among survivors of the same starting marker class, success was 47.7%.

## What changed in a shuffle?

Each trial started from a copy of the same 16 cells, including their continuous GATA6, NANOG, receptor and active ERK levels, their cell indices, and the pool of shared ligand. We reassigned the preparation's 16 ERK sensitivities immediately before depletion. For a given assignment we removed two GATA6-high cells in one copy and two NANOG-high cells in another, always using the same target cell IDs. A third copy retained all 16 cells and supplied the intact sham for both challenges. [Registered protocol](progenitor_erk_shuffle_protocol.md)

A two-way success required the same preparation and gain assignment to replenish the missing state after **each** removal. In each challenge, previously double-positive cells had to contribute a net additional cell to the depleted class relative to the assigned sham, with no tagged cell newly entering the opposite single-high class. Of 72 preparations, 68 had a surviving double-positive cell and sufficient cells for both removals. They represent 24 parent noise histories at three initial spreads. Each eligible preparation supplied one native assignment and 16 draws per shuffle condition.

| Gain assignment | Two-way successes / eligible assignments | Two-way frequency | GATA6 replenished | NANOG replenished |
|---|---:|---:|---:|---:|
| Native | 34/68 | 50.0% | 86.8% | 61.8% |
| Shuffle all gains | 161/1,088 | 14.8% | 43.8% | 36.8% |
| Keep the four designated removal gains fixed, shuffle the rest | 215/1,088 | 19.8% | 49.4% | 40.9% |
| Keep the same four fixed, shuffle the rest within each starting marker class | 519/1,088 | 47.7% | 86.8% | 59.5% |

Native exceeded unrestricted shuffling by **35.2 percentage points** (95% history-cluster interval 23.9 to 45.7). Even when both depletions left *exactly the native survivor gain multiset*, native exceeded the shuffled response by **30.2 points** (18.2 to 41.6). Which gain values left with the removed cells accounts for only part of the loss.

The cleanest class-level comparison holds the four designated removal gains fixed in both conditions. Restricting the remaining exchanges to cells with the same starting marker class increased success by **27.9 points** (15.8 to 39.0). Native exceeded this within-class shuffle by **2.3 points** (−0.7 to 5.6). The data resolve a substantial class-level effect and allow a smaller effect of assignment within classes.

The adapted cells already had an association between marker class and gain before depletion. Taking the median gain in each class per preparation and then the median across preparations gave **1.045** for GATA6-high cells, **0.975** for NANOG-high cells and **0.957** for double-positive cells. These descriptive values help interpret what a cross-class shuffle disrupts.

## Does the assignment matter in an individual preparation?

In **47/68** eligible preparations, some unrestricted shuffles succeeded and others failed, even though each preparation's starting states and gain distribution were identical across its draws. With the removal gains fixed, 55/68 preparations showed mixed outcomes. With the additional within-class restriction, only **6/68** showed mixed outcomes. Of the other 62, 29 succeeded in all 16 draws and 33 failed in all 16. Among the 34 native responders, 93.9% of within-class draws retained a two-way response. Among the 34 native nonresponders, 1.5% of those draws gained one.

![Two-way response frequencies for all 68 eligible preparations, grouped by their native response](../archive/study-reviews/2026-11-22-progenitor-erk-shuffle/assignment_responses.png)

The native mapping also mattered in the absence of depletion. At least one cell changed its marker class in 978/1,152 unrestricted intact shams and 944/1,152 removal-fixed shams. The native shams (0/72) and the within-class shams (0/1,152) retained their marker classes. The two-way score uses the sham with the same gain assignment in each case.

## What happened to the population proportions?

The table gives the fraction of the original NANOG-high share displacement that closed. For each preparation we first averaged its shuffle draws, then took the median across the 72 displaced preparations for that depletion. The sham-adjusted columns instead measure the residual discrepancy from the matched intact sham, using the same initial displacement as denominator.

| Assignment | Original gap, GATA6 loss | Original gap, NANOG loss | Sham-adjusted, GATA6 loss | Sham-adjusted, NANOG loss |
|---|---:|---:|---:|---:|
| Native | 54.5% | 54.2% | 54.5% | 54.2% |
| Shuffle all | 67.5% | 47.4% | 64.3% | 63.3% |
| Removal gains fixed | 69.7% | 52.2% | 60.7% | 67.7% |
| Within each class, removal gains fixed | 54.5% | 54.2% | 54.5% | 54.2% |

After unrestricted shuffling, a population often recovered some of its GATA6-depletion gap even though its tracked double-positive cells failed the two-way test. The population ratio counts all single-high cells. Two-way replenishment specifically credits the double-positive cells' contribution beyond their matched shams in both challenges.

## Numerical verification

All 10,584 trajectories passed the registered settling checks. Seventy-one preparations settled by time 2,600 and one by 2,800. Extending it left every two-way call unchanged. All native replays agreed with their original endpoint marker classes at time 600, with a maximum normalized trajectory difference of 8.49 × 10⁻⁸. All 54 independent Radau integrations of shuffled trajectories agreed on endpoint marker classes, with a maximum normalized difference of 2.03 × 10⁻⁹. The maximum relative ligand-budget error was 1.85 × 10⁻¹². An integer-key formatting error in the first JSON export was corrected and the complete scoring audit rerun. [Numerical results](../archive/study-reviews/2026-11-22-progenitor-erk-shuffle/result.json) · [Per-preparation scores](../archive/study-reviews/2026-11-22-progenitor-erk-shuffle/preparations.json.gz) · [Simulation trajectories](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-erk-shuffle-v1)

## Scope

Adaptation allowed continuous states to develop in the presence of their native gains. The shuffles test what happens when that association is disrupted in this fixed-state, shared-ligand model. All marker classes were protected together in the within-class control, so the contribution of each class remains open. The ERK gain distribution is a model input. The history-cluster intervals carry repeated spreads together. Conditional Monte Carlo standard errors from sampling 16 permutations per preparation were 1.0, 1.1 and 0.4 percentage points for the unrestricted, removal-fixed and within-class success frequencies.
