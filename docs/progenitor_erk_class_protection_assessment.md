# Whose ERK sensitivity matters for replenishing both marker states?

**The double-positive class is the strongest candidate.** Two-way replenishment occurred in 38.1% of assignments protecting double-positive gains, 31.4% protecting NANOG-high gains and 28.4% protecting GATA6-high gains. Double-positive protection outperformed GATA6-high protection. The comparison with NANOG-high protection remained uncertain, so the registered criterion for a unique winner was unmet.

| Additional class protected | Two-way successes | GATA6-high depletion succeeded | NANOG-high depletion succeeded | Two-way success with the same number protected at random |
|---|---:|---:|---:|---:|
| Double-positive | 415/1,088 (38.1%) | 77.4% | 53.6% | 266/1,088 (24.4%) |
| GATA6-high | 309/1,088 (28.4%) | 54.0% | 52.8% | 257/1,088 (23.6%) |
| NANOG-high | 342/1,088 (31.4%) | 62.8% | 51.6% | 300/1,088 (27.6%) |
| Removal cells only | 215/1,088 (19.8%) | 49.4% | 40.9% | — |
| All cells keep their native gains | 34/68 (50.0%) | 86.8% | 61.8% | — |

Protecting double-positive gains improved two-way replenishment by **9.7 percentage points** relative to protecting GATA6-high gains (adjusted interval 1.2 to 18.3) and by **6.7 points** relative to protecting NANOG-high gains (−3.3 to 16.8). NANOG-high exceeded GATA6-high by 3.0 points (−2.8 to 8.6). The intervals use paired resampling of the 24 parent histories across all spreads and an adjustment for the three class comparisons.

The biggest separation between classes came after GATA6-high depletion. Double-positive protection succeeded in 77.4% of these challenges, compared with 62.8% and 54.0% for the two single-high protection rules. After NANOG-high depletion, all three rates lay between 51.6% and 53.6%.

## Does the number of protected cells explain the result?

Protecting double-positive cells increased two-way success by **13.7 points** over protecting the same number of randomly chosen cells (adjusted interval 4.3 to 22.6). GATA6-high protection added 4.8 points (1.0 to 8.5) over its own matched control. NANOG-high protection added 3.9 points (−3.0 to 10.2). Thus double-positive cells' native gains contribute beyond what their group size alone would predict. Intact shams changed at least one marker class in 375/1,152 draws with double-positive gains protected, 841/1,152 with GATA6-high gains protected, and 814/1,152 with NANOG-high gains protected. Each depletion was scored against the sham carrying that exact gain assignment.

![Two-way response for each protected class and its size-matched random control, with paired differences](../archive/study-reviews/2026-11-22-progenitor-erk-class-protection/class_protection.png)

The intervals in the right panel resample history IDs and adjust for the three size-matched contrasts. The outcome specifically credits initially double-positive cells with replenishment. Preserving their gains can preserve their own responsiveness and the ligand environment they share with other cells. This experiment cannot separate those contributions or establish the ranking in embryos.

## What the comparison measures

Each adapted preparation started with the same 16 cells, their continuous marker and signaling states, a shared pool of ligand and their original distribution of ERK sensitivities. In each draw, the two GATA6-high and two NANOG-high cells selected for possible removal kept their own gains. We protected one additional starting marker class by leaving the individual gain on every cell of that class. The remaining cells exchanged gains at random. A separate control protected an equal number of randomly chosen cells. In each challenge the surviving cells retained exactly the same set of gains across all rules. [Registered design](progenitor_erk_class_protection_protocol.md)

We removed two GATA6-high cells from one copy, two NANOG-high cells from a second copy, and kept a third copy intact. All three used the same assignment. Initially double-positive cells had to make a net additional contribution of at least one cell to the missing state relative to their matched intact control, with no tagged cell newly entering the opposite single-high state. Two-way replenishment required success in both copies. Four of the 72 preparations lacked double-positive cells and contributed only to the intact-control and numerical checks. The remaining 68 preparations came from 24 parent histories at three spreads and contributed 16 draws each.

Among eligible preparations, the median number of extra cells protected was three for the double-positive class (range 1–7), four for GATA6-high (1–6), and five for NANOG-high (3–6). Class protection keeps both the class's share of the gain distribution and the precise gain carried by each member. This design estimates the effect of protecting a class as a group. The other cells can still influence the response through the shared ligand.

## Numerical checks

All 19,353 unique trajectories passed the registered checks. Repeated permutations were scored with their original weights, giving 20,736 nominal trajectories. Of 6,451 unique assignments, 6,448 settled by time 2,600, one by 3,000, and two by 4,000. The extensions changed zero two-way calls. All 27 independent solver checks agreed on endpoint marker classes, with a maximum normalized trajectory discrepancy of 1.80 × 10⁻⁹. The maximum relative ligand-budget error was 3.30 × 10⁻¹². All 185 assignments that reproduced their paired removal-only control also reproduced its scores. [Numerical results](../archive/study-reviews/2026-11-22-progenitor-erk-class-protection/result.json) · [Per-preparation scores](../archive/study-reviews/2026-11-22-progenitor-erk-class-protection/preparations.json.gz) · [Trajectories](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-erk-class-protection-v1)

