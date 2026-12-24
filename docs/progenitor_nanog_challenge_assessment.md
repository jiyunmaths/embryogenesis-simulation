# Does an opposing pulse redirect the earliest GATA6-high response?

**All 23 tagged cells settled double-positive after a one-unit block of ERK activation.** All 23 matched unpulsed copies settled GATA6-high. At challenge onset, every cell was still double-positive, even though its earlier exposure to higher ligand was already sufficient to carry it to GATA6-high under its original signal. The experiment tests how easily that emerging response can be redirected.

## Duration determines the outcome

Each row follows the same cells from 13 simulated histories. The block started immediately at each tag’s earliest successful tested exposure, which ranged from 16.391 to 46.875 model time units after GATA6-high depletion. ERK already present continued to deactivate. At withdrawal, native ERK sensitivity returned and the cell continued to receive the original tissue’s ligand at the corresponding time after depletion. All four cell variables were continuous across both changes. One model unit, the GATA6 decay time, was the prespecified primary pulse. [Protocol](progenitor_nanog_challenge_protocol.md) · [Parent switchback experiment](progenitor_ligand_switchback_assessment.md)

| Pulse duration (model units) | Marker state at withdrawal | Settled GATA6-high | Settled double-positive | Settled NANOG-high |
|---|---|---:|---:|---:|
| No pulse | 23 double-positive at the matched start | 23 | 0 | 0 |
| 0.01 | 23 double-positive | 10 | 13 | 0 |
| 0.05, 0.25, 0.5, **1**, or 2 (each tested separately) | 23 double-positive | 0 | 23 | 0 |
| 5 | 23 outside all three marker classes | 0 | 0 | 23 |
| 20 | 23 NANOG-high | 0 | 0 | 23 |

The five-unit pulse shows why measuring after withdrawal matters. None of the 23 had reached NANOG-high when ERK activation resumed, yet all 23 subsequently settled NANOG-high. The one-unit pulse was sufficient to prevent the expected GATA6-high outcome in every tag. A longer exposure was required to induce NANOG-high on this schedule. The grid brackets the observed change between two and five units. The precise transition duration for each tag remains open.

## Which cells recovered?

At 0.01 units, the ten tags that still reached GATA6-high were **3/3, 7/7, 10/3, 10/10, 12/13, 15/1, 21/9, 21/12, 21/13 and 23/12** (history/cell ID). The remaining 13 settled double-positive. At five and 20 units every tagged cell settled NANOG-high. The plot gives the full set of paired outcomes.

![Settled marker class for each tagged cell at each exposure duration](../archive/study-reviews/2026-11-23-progenitor-nanog-challenge/pulse_outcomes.png)

The 0.01-unit split applies at each cell's earliest *tested* successful higher-ligand exposure. The prior search resolved each such transition to a bracket of at most 0.25 units. Cells can therefore begin at slightly different distances beyond their individual transitions. This experiment does not separate that difference from intrinsic differences in sensitivity. Resistance of a cell that has already spent time in the GATA6-high state remains open.

## Numerical verification

All 207 cell–duration comparisons passed with two independent receiver solvers. The largest normalized path difference was 3.31 × 10⁻⁹. All unpulsed trajectories reproduced their archived parent within 7.78 × 10⁻¹⁰. All endpoints settled by absolute model time 2,600. A separate reader reconstructed every release and settled class from the saved concentrations. It also checked the exact active-ERK decay law during the block, with maximum absolute error below 6 × 10⁻¹³. These results are conditional on the selected 23 cells, their paired ligand histories and the specified inhibition. [Numerical results](../archive/study-reviews/2026-11-23-progenitor-nanog-challenge/result.json) · [Per-cell recount](../archive/study-reviews/2026-11-23-progenitor-nanog-challenge/recount.json) · [Saved trajectories](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-nanog-challenge-v1)
