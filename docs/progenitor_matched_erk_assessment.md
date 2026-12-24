# Does variation in ERK sensitivity improve replenishment from the same starting cells?

November 22, 2026 · Matched two-cell depletions · Follow-up at 600 model time units

**Yes, within the tested circuit at this follow-up.** More preparations recruited initially double-positive cells toward whichever state was depleted when cells differed in ERK sensitivity. This held when the uniform comparator had exactly the same mean sensitivity as the surviving cells. The improvement in the original cell proportions depended on which cells were depleted. In particular, adapted preparations restored a similar median fraction of the GATA6-depletion gap under either gain assignment.

## A comparison from identical starting states

We used two sets of 72 preparations. The **original** states were sampled before exposure to variable ERK sensitivity. The **adapted** states were sampled after 600 units of exposure. For each preparation we copied all 16 cells' NANOG, GATA6, receptor and active ERK values, the shared ligand concentration and the cell IDs exactly across treatments. We removed the same two GATA6-high cells in one challenge and the same two NANOG-high cells in the other. There was no intervening relaxation.

Variable sensitivity used the prior lognormal gain assignment (nominal CV 10%). The primary uniform comparator gave every cell the mean gain of the survivors for that particular depletion. Its intact sham used the same scalar. The variable arm retained its cell-specific gains in both the intervention and sham. A second uniform control used gain one throughout. The 24 noise histories recur at three initial spreads and in both state sets. [Protocol](progenitor_matched_erk_protocol.md)

## Can the same preparation replenish either state?

Tagged cells were double-positive at time zero. A directional success required a net gain of at least one tagged cell in the depleted state relative to the intact sham, with no tagged cell newly entering the opposite state relative to its own sham counterpart. We required success in **both** depletion challenges on the same preparation. Eligibility used only the common pre-depletion census.

| Starting states | Variable ERK | Uniform at survivor mean | Uniform at gain one | Paired increase over mean-matched uniform, percentage points (95% interval) |
|---|---:|---:|---:|---:|
| Original | 12/59 | 1/59 | 0/59 | +18.6 (+9.7 to +28.8) |
| Adapted | 34/68 | 0/68 | 2/68 | +50.0 (+38.5 to +60.9) |

For original starts, 12 preparations succeeded only with variable gain and one succeeded only with mean-matched uniform gain. For adapted starts, all 34 discordant preparations favored variable gain. The intervals resample whole history IDs and retain their spreads. The comparison tests the prior gain draw for each preparation, including its association with cell state in the adapted set.

Sham tracking changes the original-start result. Switching on variable sensitivity changed at least one marker class in 67/72 intact original preparations. Counting treated-cell destinations alone yielded 5/59 two-way successes there. The matched comparison yielded 12/59 because some tagged cells would already have adopted a single-high state in the sham. Adapted variable-gain shams preserved all starting marker classes, and both counts were 34/68.

## How much of the original proportion gap closed?

The share is NANOG-high divided by all single-high cells. For each preparation we divided the reduction in its distance from the **common original share** by the gap immediately after removal. A value of 100% is exact recovery. The median initial gap is identical in both arms by construction. The last column subtracts the uniform result from the variable result **within each preparation** before taking the median.

| Start | Two cells removed | Displaced preparations | Median starting gap | Median gap closed, variable | Median gap closed, uniform at survivor mean | Median paired gain in closure, percentage points (95% interval) |
|---|---|---:|---:|---:|---:|---:|
| Original | GATA6-high | 60 | 15.0 pp | 61.5% | 0% | +61.5 (+54.5 to +63.6) |
| Original | NANOG-high | 66 | 8.3 pp | 33.3% | 0% | +34.8 (0 to +45.5) |
| Adapted | GATA6-high | 72 | 9.8 pp | 54.5% | 53.6% | 0 (0 to +39.3) |
| Adapted | NANOG-high | 72 | 8.3 pp | 54.2% | 0% | +54.4 (+53.8 to +55.0) |

For adapted starts after GATA6-high loss, 61/72 variable preparations moved closer to the original share, compared with 44/72 uniform preparations. The median paired advantage in *amount* closed was zero. After NANOG-high loss, 54/72 variable preparations moved closer, compared with 2/72 uniform preparations.

We also measured the final gap relative to where each intact sham ended, using the same initial displacement as denominator. Median paired gains in this sham-adjusted closure were +73.3 and +61.8 percentage points for original starts after GATA6 and NANOG loss respectively. The corresponding gains for adapted starts were +39.3 and +53.8 points. Returning to the original proportions and removing the residual effect of depletion answer different questions when intact controls themselves move.

## Numerical qualification

All 1,512 trajectories completed. The largest normalized discrepancy across 120 registered BDF/Radau trajectory pairs was 8.91 × 10⁻⁸ (limit 10⁻⁶), with zero endpoint class disagreements. The 420 matched parent replays reproduced every sampled marker class. Their maximum normalized physical difference was 2.34 × 10⁻⁹. Maximum ligand-budget error was 1.51 × 10⁻¹² and physical-bound violation was zero.

**The full study missed the registered endpoint-stability requirement.** An original-start variable-gain NANOG depletion changed class during the final 100 units (spread index 1, history 2). Two trajectories exceeded the normalized final-rate limit of 10⁻⁶. One was an original-start variable-gain GATA6 depletion (spread 1, history 8). The other was an adapted-start mean-matched intact sham for NANOG depletion (spread 0, history 23). The reported effects are measured at 600 units. Convergence of every preparation to a lasting composition remains open.

A post-run Radau replay of all three flagged trajectories reproduced every sampled marker class, the late change at time 505, and both elevated final rates. Excluding the affected preparations in a sensitivity check left two-way counts of 12/58 versus 1/58 on original starts and 34/67 versus 0/67 on adapted starts. [Same-horizon replay and sensitivity check](../archive/study-reviews/2026-11-22-progenitor-matched-erk/flagged_path_audit.json)

The full audit contains per-direction counts, uncertainty intervals, neutral cases, solver checks and preparation-level outcomes. [Scored results](../archive/study-reviews/2026-11-22-progenitor-matched-erk/result.json) · [Preparation-level data](../archive/study-reviews/2026-11-22-progenitor-matched-erk/preparations.json) · [Saved simulations](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-matched-erk-v1)
