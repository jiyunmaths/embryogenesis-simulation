# Retained extracellular space: assessment

**The earlier mature recovery under broader transport depends on deleting extracellular compartments together with cells.** When the space remains, that recovery disappears in the matched tests. Some early recovery survives, but its occurrence depends on timing and history. Continuous expression measurements expose additional limits of a two-profile count.

[Prospective design](retained_space.md) · [Machine-readable assessment](retained_space_assessment.json) · [Separate saved-data audit](../archive/study-reviews/2026-10-28-retained-space/review.json)

## Numerical scope

All **552 new paired comparisons** pass, covering 276 matched removals with retained and initially cleared space. Thirteen no-vacancy replays also pass. These are nested interventions on three reused histories, not new embryos. The one failed parent comparison—history 1101, extended transport, slow regulator, early removal [18,21]—remains excluded. The eleven parent preparations without eligible stages remain absent.

Fifty-three focused tests pass. The six-worker run took 194.5 seconds, used no GPU, and saved 160.4 MB on data4. It completed 2,234 solver integrations. The separate audit checks all 1,117 new saved paths, both solvers, source clocks, Jacobians, original cell mapping, secretion removal, capacity and ligand accounting, categorical outcomes and continuous measurements. It independently solves 9,056 transport linear programs to check the expression distances.

Maximum solver log discrepancy: **3.06e-06** (limit 1e-5); source-clock discrepancy: **0.005448** (limit 0.01); replay discrepancy: **8.81e-11** (limit 1e-5). Maximum intervention amount-accounting error is 3.77e-15. No simulation tolerance, stage, horizon or coefficient was changed. The [audit precision note](../archive/study-reviews/2026-10-28-retained-space/audit_precision_note.md) records tightening the independent linear program after its default precision failed the unchanged comparison assertion.

## Matched removal results

D = delete cell and extracellular compartment; R = retain the space and its ligand; C = retain space but initially clear ligand at the removed sites. All cases stop secretion by removed cells. The extracellular graph, capacities and subsequent equations are identical between R and C.

The table includes **selective removals only**, so its denominators differ from the parent tables that also included additions. “Categorical improvement” is restoration or partial improvement relative to the sham counterfactual. “Continuous improvement” means a settled expression distribution is closer to its full sham than the surviving-cell counterfactual, with a positive reduction at all four solver/source-clock evaluations above the declared 1e-4 guard. No gene-expression type threshold enters the latter metric. Neither count is a population success rate.

### Early, broader transport

| History | Timing | Selected removals | Categorical D / R / C | Continuous D / R / C |
| --- | --- | ---: | --- | --- |
| 1101 | Fast responses | 7 | 4 / 2 / 2 | 2 / 2 / 2 |
| 1101 | Slow G | 4 | 3 / 1 / 1 | 2 / 1 / 1 |
| 1101 | Slow F | 5 | 4 / 0 / 1 | 3 / 0 / 1 |
| 1101 | Both slow | 7 | 4 / 2 / 3 | 2 / 2 / 3 |
| 1102 | Fast responses | 5 | 4 / 1 / 1 | 4 / 1 / 1 |
| 1102 | Slow G | 5 | 5 / 0 / 0 | 5 / 0 / 0 |
| 1102 | Slow F | 5 | 1 / 1 / 1 | 1 / 0 / 0 |
| 1102 | Both slow | 5 | 5 / 1 / 0 | 5 / 1 / 0 |
| 1103 | Fast responses | 5 | 1 / 1 / 1 | 2 / 1 / 1 |
| 1103 | Slow G | 5 | 1 / 0 / 0 | 2 / 0 / 0 |
| 1103 | Slow F | 5 | 2 / 1 / 1 | 3 / 1 / 1 |
| 1103 | Both slow | 5 | 3 / 0 / 0 | 4 / 0 / 0 |

The previous all-timing early-regulation observation does not generalize to retained space. Some early cases still improve, including with both responses slow in histories 1101 and 1102, but entire selected panels now show no improvement. In history 1102 with slow signal, the primary fraction improves partially in one removal while the full expression distribution moves farther from its sham. A better high/low count alone is insufficient evidence of broader recovery.

### Mature, broader transport

At each of the four timing settings, history 1101 changes from **4/8 categorical improvements with deleted space to 0/8 with retained space**, and history 1103 from **2/8 to 0/8**. History 1102 stays at 0/8. Clearing the residual ligand does not restore any of these mature recoveries. No broader-transport mature removal—selective or mixed—moves the continuous expression distribution closer under either retained-space arm.

The weaker-transport history-1103/slow-signal preparation is an explicit exception: removal [19,30] produces one mature improvement out of eight selective removals in both retained and cleared arms, supported by the continuous metric. Its stricter 0.15/0.85 categorical score is unresolved, so it should not be presented as threshold-independent binary restoration. This preparation was already separately eligible; no extra stage or horizon was selected.

## What the continuous measurements add

In the 579 numerically qualified parent pairs, 96 move closer to the sham expression distribution, 456 move farther, 26 shams are unchanged within the guard, and one remains unsettled. All 88 categorical restorations move closer, but **six of seven qualified partial categorical improvements move farther**. Seven of the 42 categorically unresolved cases nevertheless show a settled continuous improvement. Thus incomplete assignment to N-high/G-high is not automatically lack of an interpretable response.

In the new retained-space arms, 21 of 552 nested comparisons move closer and 531 farther; all meet the continuous settling requirements. The 21 categorical restorations are the 21 continuous improvements. Two partial categorical improvements move farther. The 314 cases with unchanged composition error and 150 cases preserving the closest attainable composition nevertheless move farther in expression space. “Unchanged” is a statement about the count/error, not unchanged cells or an invariant profile distribution.

There are 38 threshold-sensitive new categorical outcomes, including the two weak-transport restorations noted above. The continuous result avoids high/low cutoffs but still depends on a declared measurement: equal-cell-weight Wasserstein distance in equally weighted log-N/log-G coordinates. Marginal distances and cell-matched RMS responses are retained in the machine-readable audit. Closer distribution is not identity, restored cell number, biological function or an experimentally calibrated effect size.

## Residual ligand can select a different endpoint

Retained and initially cleared space converge to different locally stable endpoints in **eight selected early contexts**: two nested in history 1101 and six in history 1102; none in history 1103. All eight use the slower signal response. The other 268 comparisons agree at the endpoint to maximum gene-log discrepancy 1.62e-11, despite possible transient differences. The smallest maximum gene-log difference among the eight distinct outcomes is approximately 4.97 across the numerical repeats.

Because the post-removal equations and extracellular graph are identical in these two arms, the initial ligand can change which locally stable endpoint is reached. This supports basin selection within the frozen model. It does not establish irreversible commitment, autonomous memory, the frequency of such events in embryos, or a complete map of attractors. Signal clearing can help or impair recovery in different contexts; it is not a generally beneficial intervention.

## Interpretation and next decision

Deleting compartments changes exchange paths and removes ligand-degrading capacity as well as removing cells. Retaining these spaces changes the environment in which the same regulatory circuit acts. The matched comparisons therefore identify a dependence on the extracellular-removal convention, not a universal intrinsic population-regulation mechanism. They do not yet separate the contribution of altered exchange routes from that of retained degradation capacity.

Both removal conventions are abstract frozen approximations. Retaining space does not prove biological realism: actual extracellular volume, clearance, flow and wound closure can change after ablation. The correct conclusion is conditional collective regulation and context-sensitive expression, not that one proxy has validated embryonic cell identities.

Before adding the new circuit to moving 3D development, use the linear extracellular balance to separate exchange-route changes from loss of degrading capacity, then decide how extracellular space should change during cell removal and division. Prefer this bounded mechanistic/theoretical check to another long memory or parameter grid. Retain continuous profiles alongside the categorical observations.

Protocol SHA256: `7d5677b6a15d16c686ed3848735aa8aa7da8c53fcce490f10cd1185beb3bace5`.
Summary SHA256: `6e1281dd0496b3ca94ce0a34481a91a63dfd1600f5941ff169cb396caff9afe6`.
