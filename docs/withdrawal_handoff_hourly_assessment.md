# How long does the whole-preparation ligand need to act after withdrawal?

After the high pulse, switching to single-cell ligand at **+160 simulated hours** let all 235 NANOG-origin targets eventually settle double-positive. After the low pulse, **+125 hours** let all 142 GATA6-origin targets recover GATA6 dominance. These were the earliest successful hourly handoffs in the tested +120 to +168 interval across the same 40 preparations. Every later handoff in that interval also succeeded. A single schedule for both pulse directions therefore needed **+160 hours** on this grid.

| Whole-preparation ligand through | High pulse, eventual double-positive | Low pulse, eventual GATA6-dominant |
|---|---|---|
| +120 to +122 h | 0/235 targets, 0/40 preparations | 120/142 targets, 37/40 preparations |
| +123 or +124 h | 0/235, 0/40 | 126/142, 38/40 |
| +125 to +158 h | 0/235, 0/40 | 142/142, 40/40 |
| +159 h | 208/235, 36/40 | 142/142, 40/40 |
| +160 to +168 h | 235/235, 40/40 | 142/142, 40/40 |

A preparation passed when every tagged cell finished in the specified marker state from both matched pulse-recipient checkpoints. After the **48-hour high pulse**, a handoff at +158 left every target NANOG-dominant. At +159, just 27 targets in preparations 25, 26, 30 and 45 still settled NANOG-dominant. After the **24-hour low pulse**, 16 targets in preparations 26 and 45 still settled double-positive at +124. Those two preparations were among the last to respond in both directions.

![Number of preparations in which every target attained the specified endpoint across hourly handoffs near each boundary. The panels use different vertical ranges.](figures/withdrawal_handoff_hourly.png)

The signal after the handoff was the matched single-cell ligand trajectory at the same time since withdrawal. All targets continued to receive ligand. The reported hour measures how much of the early whole-preparation signal sufficed for the later endpoint. We scored settlement after +1440 hours using 25 consecutive hourly readings in one band and low final drift in all four target variables. Double-positive required both NANOG and GATA6 at or above 25% of their reference maxima. GATA6 dominance required GATA6 at or above 80% and NANOG at or below 10%. The +960-hour readout gave the same two handoff thresholds. At +480 hours, neither direction met its all-target settlement criterion at any tested handoff. The exposure duration and time to settlement answer different questions. These thresholds describe the prescribed ligand replays in this cohort of modeled preparations.

## Numerical checks

- Both adaptive solvers agreed on every fine-timestep target at all three scoring horizons. The coarser formation timestep gave the same endpoint classes for all common targets across all handoff times. It supplied 141 eligible low-pulse targets compared with 142 in the primary cohort.
- A gradual four-hour handoff centered on each nominal cutoff gave the same individual classes and the same thresholds. No target lost final success at a later tested hour. The two recipient checkpoints agreed throughout the grid.
- The uninterrupted controls and the +120 and +168 handoffs reproduced the earlier study at all three horizons. The largest normalized endpoint discrepancy across these comparisons was below 3 × 10⁻¹¹.
- An independent solver advanced all 16 cells from withdrawal, substituting the focal receptor input while its neighbors signaled normally. It reproduced all 1,508 paired target–recipient–handoff endpoint scores across +159/+160 (high) and +124/+125 (low), with zero disagreements in the final 25 hourly readings. The maximum normalized endpoint difference was below 8 × 10⁻¹⁵.

[Registered protocol](withdrawal_handoff_hourly_protocol.md) · [Registration](../archive/study-launches/2026-11-25-withdrawal-handoff-hourly/registration.json) · [Hourly counts](../archive/study-reviews/2026-11-25-withdrawal-handoff-hourly/hourly_counts.csv) · [Preparation thresholds](../archive/study-reviews/2026-11-25-withdrawal-handoff-hourly/preparation_thresholds.csv) · [Individual targets](../archive/study-reviews/2026-11-25-withdrawal-handoff-hourly/target_thresholds.csv) · [Full-tissue checks](../archive/study-reviews/2026-11-25-withdrawal-handoff-hourly/tissue_audit.json) · [Raw data manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/withdrawal-handoff-hourly-v1/run.json)
