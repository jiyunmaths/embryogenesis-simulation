# Can the two original competitors restore the hydraulic delay in 1303?

**Restoring both starting sizes reproduced the original delay in 0/16 shuffled backgrounds at either deadline.** At 1× conductance, sustained dominance began between times 12.6 and 33.6 with both sizes restored (median 19.9), compared with 71.6 in the fully area-ranked tissue. By time 360 every double-restoration run passed at 0.350× or below. The area-ranked reference needed 0.550×.

| Initial sizes restored | Missed time 36 at all settings through 1× | Needed at least 0.550× by time 360 | Median onset at 1× | Original pair occupied the top two positions at 1×, time 36 |
|---|---:|---:|---:|---:|
| Neither (full shuffle) | 3/16 | 0/16 | 17.6 | 0/16 |
| 73–98 alone | 1/16 | 0/16 | 21.1 | 1/16 |
| 77–97 alone | 2/16 | 0/16 | 19.0 | 0/16 |
| Both | 0/16 | 0/16 | 19.9 | 0/16 |

The median lowest tested conductance was 0.700× by time 36 and 0.275× by time 360 in all four arms. With both sizes restored, the time-360 minima were 0.200× in four backgrounds, 0.275× in seven and 0.350× in five. The numbers inside the circles below count placements. The vertical positions show ordered conductance settings.

![Conductance thresholds in the 16 paired backgrounds, with each original starting volume restored separately and then together](competitor_thresholds.png)

## Which pockets competed?

With both volumes restored, 73–98 led at time 36 in eight backgrounds, 77–97 in five, and another contact in three. In none of the 16 were 73–98 and 77–97 simultaneously the two largest pockets. Their starting sizes often helped select the winner. Reproducing their long competition required features of the wider starting arrangement on this network.

The early delays from fixing one size occurred in different placements from the three unrestricted delays (shuffles 1, 3 and 13). Restoring 73–98 alone introduced one early delay in shuffle 16. Here the original two contacts held 73.8% and 25.1% at time 36, followed by dominance at 38.0. Restoring 77–97 alone introduced two early delays in shuffles 8 and 14, with dominance at 46.0 and 40.2. Each of these three single-contact exceptions passed at 0.425× by time 360. Restoring both eliminated all three unrestricted early delays and introduced none. The test measures sufficiency of the two starting volumes across sampled backgrounds. It leaves open which other contacts sustained the slow competition and whether either focal volume is necessary in the original arrangement.

## What was held fixed

The contact between cells 73 and 98 began with the largest matched volume, 1.03026 times the mean. The contact between cells 77 and 97 began fourth, at 1.02538 times the mean. We returned these volumes to their original contacts, individually and together, using the same 16 [fully shuffled controls](../2026-12-02-shuffled-pocket-sizes/assessment.md). Each single intervention exchanged two starting volumes. In every double intervention the two exchanges were disjoint, so the other 329 contacts kept their paired control assignments. Both pockets remained free to grow and drain throughout the simulation.

In the fully area-ranked reference, the same two contacts held 50.8% and 48.2% of retained water at time 36 at 1× conductance. One pocket first achieved sustained 80% dominance at time 71.6. None of the tested conductances through 1× passed by time 36. The lowest passing conductance by time 360 was 0.550×, with dominance beginning at 335.6.

We counted an early delay when no tested setting through 1× passed by time 36. A late delay at least as large as the reference required every tested setting below 0.550× to miss time 360. We distinguished exact threshold matches from cases needing still more conductance. A joint delay means the same shuffled background met both criteria. The model required one pocket to hold at least 80% of retained water for three consecutive readings 0.2 units apart, all by the deadline, with at least half the initial water present. The grid spacing limits the precision of each threshold. Model time and conductance remain uncalibrated to an embryo. [Protocol](protocol.md)

## Numerical checks

The 48 interventions covered 500 conductance settings and 792 deadline comparisons. Re-scoring the saved trajectories also verified the 16 paired controls (164 settings, 266 comparisons). One intervention needed tighter integration to meet the endpoint-share tolerance. For shuffle 11 with 77–97 restored, at 0.275× and time 360, extra-fine BDF and independent LSODA both gave a 99.286% leading share and onset at 260.0. All 12 independent first-permutation boundary checks on the interventions passed. The time-36 short replays verified focal shares and top-two identities in all 64 control and intervention assignments, all minima were resolved, and relative water-budget residuals stayed below 7.2 × 10⁻¹⁴ in the ladders. Twelve existing hydraulic tests passed.

[Per-placement outcomes and paired comparisons](results.json) · [Threshold distributions](competitor_thresholds.png) · [Simulation](pockets.py) · [Trajectory audit](score.py) · [Data4 permutations, trajectories and pocket shares](</mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-1303-fixed-competitor-sizes-v1>)
