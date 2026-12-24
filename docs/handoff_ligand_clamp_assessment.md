# Does changing ligand drive the long post-pulse settling time?

Holding ligand fixed at handoff gave different answers for the two pulses. GATA6 still took hundreds of hours to settle in **all 235 high-pulse targets**. ERK settled faster in **all 142 low-pulse targets**, including the seven cells in preparation 30 that previously took the longest. All 40 preparations retained their original marker outcomes under the clamp.

| Simulated hours after handoff | High pulse · GATA6 relaxation | Low pulse · ERK relaxation |
|---|---:|---:|
| Recorded ligand, target median (range) | 328 (325–496) | 186 (154–504) |
| Fixed ligand, target median (range) | 329 (325–674) | 79 (67–183) |
| Targets taking at least 200 h, recorded → fixed | 235/235 → 235/235 | 44/142 → 0/142 |
| Time for the same previously slowest targets, recorded → fixed | 496 → 674 h (14 targets) | 504 → 98 h (7 targets) |
| Last time all four intracellular rates settled, recorded → fixed | 496 → 674 h | 504 → 187 h |
| Settled marker profile under both schedules | 235/235 double-positive | 142/142 GATA6-dominant |

Each target received its own incoming single-cell ligand concentration at the +160 h high-pulse handoff or the +125 h low-pulse handoff. The clamp kept that concentration fixed thereafter. The comparison used the same pulse history, target state and initial receptor input in both arms. A variable settled at the first hour when its absolute normalized rate fell below 10⁻⁶ per model time unit in both paired recipients and stayed below that limit at every hourly reading through +1440 h after withdrawal. Whole-circuit marker settlement additionally required 25 consecutive hourly readings in the specified marker band and low drift in all four intracellular variables. [Registered protocol](handoff_ligand_clamp_protocol.md)

## How the delay changed within preparations

**After the high pulse**, the typical target time shifted by only one hour, but the slowest targets took 178 hours longer under the clamp. The 14 slowest cells belonged to preparations 26 and 45 under both schedules. Comparing each preparation’s last target, the clamp shortened the time in five preparations, preserved the hour in 18 and lengthened it in 17. The median paired change was zero hours. Slow GATA6 relaxation can therefore persist under a constant receptor input in this circuit. The test leaves open which intracellular interaction sets its timescale.

**After the low pulse**, the last ERK settling time decreased by 321 hours across the cohort. The seven previously slowest cells in preparation 30 settled 406 hours sooner. Under the clamp, the last cells to settle ERK were 16 targets in preparations 26 and 45 at hour 183. Each preparation’s last target settled ERK at least 49 hours sooner, with a median paired reduction of 113.5 hours. The original ligand trajectory therefore prolonged the ERK response in every preparation. The clamp changes both the later ligand levels and their time course, so identifying a particular feature of the trajectory would require another comparison.

![Recorded and clamped ligand and the resulting intracellular rates in a previously slow target from each pulse direction.](figures/handoff_ligand_clamp.png)

The figure shows the first target by preparation and cell ID among those tied for slowest in the earlier recorded-ligand test for each direction. The dots mark the first hourly readings after which the monitored rate stayed below the dotted threshold. The input is expressed in model concentration units. The rate is normalized to that variable’s scale per model time unit.

## Numerical checks

- Independent full 16-cell RK45 simulations on the fine formation inputs agreed with the focal DOP853 runs on every target’s primary variable settling hour, whole-circuit settling hour, final marker state and hourly marker bands. The maximum normalized difference between the clamped trajectories was below 10⁻⁸.
- The coarser formation timestep gave the same cohort maxima of 674 and 183 hours. Six common high-pulse targets differed by up to 3 hours and three common low-pulse targets by up to 9 hours for the monitored variable. The coarser input supplied 141 low-pulse targets. All common targets reached the same final marker states under both timestep choices.
- The ordering of the cohort maxima held with tenfold looser and tighter drift limits. At 10⁻⁵, recorded → fixed gave 377 → 499 h for GATA6 and 416 → 166 h for ERK. At 10⁻⁷, the corresponding results were 614 → 847 h and 593 → 201 h. The exact hours depend on the chosen drift threshold.

[Paired preparation results](../archive/study-reviews/2026-11-25-handoff-ligand-clamp/paired_preparations.csv) · [Individual targets](../archive/study-reviews/2026-11-25-handoff-ligand-clamp/paired_targets.csv) · [Numerical assessment](../archive/study-reviews/2026-11-25-handoff-ligand-clamp/assessment.json) · [Registration](../archive/study-launches/2026-11-25-handoff-ligand-clamp/registration.json) · [Hourly trajectory manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/handoff-ligand-clamp-v1/run.json)
