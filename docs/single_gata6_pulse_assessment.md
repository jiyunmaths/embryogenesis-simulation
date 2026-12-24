# A GATA6-origin cell stays NANOG-dominant after its own low-ligand pulse

**All 142 GATA6-origin targets reached NANOG dominance at the hour-20 reading of a 24-hour pulse. None recovered GATA6 dominance.** Each target was the only cell with its ligand input switched off in a fresh copy of its original 16-cell preparation. All 142 remained in the NANOG band at every hourly reading for 1,440 hours after withdrawal. Every untreated counterpart retained GATA6 dominance. [Registered protocol](single_gata6_pulse_protocol.md)

![The single-cell and whole-preparation pulses switch the same cells to NANOG. After withdrawal, only the whole-preparation condition restores GATA6, and its shared ligand follows a different trajectory.](figures/single_gata6_pulse.png)

The top panel shows the percentage of targets in the NANOG band, giving each of the 40 preparations equal weight. The lower panel shows the actual shared ligand, with the median and middle half of preparations after averaging treatment copies within each preparation. Shading at the left marks the pulse. During that interval the target sensed zero ligand. Its 15 neighbors sensed the actual pool and continued normal secretion, as did the target. All 16 cells sensed the pool after withdrawal.

## The same target after three matched treatments

| Exposure | Response by the end of the pulse | Outcome after withdrawal | Actual ligand at withdrawal, model units |
|---|---|---|---:|
| Untreated | All 142 held GATA6 dominance | All 142 retained GATA6 | 0.06026–0.06343 |
| One GATA6-origin cell | All 142 held NANOG dominance at the last five readings | 135 settled NANOG by +480 hours. All 142 settled NANOG by +960 and remained so at +1440. | 0.06234–0.06551 |
| All 16 cells | The same 142 held NANOG dominance at the last five readings | 85 settled back into GATA6 by +480 hours. All 142 recovered by +960 and remained so at +1440. | 0.08017–0.08569 |

A settled state requires 25 consecutive hourly readings in one marker band and an endpoint normalized intracellular drift below 10⁻⁶ per model time unit. The seven single-cell targets still drifting at +480 hours all remained NANOG-dominant. Using either individual cells or equal preparation weights, the single-cell recovery fraction was zero. **0/40 preparations** contained a target that recovered GATA6 after a verified switch. [Paired cell outcomes](../archive/study-reviews/2026-11-25-single-gata6-pulse/targets.csv) · [Preparation-level outcomes](../archive/study-reviews/2026-11-25-single-gata6-pulse/preparations.csv)

The target had the same starting state, intracellular kinetics and perceived ligand in both pulse conditions. Its complete normalized intracellular trajectory during exposure agreed within 1.11 × 10⁻⁸. The neighboring cells supplied different ligand histories after withdrawal, the only route by which they can influence the target in these equations. The contrast establishes that the extent of exposure across the preparation changes recovery. It leaves open which segment of the ligand trajectory produces the difference. [Whole-preparation comparison](fresh_reverse_pulse_assessment.md)

## What happened to the neighbors

In 114 of the 142 copies, all 15 unpulsed neighbors ended in the same marker classes as their untreated counterparts. In the other 28 copies, two to five neighbors that stayed double-positive in the sham settled GATA6-dominant. All 28 copies came from just five original preparations. There were 90 such neighbor observations across these repeated copies. Every previously NANOG-dominant or GATA6-dominant untreated neighbor retained its own class at the endpoint.

At least two settled cells of each marker class remained in 118/142 copies. The remaining 24 each retained one settled GATA6 cell. None of these neighbor responses restored the targeted cell. [Neighbor transition counts](../archive/study-reviews/2026-11-25-single-gata6-pulse/assessment.json) · [Endpoint group sizes](../archive/study-reviews/2026-11-25-single-gata6-pulse/tissue_counts.json)

## Reciprocal result and numerical scope

Together with the high-ligand test on NANOG-origin cells, **both single-cell exposures produced a lasting change in the targeted cell's marker state**. The 24-hour low pulse left 142/142 GATA6 origins NANOG-dominant. The 48-hour high pulse left 235/235 NANOG origins GATA6-dominant. The same 40 original preparations underlie both tests, and the two exposures have different strengths and durations. These deterministic nondividing simulations establish persistence in a signaling tissue through the observation window. [Reciprocal NANOG-origin experiment](single_nanog_pulse_assessment.md)

DOP853 and RK45 agreed on every scored target and neighbor outcome at all three horizons, for both formation timesteps. The coarse formation timestep qualified 141 GATA6 origins. History 38, cell 9 qualified only at the fine timestep. All 141 common targets agreed on switch time, absence of return, settled outcome and neighbor differences. Three shared records differed on the archived whole-preparation control's settling classification at the early horizon. Both clocks agreed on its final recovery. Three independent single-copy integrations with LSODA reproduced every hourly marker class and had maximum shared-ligand budget residual below 3.6 × 10⁻¹⁵. [Numerical results](../archive/study-reviews/2026-11-25-single-gata6-pulse/assessment.json) · [Independent solver audit](../archive/study-reviews/2026-11-25-single-gata6-pulse/independent_solver.json) · [Data manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/single-gata6-pulse-v1/run.json)
