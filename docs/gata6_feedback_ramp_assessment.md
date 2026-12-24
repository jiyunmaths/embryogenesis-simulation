# Does gradual restoration keep the same 27 targets double-positive?

**None of the eight linear ramps retained double positivity in any of the 27 targets that switched under abrupt restoration.** All 27 again settled NANOG-dominant. All of the other 208 targets stayed double-positive throughout every ramp. The identity of each switching target was frozen before the simulations and checked in both paired recipients. The 27 targets came from four preparations: six from preparation 25 and seven each from 26, 30 and 45. The remaining 36 preparations retained every tagged target.

| Linear ramp duration (h) | Of the 27, still double-positive at the instant full feedback returned | Settled NANOG-dominant, hours since ramp start | Settled NANOG-dominant, hours after full feedback returned |
|---:|---:|---:|---:|
| 0 (abrupt) | 27 | 89–96 | 89–96 |
| 12 | 27 | 96–102 | 84–90 |
| 24 | 27 | 103–109 | 79–85 |
| 48 | 6 | 118–125 | 70–77 |
| 96 | 0 | 150–156 | 54–60 |
| 192 | 0 | 238–239 | 46–47 |
| 384 | 0 | 427 | 43 |
| 768 | 0 | 807–808 | 39–40 |
| 1536 | 0 | 1572 | 36 |

The ranges run from the first to the last of the 27 targets. A longer ramp delayed final settlement measured from its start and shortened the remaining wait once full feedback returned. After the 24-hour ramp, all 27 still looked double-positive at completion, yet all subsequently switched. During the 1536-hour ramp, all 27 left the double-positive band between hours 595 and 698 and reached lasting NANOG dominance between hours 762 and 784. Their intracellular variables continued changing, and all 27 met the full settlement criterion 36 hours after the ramp ended. Under continued reduced feedback, the archived control retained all 235 targets throughout the original 1111-hour comparison window.

![Number of previously switching targets still double-positive at ramp completion or final follow-up, and time to settled NANOG dominance after completion.](figures/gata6_feedback_ramp.png)

## What was held fixed

All arms started 169 hours after ligand handoff, at +329 hours after withdrawal of the original high pulse. Each target kept its own ligand concentration and its matched intracellular starting states. The gain on GATA6 self-activation rose linearly from 0.25 to 1. The weight on the compensating production term fell from 0.75 to zero, keeping its original anchor. Each arm then received 1111 hours of follow-up under full feedback. Settling required 25 consecutive hourly readings in the final marker band and all four normalized intracellular rates below 10⁻⁶ per model time unit, with the criteria sustained through the end of follow-up in both paired recipients. These results describe the tested restoration schedules under fixed ligand. [Registered protocol](gata6_feedback_ramp_protocol.md)

## Numerical checks

The independent RK45 and DOP853 integrations agreed on the fine inputs for every hourly marker band and each target's settling hour. The maximum normalized difference in the hourly state trajectories was below 5 × 10⁻⁹. The coarser formation timestep reproduced all final marker states and settling hours for the 27 preselected cells. Some of the other 208 cells differed by up to three hours under timestep refinement. All 235 targets reached a qualified final state in every arm.

[Target timings](../archive/study-reviews/2026-11-25-gata6-feedback-ramp/targets.csv) · [Preparation results](../archive/study-reviews/2026-11-25-gata6-feedback-ramp/preparations.csv) · [Numerical assessment](../archive/study-reviews/2026-11-25-gata6-feedback-ramp/assessment.json) · [Registration and frozen cell IDs](../archive/study-launches/2026-11-25-gata6-feedback-ramp/registration.json) · [Hourly trajectory manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/gata6-feedback-ramp-v1/run.json)
