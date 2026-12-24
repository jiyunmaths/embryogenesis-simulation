# Can GATA6 settle faster while the same cells stay double-positive?

Yes, when the circuit keeps producing GATA6 at the handoff rate while reducing how strongly additional GATA6 stimulates its own production. With 75% of the self-activation response replaced by a fixed contribution, **all 235 targets settled sooner and stayed double-positive in all 40 preparations**. The median GATA6 settling time fell from **329 to 141 simulated hours** after handoff. The last target settled at **169 hours**, down from **674**. Simply turning down the maximum rate of GATA6 self-production gave a different result. None of the direct reductions tested both shortened the last settling time and preserved all 235 double-positive targets.

| Intervention after handoff | Median GATA6 time (h) | Last GATA6 time (h) | Settled double-positive targets | Preparations with every target settled double-positive |
|---|---:|---:|---:|---:|
| Original clamped circuit | 329 | 674 | 235/235 | 40/40 |
| Direct reduction, 0.1% | 328 | 791 | 235/235 | 40/40 |
| Direct reduction, 0.25% | 328 | 547 | 221/235 | 38/40 |
| Direct reduction, 1% | 327 | 362 | 208/235 | 36/40 |
| Direct reduction, 10% | 94 | 111 | 0/235 | 0/40 |
| Handoff production matched, 62.5% weaker response | 181 | 243 | 235/235 | 40/40 |
| Handoff production matched, 75% weaker response | 141 | 169 | 235/235 | 40/40 |
| Handoff production matched, 87.5% weaker response | 117 | 135 | 235/235 | 40/40 |
| Handoff production matched, 95% weaker response | 111 | 123 | 235/235 | 40/40 |

All times are hourly readings after the +160-hour high-pulse handoff. The time columns include every target, including those that reached an alternative marker state. At the 10% direct reduction, all 235 settled NANOG-dominant. Every target in the four production-matched settings shown stayed in the double-positive band at every hourly reading.

## What the intervention changes

The self-activation term lets a cell produce more GATA6 as its own GATA6 rises. Directly scaling that term changes its contribution at the instant of intervention as well as its response to later GATA6 changes. For the second comparison we evaluated that contribution at each cell's handoff GATA6 level. We held a specified fraction at that value and let the remaining fraction respond normally. The combined term still responds to NANOG repression. Each cell consequently began the intervention with its original GATA6 production rate. Its subsequent marker state was free to evolve.

At a 75% production-matched reduction, the 14 cells previously slowest to settle in preparations 26 and 45 went from 674 to 169 hours. Linearizing the four intracellular equations around their respective settled states gave an additional check. The slowest small perturbation in those cells had a decay time of about **75.5 hours** in the intact circuit and **19.2 hours** in the modified circuit. A shorter local decay time supports the interpretation that GATA6 feedback contributes to the slow relaxation. The measured 169 hours describes convergence of the entire observed trajectory to the specified drift threshold. The constant production contribution is an imposed control in this simulation.

The gain response was nonmonotonic. At the 50% production-matched reduction, 214 targets qualified as double-positive, 14 settled outside the defined dominant and double-positive bands, and seven still drifted at the end of follow-up. The favorable 62.5–95% examples above are individual tested settings. We froze the finer grid after examining the initial comparison. [Initial protocol](clamped_gata6_self_activation_protocol.md) · [Follow-up protocol and selection rationale](clamped_gata6_self_activation_followup_protocol.md)

![GATA6 settling time and number of preparations retaining the double-positive state across the tested levels of direct reduction and handoff-matched attenuation.](figures/clamped_gata6_self_activation.png)

## How the result was checked

- Each target retained its original fixed ligand value and both paired recipient checkpoints for 1280 simulated hours after handoff. Double-positive required both markers to reach at least 25% of their original reference maxima. We kept those reference scales fixed across changes in production. The GATA6 settling rule required normalized absolute drift below 10⁻⁶ per model time unit in both recipients for every later hourly reading. Whole-circuit settlement additionally required 25 consecutive hourly readings in the intended band and low drift in all four variables. At the 75% production-matched reduction, the last target passed both timing rules at hour 169. Its group's terminal GATA6 levels ranged from 30.0% to 35.5% and NANOG from 84.2% to 88.4% of reference across all targets and both recipients.
- DOP853 and an independent RK45 expression of the modified focal equations agreed on the recorded primary event hours and final classes for all 235 targets across every arm. The coarse formation inputs reproduced every final marker class and the cohort maxima. Some individual times were sensitive to the formation timestep. At the 75% production-matched setting, six targets differed by up to 17 h. At the 5% direct reduction the discrepancy reached 240 h.
- With tenfold looser and tighter drift thresholds, the 75% production-matched reduction still shortened the last GATA6 time, from 499 to 125 h and from 847 to 213 h, respectively. Halving the Jacobian differentiation step changed the estimated decay times by under one part in a million at the converged endpoints used here.

[Initial target results](../archive/study-reviews/2026-11-25-clamped-gata6-self-activation/targets.csv) · [Follow-up target results](../archive/study-reviews/2026-11-25-clamped-gata6-followup/targets.csv) · [Initial preparation results](../archive/study-reviews/2026-11-25-clamped-gata6-self-activation/preparations.csv) · [Follow-up preparation results](../archive/study-reviews/2026-11-25-clamped-gata6-followup/preparations.csv) · [Initial numerical assessment](../archive/study-reviews/2026-11-25-clamped-gata6-self-activation/assessment.json) · [Follow-up numerical assessment](../archive/study-reviews/2026-11-25-clamped-gata6-followup/assessment.json) · [Initial trajectory manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/clamped-gata6-self-activation-v1/run.json) · [Follow-up trajectory manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/clamped-gata6-self-activation-followup-v1/run.json)
