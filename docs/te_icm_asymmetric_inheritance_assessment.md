# Asymmetric apical inheritance produces transient low YAP in exposed daughters

All ten live branches reached t = 7.5 and passed the matched prefix and numerical checks. Histories 1311–1315 gave the same result at both timesteps. With asymmetric inheritance, every apical-deprived daughter had an exact-16 sample at which she was still outside and scored below 0.5 for nuclear YAP while her outside sister scored at or above 0.5. The equal-inheritance controls showed no such split.

| Outcome at YAP cutoff 0.5 | Equal, dt = 0.125 | Asymmetric, dt = 0.125 | Equal, dt = 0.0625 | Asymmetric, dt = 0.0625 |
| --- | ---: | ---: | ---: | ---: |
| Histories with an exposed low/high sister pair at any exact-16 sample | 0/5 | 5/5 | 0/5 | 5/5 |
| Tracked sister pairs that met the same criterion | 0/40 | 40/40 | 0/40 | 40/40 |
| Pairs that still met the criterion at the last 16-cell sample | 0/40 | 20/40 | 0/40 | 20/40 |

All tracked sisters stayed exposed through the observation window. The same daughter addresses were assigned the deprived state at both timesteps. At the primary cutoff, the 20 deprived daughters born at t = 6.0 first went low at t = 6.125 and were back above the cutoff by t = 7.25 while still outside. The 20 born at t = 6.75 became low by t = 7.125 at the coarse step and t = 7.0625 at the fine step. All 20 remained low at the last sample, t = 7.5. The batch timings are imposed by the reference division schedule.

The continuous score supports a transient separation, while the number of classified cells depends on the cutoff. At 0.65 the asymmetric runs still had 40/40 passing pairs and all 40 passed at the endpoint. At 0.35 no pair passed. The smallest per-daughter minima in the asymmetric branch were approximately 0.376 at the coarse step and 0.361 at the fine step. The equal controls had no passing pair at any of the three cutoffs during the exact-16 window.

Only inheritance of the scalar polarity was directly changed. YAP scores initially carried over from each mother and then responded to the changed polarity. Daughter polarity rebuilt under the original exposure law, explaining recovery of the first-born group while the cells still had exposed surface. The experiment tests a maximal asymmetry applied to all eight eligible divisions per history. Exterior surface fraction determines which daughter gets the maternal value. The imposed rule establishes sufficiency within this model. It provides no estimate of the frequency or severity of unequal inheritance in embryos, and the short marker window gives no measure of lineage commitment. The exposed low-YAP phenotype is the qualitative counterpart of the one observed in early mouse embryos. [Korotkevich et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5300053/), [Hirate et al.](https://onlinelibrary.wiley.com/doi/10.1111/dgd.12235)

[Registered protocol](te_icm_asymmetric_inheritance_protocol.md) · [Runner](../benchmarks/te_icm_asymmetric_inheritance.py)
