# The 28% YAP crossing survives a second timestep refinement

All five live histories, 1311–1315, finished at dt = 0.03125 with the matched pre-intervention prefixes, daughter addresses and division times. All 20 earlier-born daughters with 28% of maternal polarity were below 0.5 for three consecutive samples during the exact-16 stage. Each remained exposed and had an exposed sister above the cutoff. None of the 20 later-born daughters crossed below the cutoff. All 40 daughters stayed exposed through t = 7.5, and all scored above the cutoff by that time.

| Timestep | Earlier-born pairs that crossed | Consecutive low samples | Estimated low duration once there were 16 cells | Estimated total low duration while exposed |
| --- | ---: | ---: | ---: | ---: |
| 0.0625 | 20/20 | 1 | 0.0633–0.0760 | 0.6282–0.6435 |
| 0.03125 | 20/20 | 3 | 0.0948–0.1077 | 0.6767–0.6922 |

At dt = 0.03125, the early daughters crossed down at t = 6.1651–6.1680, before the final 8→16 batch at t = 6.75. Their exposed low-YAP spell continued until t = 6.8448–6.8577. Their first three exact-16 samples were t = 6.78125, 6.8125 and 6.84375. All 20 events remain when scoring the refined trajectories only at times shared with dt = 0.0625. The 0.125 observation grid misses them.

Durations are in model-time units. They were estimated within each step from the registered exponential YAP equation with polarity held fixed over that step. No measured spell was censored. The two finer levels agree on which daughters cross at 28%, while the estimated exact-16 duration increases with refinement. This fixed-dose test leaves the maximum inheritance fraction at the new timestep unresolved. The observed transient score describes marker dynamics rather than lineage commitment.

[Registered protocol](te_icm_partial_inheritance_refinement_protocol.md) · [Runner](../benchmarks/te_icm_partial_inheritance_refinement.py)
