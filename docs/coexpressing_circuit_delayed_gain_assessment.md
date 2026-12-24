# Delayed gain preserves coexpression and restores profile formation on CPU

At half FGF4 production, every tested gain switch from **t=3.0 to t=9.5** on the 0.5-unit ladder satisfied both criteria in **20/20 histories**. A majority stayed double-positive for at least 15 consecutive circuit units in its first episode, and at least two cells of each dominant profile persisted through the final five units at both t=100 and t=200.

Only gain timing varied in the [registered protocol](coexpressing_circuit_delayed_gain_protocol.md). Every trajectory started with the same half-dose ligand stock and matched, fixed per-cell sensitivities. GATA6, NANOG, receptor, ERK and FGF4 were carried across the gain step. FGF4 production, decay and local reception used the existing equations throughout.

| Switch age | First double-positive majority, median duration | Both profiles at t=100 | Both criteria at t=200 |
| --- | ---: | ---: | ---: |
| Never, gain 1 throughout | 10.60 | 0/20 | 0/20 |
| 0, gain 1.5 throughout | 6.95 | 11/20 | 0/20 |
| 2.5 | 17.05 | 20/20 | 19/20 |
| 3.0 | 17.25 | 20/20 | 20/20 |
| 8.0 | 30.85 | 20/20 | 20/20 |
| 9.5 | 28.00 | 20/20 | 20/20 |
| 10.0 | 25.70 | 20/20 | 19/20 |
| 32.0 | 10.60 | 17/20 | 0/20 |

The switch at **t=8** had the longest median first episode, with a history range of **23.2–36.7 units**. A separate per-cell recount found **19–25 of 25 cells** remained individually double-positive for at least 15 continuous units during their initial majority episode. Each grid ended with **8–11 GATA6-dominant and 12–15 NANOG-dominant cells** at t=200. The all-history switch window was 3.0–10.0 for the 15% marker threshold and 3.5–9.5 for the 25% threshold.

Delayed switches can also change the profiles after the initial progenitor episode ends. At t=32, all twenty grids eventually formed both profiles by t=200, while the first double-positive majority kept its control duration. In the per-cell recount, 87 of the 99 persistent endpoint GATA6-dominant cells were NANOG-dominant at the t=32 switch and passed through double positivity on their way to GATA6 dominance. At t=8, all 184 persistent endpoint GATA6-dominant cells were already double-positive at the switch.

All 900 trajectories passed the state and FGF4-budget checks, the 40 constant-gain comparisons reproduced their archived endpoints and coexpression histories, and all 90 LSODA–Radau audits passed. The maximum paired state discrepancy was 8.05e-6 and the maximum relative FGF4 budget error was 2.54e-8. The interval above summarizes the tested switch times. A switch outside a tested point has no direct trajectory evidence here. The gain schedule is imposed on a fixed grid; this test does not identify an endogenous timing mechanism or calibrate the switch to embryo hours.

Saved output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/coexpressing-circuit-delayed-gain-v1/`.
