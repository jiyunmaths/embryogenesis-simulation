# Inner-cell retention during the 270 pL cavity hold

The comparison used the radial, late-pump chassis in histories 1311 and 1313 at timesteps 0.125 and 0.0625. Each embryo had 64 cells when the hold began. The four continued-filling controls are archived native trajectories. The original inner cohort was defined at the first 64-cell sample. The retention cohort comprised the original cells still inside at the first cavity sample above 270 pL, at t = 28.125. Both arms were observed to t = 34.5, giving 6.375 model time units of matched follow-up.

Continuous retention required an interior position at every saved sample. A sustained exit required exterior exposure at consecutive samples spanning at least one model time unit. Endpoint position was checked independently of sustained exposure, including exits too close to the end to verify their duration.

## Retention and surface exposure

| History | Timestep | Original lineages inside at t = 28.125 | Continuously inside, hold vs filling | Sustained exits, hold vs filling |
|---|---:|---:|---:|---:|
| 1311 | 0.125 | 9 | 9 vs 4 | 0 vs 5 |
| 1311 | 0.0625 | 10 | 9 vs 3 | 1 vs 6 |
| 1313 | 0.125 | 11 | 11 vs 4 | 0 vs 5 |
| 1313 | 0.0625 | 7 | 7 vs 3 | 0 vs 4 |

The endpoint counts for these same lineages matched the continuous-retention counts in every arm. Three continued-filling lineages were exposed at the endpoint with insufficient follow-up to verify a full unit of exposure. In the fine 1311 hold, lineage `001011` reached the surface at t = 28.8125, 0.6875 model time units after the hold began, and was still exposed at the endpoint. The holds had zero new sustained onsets one or more units after the intervention. Continued filling had 14 such onsets across the four comparisons.

At the two timesteps the eligible cohorts shared three addresses in 1311 and six in 1313. The hold continuously retained every shared lineage at both steps. Continued filling continuously retained one of the shared lineages in 1311 and two in 1313 at both steps. The cohort comparisons are paired within each timestep.

## Numerical checks and interpretation

All four hold arms reached t = 34.5 and passed the position-prefix, enclosure, envelope, chemistry and water checks. The cavities were held at 271.33–271.48 pL, the first sampled volumes above the 270 pL trigger. The largest drift within a hold was below 10⁻¹¹ pL. Continued filling reached 448.07–448.21 pL. A separate recount from the raw addresses and exposure flags reproduced all retention counts and event onset times.

A cavity already near 270 pL could coexist with the existing inner group for the tested interval. With continued growth, additional lineages repeatedly reached the surface at later ages. This result concerns retention of cells still inside when the intervention began, over 6.375 model time units. The intervention changes net fluid accumulation and allows the tissue and pressure to evolve during the hold.

[Protocol](inner_expulsion_hold270_protocol.md) · [Runner](../benchmarks/inner_expulsion_hold270.py)

Raw trajectories, recorded inputs and per-lineage scores are saved under `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/inner-expulsion-hold270-v1/`.
