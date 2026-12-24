# Inner-cell retention during cavity expansion

The pilot used radial histories 1311 and 1313 at timesteps 0.125 and 0.0625. It followed the cells that were fully interior in the first 64-cell sample, before pumping and the extra cleavage wave. A cell is interior if its exterior-facing area is at most 10⁻⁷ in model area units. At later stages a lineage is retained if all its living descendants are interior. Continuous retention requires this at every recorded step from the first 64-cell sample.

## Continued filling and a volume hold

All four holds began at t = 23.75 with 150.046–150.188 pL of cavity water. The largest water drift during any hold was below 2 × 10⁻¹² pL. The dominant cavity remained enclosed. The archived filling controls and the hold branches matched on position at every sampled step before the intervention. By t = 30, continued filling had reached 323.31–323.46 pL.

| History | Timestep | Original lineages inside at t = 30, continued filling | Original lineages inside at t = 30, hold | Still inside at hold start and at t = 30, filling vs hold |
|---|---:|---:|---:|---:|
| 1311 | 0.125 | 9/21 | 14/21 | 9/15 vs 13/15 |
| 1311 | 0.0625 | 7/21 | 17/21 | 7/18 vs 17/18 |
| 1313 | 0.125 | 8/22 | 13/22 | 8/17 vs 13/17 |
| 1313 | 0.0625 | 4/23 | 16/23 | 4/16 vs 16/16 |

Holding volume retained five to twelve more original lineages, with the same direction at both timesteps in each history. Some original inner cells had already reached the surface by the time the hold began. In the coarse 1311 hold, 13 of 14 retained lineages stayed inside throughout, and one exited and returned. All endpoint-retained lineages in the other holds were continuously inside at the recorded samples. The volume intervention affects hydraulic loading and leaves cell motion and cavity shape free to evolve.

## Continued filling at 64 and 128 cells

Every branch reached t = 30. At the comparison, each arm had a single enclosed cavity containing all its cavity water. The two arms differed in volume by at most 0.134 pL. Within each timestep the matched samples also shared the same time, t = 27.75 for the coarse runs and t = 27.6875 for the fine runs.

| History | Timestep | Volume at 64 vs 128 cells, pL | Original lineages fully inside, 64 vs 128 | Original lineages with at least one descendant inside, 64 vs 128 | Total inner cells, 64 vs 128 |
|---|---:|---:|---:|---:|---:|
| 1311 | 0.125 | 260.938 vs 261.071 | 11/21 vs 13/21 | 11/21 vs 17/21 | 11 vs 31 |
| 1311 | 0.0625 | 259.347 vs 259.272 | 12/21 vs 11/21 | 12/21 vs 19/21 | 12 vs 32 |
| 1313 | 0.125 | 261.070 vs 261.105 | 12/22 vs 11/22 | 12/22 vs 17/22 | 12 vs 30 |
| 1313 | 0.0625 | 259.300 vs 259.329 | 8/23 vs 10/23 | 8/23 vs 15/23 | 8 vs 26 |

The extra division retained at least one interior daughter in five to seven more of the original lineages per comparison. The effect on keeping **both** daughters inside changed sign with timestep in both histories. Continuous whole-lineage retention at 128 cells was 13 and 11 in history 1311 (coarse and fine), and 9 and 8 in history 1313. An increase in total inner cells therefore gives stronger evidence for keeping part of the inner lineage than for keeping the entire lineage interior. The intervention combines an extra cleavage wave with the resulting changes in cell size, contacts and packing.

The coarse and fine runs shared 21 original inner addresses in 1311 and 22 in 1313. At t = 30, 11 of these addresses were inside at both steps in each hold, compared with three in each continued-filling control. At matched volume, seven 1311 and eight 1313 lineages had both daughters inside at both timesteps. These comparisons describe positional retention over the tested interval.

All eight new runs passed the archived-prefix, enclosure, envelope, chemical and water checks. The maximum integrated water-budget residual was 1.13 × 10⁻⁶ of the absolute exchanged water. A separate recount from the lineage addresses reproduced the endpoint, partial and continuous retention counts.

[Protocol](inner_expulsion_pilot_protocol.md) · [Runner](../benchmarks/inner_expulsion_pilot.py)

Raw per-step trajectories, input hashes and the scored lineages are in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/inner-expulsion-pilot-v1/`.
