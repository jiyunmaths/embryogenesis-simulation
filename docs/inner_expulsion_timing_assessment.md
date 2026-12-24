# Inner-cell exposure tracks cavity growth and developmental time

In both radial histories at both timesteps, holding the cavity near 50 pL sharply reduced the number of original inner lineages reaching the surface. Between the two filling rates, cavity volume aligned the timing of more paired exits in three of four comparisons. At half rate, the median paired exit was later and occurred at a smaller volume in every comparison. The model therefore supports expansion as a driver of exposure, with the time spent developing under a given filling trajectory also influencing when individual cells reach the surface.

## What was compared

Histories 1311 and 1313 stayed at 64 cells. At the first saved state above 50 pL with a dominant cavity, the branches continued native filling, switched to half supply capacity, or held total cavity water fixed. The four archived native controls and the new arms matched in positions and cavity water up to the branch point. The actual branching volumes were 51.38–53.15 pL. During the first 6.25 model time units after branching, full and half filling gained about 27.72 and 13.86 pL per time unit. The cavity remained enclosed, and the largest drift during any hold was below 7 × 10⁻¹³ pL.

The original cohort was defined at the first 64-cell sample. Each comparison followed the subset still inside with no prior sustained exposure at branching. A first exit required exterior exposure at consecutive samples spanning at least one model time unit. A cell could return inside after an exit. All eight new branches reached t = 34.5 and passed the solver, envelope, enclosure and conservation checks. An independent recount from the raw exterior flags reproduced all first exit times and lineage addresses.

## Same age versus same volume

The full-rate branches reached about 225 pL at t = 26.5 and the half-rate branches reached it at t = 32.75. The two filled cavities in each comparison differed by less than 0.87 pL at their first 225 pL crossing. Counts are cumulative first exits within each original at-risk cohort.

| History | Timestep | Full rate at 225 pL | Half rate at the same age, about 139 pL | Half rate at 225 pL |
|---|---:|---:|---:|---:|
| 1311 | 0.125 | 6 | 5 | 9 |
| 1311 | 0.0625 | 6 | 2 | 7 |
| 1313 | 0.125 | 8 | 3 | 8 |
| 1313 | 0.0625 | 10 | 5 | 10 |

At 150 pL, the half-rate branches reached the volume 3.50–3.56 units later and had accumulated the same number or one more exit. At 225 pL this difference ranged from zero to three. Slower filling delayed population-level loss at the same age. Given more time to reach the same cavity volume, the half-rate embryos caught up in cumulative exits.

For each original lineage with a confirmed exit under both filling schedules, two candidate times were compared to its actual half-rate exit. One was the age at which that lineage exited at full rate. The other was the age at which the half-rate cavity first reached the lineage’s full-rate exit volume. Forecast errors within one saved step of each other were scored as ties. The volume forecast was unscored when the half-rate cavity never reached the full-rate exit volume by t = 34.5.

| History | Timestep | Closer to matched volume | Closer to matched age | Ties | Volume not reached | Median half-rate exit delay | Median half-rate minus full-rate exit volume |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1311 | 0.125 | 1 | 4 | 3 | 1 | 1.25 | −27.72 pL |
| 1311 | 0.0625 | 5 | 2 | 0 | 1 | 4.66 | −7.80 pL |
| 1313 | 0.125 | 6 | 1 | 1 | 0 | 3.31 | −9.53 pL |
| 1313 | 0.0625 | 6 | 3 | 1 | 1 | 2.44 | −12.13 pL |

These comparisons concern the subset that exited under both schedules. The finer timestep favored volume in both histories. The reversal in 1311 across timesteps limits a claim about the clock governing any one lineage. The two timesteps within each history share the same starting embryo and are paired numerical checks.

## Volume hold

| History | Timestep | Original lineages at risk at branching | Full, half and held exits in the first 6.25 units | Full, half and held exits by t = 34.5 |
|---|---:|---:|---:|---:|
| 1311 | 0.125 | 19 of 21 | 6, 5, 2 | 15, 9, 3 |
| 1311 | 0.0625 | 20 of 21 | 6, 2, 1 | 16, 8, 1 |
| 1313 | 0.125 | 20 of 22 | 8, 3, 1 | 14, 8, 1 |
| 1313 | 0.0625 | 21 of 23 | 9, 5, 0 | 18, 11, 0 |

Four of the five hold exits began within 1.25 time units of branching. The remaining coarse 1311 exit began at t = 29.125 on a volume plateau that had lasted 8.875 units. Thus the model can still move an original inner cell to the surface during an extended period at nearly constant cavity volume. The interventions change the hydraulic trajectory, and pressure and local packing can evolve during a hold. The new runs retain pressure and shell-thickness diagnostics. The archived full-rate controls provide positions and cavity-to-cortex distance for comparison.

[Protocol](inner_expulsion_timing_protocol.md) · [Runner](../benchmarks/inner_expulsion_timing.py) · [Lineage scorer](../benchmarks/inner_expulsion_timing_score.py)

Raw trajectories, pinned inputs, event-level scores and the independent matched-age audit are saved under `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/inner-expulsion-timing-v1/`.
