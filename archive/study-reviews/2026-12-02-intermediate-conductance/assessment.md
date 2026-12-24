# How much hydraulic conductance does cavity dominance require?

Six of the seven archived tissues reached sustained cavity dominance by model time 36. Their lowest passing conductances ranged from 0.400× to 0.525× the original model value. With pumping continued through time 360, six histories first passed at 0.175× or 0.200×. History 1303 required 0.425× even with the longer window.

## Results by history

Each interval gives the adjacent failing and passing settings on the grid. Onset is the first of three consecutive readings, spaced 0.2 model units apart, at which the same pocket held at least 80% of retained water. All three readings had to occur by the deadline, and total water had to remain at least half its initial value at those readings.

| History | Last fail → first pass by 36 | Onset at first pass | Last fail → first pass by 360 | Onset at first pass |
|---|---:|---:|---:|---:|
| 1301 | 0.500× → 0.525× | 34.6 | 0.175× → 0.200× | 315.0 |
| 1302 | 0.450× → 0.475× | 34.4 | 0.175× → 0.200× | 195.4 |
| 1303 | No pass through 1.000× | — | 0.400× → 0.425× | 346.8 |
| 1304 | 0.400× → 0.425× | 32.8 | 0.150× → 0.175× | 208.2 |
| 1305 | 0.375× → 0.400× | 35.0 | 0.150× → 0.175× | 185.6 |
| 1306 | 0.500× → 0.525× | 34.4 | 0.175× → 0.200× | 298.8 |
| 1307 (zero cue) | 0.450× → 0.475× | 33.4 | 0.175× → 0.200× | 192.8 |

History 1303 illustrates the difference between slow and absent dominance. Its largest share at time 36 across the entire grid was 57.52%, at 1.000×. At that conductance it crossed 80% at time 49.0. At 0.425× it took until time 346.8, close to the long deadline. Across the grid, once a history passed at a given deadline it passed at every higher tested conductance.

The three-reading rule affected two early boundaries. At 0.400×, history 1304 first crossed 80% at time 35.8, leaving only two qualifying readings by 36. At 0.450×, history 1307 first crossed at exactly 36. Each required one higher grid setting to confirm sustained dominance by the deadline.

![Cavity dominance across 37 conductances in each of seven histories, scored at model times 36 and 360](dominance_grid.png)

## What the comparison tests

We used the same seven sealed 64-cell geometries, fixed contact network, uniform interfacial tension, and pump kinetics as in the [original ladder](../2026-12-02-conductance-ladder/assessment.md). Contact area perturbed the initial pocket radii by up to 1%, with volumes normalized to the same initial total within each history. We scaled port and junction conductances together from 0.100× to 1.000× in 0.025× increments. The original two endpoints were included as reproduction checks. The unit of replication is an archived history.

The result measures how fast a hydraulic network can amplify a specified initial inequality under continued pumping. The lowest passing values apply to these two observation windows and this grid. Embryonic conductance and the conversion of these time units to experimental time remain uncalibrated.

## Numerical checks

Both BDF tolerances agreed on all 518 history–conductance–deadline outcomes. The largest difference in endpoint share was 0.34 percentage points, within the registered 0.5-point tolerance. A separate LSODA calculation confirmed all 27 boundary checks, including the strongest time-36 result in 1303. At every independently checked passing point both solvers gave the same sampled onset. All saved shares and volumes were finite, volumes stayed positive, and the maximum relative water-budget discrepancy was 6.27 × 10⁻¹⁴ or less. SciPy emitted an internal BDF subtraction warning during the sweep. Every integration completed and all saved trajectories passed the checks. Twelve existing hydraulic solver and benchmark tests passed.

[Frozen protocol](protocol.md) · [All grid values and independent boundary checks](thresholds.json) · [Simulation runner](run.py) · [Audit and figure code](assess.py) · [Archived trajectories and input hashes](</mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-intermediate-conductance-v1>)
