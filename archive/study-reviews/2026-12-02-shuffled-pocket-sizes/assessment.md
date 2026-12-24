# Random placement of matched pocket sizes in seven hydraulic networks

**Randomizing which contacts received the large starting pockets removed 1303’s exceptional conductance requirement.** Its median minimum was 0.700× by time 36 and 0.275× by time 360. All seven networks had the same long-window median. At time 36 the original area-ranked assignment in 1303 missed through 1×, while 13 of its 16 shuffles passed. At time 360 every one of its shuffles passed at a lower setting than the original 0.550× minimum.

## Results by history

Each row represents 16 placements on one fixed network. Ranges give the smallest and largest sampled thresholds. A range ending in >1 includes at least one placement that failed the whole ladder. For two early medians, the middle two observations differed. Both values are shown.

| History | Median by 36 | Range by 36 | No pass by 36 | Pass at 0.525× by 36 | Median by 360 | Range by 360 | Pass at 0.200× by 360 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1301 | 0.700 | 0.425 to >1 | 3 | 4 | 0.275 | 0.175–0.525 | 3 |
| 1302 | 1.000 | 0.525 to >1 | 1 | 2 | 0.275 | 0.175–0.425 | 2 |
| **1303** | **0.700** | **0.425 to >1** | **3** | **5** | **0.275** | **0.175–0.525** | **3** |
| 1304 | 0.700 | 0.425 to >1 | 2 | 4 | 0.275 | 0.175–0.425 | 4 |
| 1305 | 0.700 / 1.000 | 0.425 to >1 | 3 | 4 | 0.275 | 0.175–0.525 | 4 |
| 1306 | 0.700 | 0.525 to >1 | 1 | 5 | 0.275 | 0.200–0.525 | 5 |
| 1307 (zero cue) | 0.550 / 0.700 | 0.425 to >1 | 3 | 5 | 0.275 | 0.175–0.425 | 5 |

![Distribution of the lowest passing conductance across 16 placements within each of seven histories at both deadlines](shuffled_thresholds.png)

## How much of the 1303 delay survived shuffling?

Across random pairings with the other six networks, 1303 scored **0.459** by time 36 (95% bootstrap interval **0.305–0.612**) and **0.545** by time 360 (**0.403–0.686**). A score of 0.5 means neither side tends to require more conductance on this ladder. Both intervals include 0.5. In the early comparison 2.54% of pairings failed through 1× on both sides. Even assigning every such pairing to one side or the other changes the point estimate only to 0.446–0.471. By time 360 every placement had passed within the ladder.

The original contrast changed in both directions. In 1303, 11/16 random placements first passed at or below 0.275× by time 360, and even the slowest passed at 0.525×. In the other six histories, all six original area-ranked placements had passed at 0.200×. After shuffling, only 23/96 did so. At the early 0.525× setting, these counts were 6/6 area-ranked and 24/96 shuffled. The evidence points to the placement of initial size differences on these networks as a contributor to the earlier contrast. The experiment leaves open which local connections prolonged the competition between the two original leading pockets in 1303. Sixteen permutations per history also leave room for smaller network differences.

## What was randomized

Each history retained the exact pocket volumes from the [matched-size comparison](../2026-12-02-matched-pocket-sizes/assessment.md), including the same largest pocket and the same gap to the runner-up. We permuted these volumes without replacement among contacts, producing 16 independent placements per history. The hydraulic matrix, contact positions, tension and pump kinetics stayed fixed within a history. Each permutation was reused at every conductance. The seven tissues supply the developmental histories. The 112 placements measure sensitivity to the starting arrangement within them.

## How dominance and conductance were scored

Dominance required the same pocket to hold at least 80% of retained water at three consecutive readings, 0.2 model units apart. All three had to occur by the deadline with at least half of the initial water present. The tested conductances were 0.100, 0.150, 0.175, 0.200, 0.275, 0.350, 0.425, 0.525, 0.550, 0.700 and 1.000 times the original hydraulic conductance. All settings below the first pass were scored. Every placement was also tested directly at 0.525× by time 36, at 0.200× by time 360, and at 1× at both deadlines. A placement that missed every setting was assigned a separate category above 1×. Its eventual threshold remains unknown.

The registered comparison pairs each 1303 shuffle with every shuffle of each comparison history. A strictly higher required setting scores one, the same setting scores one half, and a lower setting scores zero. We give each of the six comparison histories equal weight. The interval comes from resampling placements within each fixed network. The thousands of comparisons reuse the same placements. They are accounted for by resampling the placements, and do not increase the number of histories. [Protocol](protocol.md)

## Numerical checks

All 112 placements finished. The seven area-ranked controls reproduced the earlier decisions. The audit verified every saved permutation and independently rescored the stored fluid-share, winning-pocket and water traces across 1,165 placement–conductance runs and 1,860 deadline comparisons. Coarse BDF and LSODA exceeded the 0.5-percentage-point share tolerance once, in 1306 shuffle 2 at 0.425× and time 360. Extra-fine BDF and an independent LSODA solve both gave a 78.652% endpoint share and a failed dominance call. All 25 first-shuffle boundary checks passed, the largest relative water-budget residual was below 7 × 10⁻¹⁴, and every minimum was numerically resolved. Twelve existing hydraulic tests passed.

[Numerical results](results.json) · [Threshold distributions](shuffled_thresholds.png) · [Simulation](shuffle.py) · [Trajectory audit and analysis](assess.py) · [Data4 permutations, trajectories and checks](</mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-shuffled-pocket-size-v1>)
