# Does matching the starting pocket sizes remove the delay in history 1303?

**History 1303 still needed the most conductance.** With matched starting sizes, its minimum by model time 360 rose from 0.425× to 0.550×. The six other histories first passed at 0.150–0.200×. By time 36, 1303 missed at all 37 tested conductances through 1.000×, while the others passed at 0.350–0.525×.

| History | Native minimum by 36 | Matched minimum by 36 | Native minimum by 360 | Matched minimum by 360 | Onset at 1×, native → matched |
|---|---:|---:|---:|---:|---:|
| 1301 | 0.525× | 0.450× | 0.200× | 0.200× | 15.6 → 13.0 |
| 1302 | 0.475× | 0.350× | 0.200× | 0.150× | 13.8 → 9.4 |
| 1303 | No pass | No pass | 0.425× | **0.550×** | **49.0 → 71.6** |
| 1304 | 0.425× | 0.450× | 0.175× | 0.175× | 11.6 → 12.8 |
| 1305 | 0.400× | 0.525× | 0.175× | 0.200× | 11.4 → 16.0 |
| 1306 | 0.525× | 0.475× | 0.200× | 0.200× | 15.6 → 14.0 |
| 1307 (zero cue) | 0.475× | 0.425× | 0.200× | 0.175× | 13.4 → 12.2 |

The 1303 time-360 bracket was 0.525× to 0.550×. With the finer reference integration, the largest pocket held 69.43% at time 360 at the lower setting. At the higher setting dominance began at 335.6 and the pocket reached 85.31% by time 360. These are lowest tested values, with resolution 0.025×.

![Paired native and matched minimum conductances at both deadlines and the largest pocket’s growth at original conductance](paired_thresholds.png)

## How the sizes were matched

The original seven tissues contained 319–335 contact pockets each. We averaged their starting volume distributions, giving each history equal weight. Every network received the same mean pocket volume, standard deviation (1.07412% of the mean), smallest volume, largest volume and runner-up volume. The largest and second-largest pockets differed by 0.24032% of the mean in each network. We checked all 101 integer percentiles. The largest discrepancy between histories was 0.00717% of the mean, from sampling the common distribution at different pocket counts.

Pockets kept their original contact-area ranks. Each history retained its original water total and its fixed, sealed hydraulic network. The tension, pump law, conductance scale, times and dominance rule were the same as in the [native-size experiment](../2026-12-02-intermediate-conductance/assessment.md). We tested every 0.025× increment from 0.100× up to the first pass at each deadline, plus 1.000× in all histories. All three consecutive 0.2-unit readings with the same pocket holding at least 80% of retained water had to fall within the deadline. Each reading also required at least half the initial water.

## Where 1303 spent the extra time

At original conductance, matching increased the initial lead of 1303's largest pocket over the runner-up from 0.08592% to 0.24032% of mean pocket volume. At time 36, the original leading pocket (contact 73–98) still held 50.78% and its competitor (contact 77–97) held 48.19%. These same contacts had held 57.52% and 41.44% with native sizes. The competitor began fourth in size under both assignments. In the matched preparation the largest pocket first reached half the water at 28.2. Another 43.4 time units elapsed before sustained 80% dominance. Across the other six matched histories the corresponding interval was only 3.0–9.4 units. This timing and the two-pocket replay are descriptive follow-ups to the registered threshold comparison. [Independent time-36 pocket shares](competitors_1303.json)

At 1×, the same contact ultimately won with native and matched sizes in each of the seven histories. Matching controls the marginal starting size distribution. Preserving size ranks also preserves which pairs of cells share the large contacts. A residual history effect therefore includes both hydraulic connectivity and the placement of the large pockets within that network. The thresholds concern seven fixed model tissues under continued pumping. The simulation time and conductance lack a calibration to a living blastocyst.

## Numerical checks

All seven native-size controls reproduced the original 1× dominance times. Of 202 matched history–setting–deadline comparisons, three exceeded the coarse/fine BDF tolerance of 0.5 percentage points in endpoint share. All three were in 1303 at time 360 (0.500×, 0.525× and 0.550×). Extra-fine BDF and LSODA resolved all three. The two methods agreed on the 335.6 onset at 0.550×. LSODA confirmed all 27 independent boundary checks and separately reproduced the matched 1× onset of 71.6 in 1303. The largest relative water-budget error in the primary and boundary checks was below 6.7 × 10⁻¹⁴. SciPy emitted an internal subtraction warning during BDF integration. Every solve completed, all saved shares and volumes passed the numerical checks, and all 12 existing hydraulic tests passed.

[Protocol](protocol.md) · [All seven paired results](thresholds.json) · [Size matching](prepare.py) · [Simulation](run.py) · [Trajectory audit](assess.py) · [Two-pocket replay](competition.py) · [Data4 inputs, trajectories and independent checks](</mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-matched-pocket-size-v1>)
