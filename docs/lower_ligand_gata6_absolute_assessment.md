# Can one starting GATA6 concentration predict the outcome of all 56 pairings?

On the fine formation inputs, **135 of 301 common concentrations produced both outcomes**. The highest tested GATA6 at which all 56 pairs recovered NANOG was 0.724027. At 0.724028 two pairs already stayed double-positive. The lowest concentration that kept all 56 double-positive was 0.725149. Each pairing made one transition on the sampled grid. Its individual bracket was 0.000001 model units wide. [Outcomes and pair IDs at all 301 concentrations](../archive/study-reviews/2026-11-26-lower-ligand-gata6-absolute/outcomes_by_level.csv)

| Pairs on fine formation inputs | Number of pairs | Range of first tested GATA6 levels that kept both markers positive |
|---|---:|---:|
| Recipient 1022 with donors 1005, 1010, 1025, 1031, 1035, 1037, 1045 or 1048 | 8 | 0.724028–0.724030 |
| Recipients 1008, 1028 and 1030 with each of their six tested donors | 18 | 0.724446–0.724448 |
| Recipients 1003, 1032, 1042 and 1044 with each of their six tested donors | 24 | 0.724834–0.724836 |
| Recipient 1022 with donors 1007, 1009, 1011, 1038, 1039 or 1041 | 6 | 0.725148–0.725149 |

Those last six donor histories are also the six tested against each of the seven other recipients. A pair recovered NANOG at every sampled level below its individual transition and stayed double-positive from its first successful level upward. [Brackets for all 56 individual pairings](../archive/study-reviews/2026-11-26-lower-ligand-gata6-absolute/pair_thresholds.csv)

### Three comparisons at 0.724500

At this common starting concentration, 30 pairs recovered NANOG and 26 stayed double-positive. Three of these simulations show which other starting concentrations could reverse the outcome.

| Pair | Recipient history | Donor history | Starting GATA6 | Starting NANOG | Starting receptor | Starting active ERK | Outcome |
|---:|---:|---:|---:|---:|---:|---:|---|
| 73 | 1022 | 1041 | 0.724500 | 1.614107 | 2.319673 | 0.187169 | Recovered NANOG dominance |
| 66 | 1022 | 1025 | 0.724500 | 1.613309 | 2.321804 | 0.187169 | Stayed double-positive |
| 35 | 1008 | 1041 | 0.724500 | 1.614107 | 2.319673 | 0.187800 | Stayed double-positive |

Starting from pair 73, changing only recipient ERK to the value in pair 35 was sufficient to preserve double positivity. Keeping recipient ERK and changing donor NANOG and receptor together, as in pair 66, also preserved it. The donor comparison identifies a joint effect and leaves the separate contributions of NANOG and receptor open. Three individual integrations using tighter tolerances reproduced these outcomes. Each double-positive target kept both markers in band at all 1112 hourly readings.

All 56 pairings came from eight recipient histories and 14 donor histories. At each concentration, every pair received exactly the same absolute GATA6 at time zero. NANOG and receptor began at their donor values and active ERK at its recipient value. All four then evolved freely with the original kinetics at a constant ligand of 0.05790566688642863. A successful double-positive outcome required continuous hourly marker positivity through simulated hour 1111 and a settled endpoint. [Protocol](lower_ligand_gata6_absolute_protocol.md) · [Prior fractional transfer](lower_ligand_gata6_fraction_assessment.md)

### Numerical checks

DOP853 and RK45 agreed on all 16,856 fine-input classifications. All 16,777 common-dose assignments outside the earlier fractional brackets agreed with the outcomes predicted by those brackets. The 301 concentrations deliberately sample the transition regions densely, so the number of mixed levels describes this grid, rather than the frequency expected under random dosing. [Numerical assessment](../archive/study-reviews/2026-11-26-lower-ligand-gata6-absolute/assessment.json)

With coarser formation inputs, 49 of the 56 absolute thresholds reproduced within the same 0.000001-wide brackets. All six thresholds for recipient 1028 fell by 0.000513. The threshold for recipient 1022 with donor 1045 fell by 0.001302. These were the seven pairs that lost the earlier double-transfer selection criterion on coarser inputs. All pairs still shared the same outcome at the upper end from 0.725149 upward, and the same 26 pairs stayed double-positive at 0.724500. The evidence for dependence on the other starting concentrations survives this change in timestep. [Pair-level numerical comparisons](../archive/study-reviews/2026-11-26-lower-ligand-gata6-absolute/pair_thresholds.csv) · [Raw simulation manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/lower-ligand-gata6-absolute-v1/run.json)
