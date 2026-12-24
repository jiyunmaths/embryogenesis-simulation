# A changing shared ligand supports delayed recovery of both marker groups

The [dip and rise replay experiment](ligand_dip_rise_assessment.md) isolates the two parts of the trajectory tested here.

After four-change withdrawal, replaying each preparation's own ligand trajectory from +72 h reproduced the natural recovery of both marker groups in **48/48 histories**. Holding the ligand at each preparation's +72 h level yielded a sustained recovery in only **3/48**. A second constant that delivered the same average ligand input to ERK as the natural trajectory also yielded only **3/48**. The two constants produced opposite biases in marker expression. The natural time course mattered for reliable coexistence in these comparisons.

## What recovered?

All 48 preparations were unmixed when the intervention began at +72 h. A return required at least two NANOG-dominant and two GATA6-dominant cells in the same 16-cell preparation at an hourly reading. Sustained return required the same two or more cells in each band at all 25 readings spanning 24 hours. Hours in the table are elapsed since the kinetic changes were withdrawn. The live and replay median of +145 h corresponds to 73 hours after branching.

| Ligand input from +72 h | Ever recovered | First return among recoveries, median (range) | Sustained at least once for 24 h | Mixed at +336 h | Same cells mixed throughout final 24 h |
|---|---:|---:|---:|---:|---:|
| Freely evolving | 48/48 | +145 h (117–164) | 48/48 | 48/48 | 48/48 |
| Fixed at own +72 h value | 17/48 | +111 h (85–128) | 3/48 | 3/48 | 0/48 |
| Replay of own trajectory | 48/48 | +145 h (117–164) | 48/48 | 48/48 | 48/48 |
| Fixed at matched mean ligand input to ERK | 3/48 | +120 h (108–164) | 3/48 | 3/48 | 3/48 |

The 17 preparations that recovered with ligand fixed at +72 h had their first mixed reading a median of 37 hours earlier than their own live controls. The other 31 never had a mixed reading during follow-up. Both constants reduced the fraction of histories with a sustained return by 93.8 percentage points relative to live ligand (95% paired history-bootstrap interval 85.4–100 points). The endpoint-positive preparations differed between constants. Histories 17, 18 and 36 were mixed at +336 h under the +72 h clamp, versus 10, 28 and 42 under matched exposure.

![Actual ligand, cumulative recovery and simultaneous coexistence in the same 48 histories. Live and exact replay coincide.](figures/four_change_recovery_ligand.png)

## Which cells contributed?

At +336 h, 47/48 live or replayed preparations contained two or more original NANOG tags and two or more original GATA6 tags back in their respective bands. The +72 h clamp yielded 3/48 and the exposure-matched constant yielded 2/48 by this stricter rule. Original tags were assigned when kinetics were withdrawn at hour 40. The pooled counts below describe 768 cells per condition across 48 paired histories.

| Input at +336 h | NANOG-dominant | GATA6-dominant | Coactive | Intermediate |
|---|---:|---:|---:|---:|
| Live or replay | 489 | 269 | 1 | 9 |
| Fixed at +72 h | 721 | 16 | 10 | 21 |
| Fixed at matched exposure | 21 | 705 | 11 | 31 |

Among the 558 original GATA6 tags, 16 were GATA6-dominant at the end with ligand fixed at +72 h, 241 with the live signal or replay, and 525 at matched constant exposure. Conversely, 161 of 162 original NANOG tags ended NANOG-dominant at the lower constant, 142 with live or replay, and 16 at the exposure-matched constant. [Full readouts and landmark counts](../archive/study-reviews/2026-11-24-four-change-recovery-ligand/recovery_counts.md)

## What the ligand comparison establishes

The median natural ligand concentration fell from 0.0452 at +72 h to 0.0354 at +86 h, then rose to 0.0781 at +145 h. In each history the fixed +72 h concentration delivered less average ligand input to ERK than the natural trajectory did (median 61% of natural exposure). The second control stepped to a higher constant (median 0.0768). Its value in each preparation gave exactly the same mean of the ligand-dependent term F/(Kd+F) as that preparation's entire natural trajectory. Receptor abundance, ERK activity and intracellular marker concentrations remained free to change.

The clamp comparisons support a causal contribution of the post-72 h ligand trajectory within this model. The strict self-replay control verifies that delivering the recorded input reproduces the outcome under identical inherited states and noise. It leaves open which part of the trajectory is decisive, whether other constant levels can support both groups, and whether a live receiver would recover under different perturbations. These 48 histories concern communicating, nondividing simulated cells. [Prior long follow-up](long_kinetics_withdrawal_assessment.md)

## Reproducibility

The experiment reused all 48 four-change restored preparations at +72 h, their cell-specific ERK gains and their absolute-time random increments. Each arm continued to +336 h at both original timesteps. Natural integration regenerated the source ligand at every step and matched all archived hourly ligand and cellular values exactly. Replay then imposed each source step from a saved array, without interpolation or any contribution from the recipient to the supplied concentration. It reproduced all archived states exactly at both levels. The imposed-pool balance includes the external ligand supplied or removed by the clamp, including the initial step in the exposure-matched arm. The maximum scaled balance residual was below 1.7 × 10⁻¹². The two timesteps agreed on every history's recovery, sustained-recovery and endpoint membership. First-return times differed by at most one hourly reading. An independent moving-window recount verified recovery and its duration, and the cell table reproduced the endpoint transition counts. [Protocol](four_change_recovery_ligand_protocol.md) · [Audit and paired estimates](../archive/study-reviews/2026-11-24-four-change-recovery-ligand/assessment.json)

[Per-history recovery times and ligand levels](../archive/study-reviews/2026-11-24-four-change-recovery-ligand/histories.csv) · [Outcomes by cell ID](../archive/study-reviews/2026-11-24-four-change-recovery-ligand/cells.csv) · [Simulation](../benchmarks/stage_response/four_change_recovery_ligand.py) · [Scoring](../benchmarks/stage_response/four_change_recovery_ligand_score.py)

The complete hourly states and step-resolved source ligand are in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/four-change-recovery-ligand-v1/`.
