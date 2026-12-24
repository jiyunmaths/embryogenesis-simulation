# A longer high plateau rarely preserved both marker groups after withdrawal

All 48 simulated preparations carried both marker groups after 12 hours on the high plateau. At that point, 47/48 would keep the same cells in both bands for the next day if ligand stayed high. When ligand returned to baseline instead, 0/48 did. Even after 120 hours on the plateau, the paired counts were 48/48 with ligand held high and 3/48 after withdrawal. Across the seven durations, 41 of the 48 preparations never retained both groups for the first post-withdrawal day.

## How long did the same cells retain their markers?

Each preparation replayed its own recorded ligand climb and spent the specified time at its own high level. At withdrawal the same 16 cells were followed for 96 hours, with the same stochastic inputs as their continuously high control. A preparation passed if at least two particular NANOG-dominant cells and two particular GATA6-dominant cells stayed in their respective bands for 25 consecutive hourly readings. The primary window begins at withdrawal. A later window may include cells that left a band and returned. The final day covers +72 to +96 h. All counts below are out of 48 paired preparations.

| Hours on plateau | Both groups at withdrawal | First 24 h, ligand held high | First 24 h, ligand withdrawn | Any 24 h after withdrawal | Final 24 h after withdrawal |
|---:|---:|---:|---:|---:|---:|
| 0 | 45 | 44 | 1 | 1 | 0 |
| 6 | 46 | 45 | 2 | 3 | 1 |
| 12 | 48 | 47 | 0 | 3 | 0 |
| 24 | 48 | 48 | 2 | 3 | 0 |
| 48 | 48 | 46 | 1 | 4 | 0 |
| 72 | 48 | 48 | 2 | 4 | 1 |
| 120 | 48 | 48 | 3 | 3 | 0 |

**Loss of GATA6 dominance limited retention.** At the 120-hour hold, all 48 preparations kept at least two of their original NANOG-dominant cells in band throughout the first day after withdrawal. Only three kept two GATA6-dominant cells in band. The same three preparations therefore passed the two-group criterion. Across all holds, the number retaining the GATA6 group equaled the two-group count. In the maintained-high controls all 48 had a qualifying episode during each matched follow-up and all 48 qualified in its final day. No withdrawn preparation retained both groups continuously for the full 96 hours at any tested duration.

![Same-cell first-day retention under matched high and baseline conditions, and survival of both original groups at hourly readings after withdrawal.](figures/ligand_plateau_duration.png)

**The exceptions depended on the preparation.** The shortest tested holds that passed the primary rule were 0 h for history 36, 6 h for histories 3 and 18, 24 h for history 42, 48 h for history 4, and 120 h for histories 21 and 39. Five of those seven passed at a shorter hold and failed at some longer tested hold. At 120 h, histories 21, 36 and 39 passed. For example, in history 36, cells 3 and 10 remained NANOG-dominant and cells 6 and 14 remained GATA6-dominant for the entire first day. The other 45 histories in that arm lost first-day retention relative to their paired high controls, a difference of 93.8 percentage points (95% paired history-bootstrap interval 85.4–100). Across all durations, restricting later episodes to cells already in their corresponding band at withdrawal gave identical preparation-level counts to allowing any cells. Starting the first-day window one hour later changed only the zero-hold count, from one to zero. [Cell IDs and hourly-window outcomes](../archive/study-reviews/2026-11-24-ligand-plateau-duration/histories.csv) · [Shortest holds per preparation](../archive/study-reviews/2026-11-24-ligand-plateau-duration/shortest_holds.csv)

## Why the zero-hour count differs from the earlier test

The previous climb-only experiment continued every history to the same absolute hour, +336 after restoration of the original kinetics. Four histories sustained both groups for 24 hours entirely following their individual return to baseline. Their qualifying windows began 0, 78, 82 and 99 hours after return. Only the first window finished within the equal 96-hour follow-up used here. The overlapping trajectories reproduced the archived climb-only run exactly. [Previous study](ligand_climb_plateau_assessment.md)

## What the comparison establishes

In this cohort, holding shared ligand high maintained two marker groups. Increasing exposure from zero to 120 simulated hours gave little evidence for a duration at which both groups became reliably self-maintaining after return to baseline. Later withdrawal also places cells at an older age and a different point in their noise history. The comparison with the continuously high branch holds both fixed at each withdrawal time. Ligand remained clamped to each history's positive baseline after removal. These observations measure persistence of model marker dominance over finite windows in nondividing cells. Reversible marker loss alone cannot identify the ultimate lineage fate.

Both timesteps gave identical per-history classifications for every registered group endpoint in all seven withdrawn arms and their matched controls. At most four of 768 terminal cell labels differed per comparison. Every high-control continuation reproduced the archived overlap, each matched one-hour restart agreed exactly, and two independent same-cell window calculations agreed. Maximum scaled ligand balance error was below 8.5 × 10⁻¹³. [Protocol](ligand_plateau_duration_protocol.md) · [Counts, paired intervals and checks](../archive/study-reviews/2026-11-24-ligand-plateau-duration/assessment.json) · [Simulation](../benchmarks/stage_response/ligand_plateau_duration.py) · [Scoring](../benchmarks/stage_response/ligand_plateau_duration_score.py)

Full trajectories and run hashes are in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/ligand-plateau-duration-v1/`.
