# The ligand requirement rises by 48 hours, and a single dose falls short by 96 hours

**At 0.06250 model ligand units, all 48 preparations retained both marker groups for 24 hours, 38 retained them for 48 hours, and nine retained them for 96 hours.** The lowest common concentration that worked in all 48 through 48 hours was 0.07075, about 13% above the one-day value. At the next lower tested dose, 0.07050, 47/48 passed. By 96 hours the best tested common dose retained both groups in 45/48, even after extending the concentration range to 0.200.

| Continuous follow-up | Both groups at 0.06250 | Lowest tested common ligand for 48/48 | Highest number passing at any tested common dose |
|---|---:|---:|---:|
| 24 h | 48/48 | 0.06250 | 48/48 |
| 48 h | 38/48 | 0.07075 | 48/48 |
| 96 h | 9/48 | None on the tested grid | 45/48 |

![Continuous maintenance under different ligand concentrations, loss of marker retention at the original dose, and the opposing high-dose responses of the two marker groups.](figures/ligand_maintenance_time.png)

## Why the 96-hour endpoint can be misleading

At 0.06250 the first preparation lost uninterrupted two-group retention at hour 26. Of the 450 cells originally GATA6-dominant, 225 stayed in band through 24 hours, 120 through 48 hours, and 30 through 96 hours. The corresponding counts among the 302 original NANOG-dominant cells were 283, 266 and 232. At hour 96, **all 48 preparations again had at least two original cells of each type in their starting bands**. Only nine had two of each that stayed in band at every hourly reading. The endpoint and the continuous test therefore give different answers using the same cell IDs.

## Why increasing ligand stopped helping

At 48 hours every tested common dose from 0.07075 through 0.08800 retained both groups in all 48. At 0.08825 one preparation lost the required NANOG group. The smallest dose reaching the four-day maximum of 45/48 was 0.08475. At 0.08800, 46/48 retained NANOG and 47/48 retained GATA6. Histories 6 and 18 lost their NANOG group and history 29 lost its GATA6 group, leaving 45/48 with both.

A separately registered higher-dose check followed inspection of the primary coarse grid. These additional doses increased ligand above every preparation's original high plateau. At 0.105 all 48 retained GATA6 through 96 hours, including history 29. Histories 6, 15 and 18 lost NANOG, again leaving 45/48 with both. At 0.110 the joint count fell to 41/48, at 0.120 to 19/48 and at 0.140 to zero, while all 48 still retained GATA6. These paired interventions show why preserving GATA6 alone cannot define a four-day dose for coexistence. [Higher-dose results](../archive/study-reviews/2026-11-24-ligand-maintenance-time/upper_doses.csv) · [Separate extension registration](../archive/study-launches/2026-11-24-ligand-maintenance-time/upper_extension.json)

## Keeping a fraction of each preparation’s own plateau rise

The lowest tested fraction giving 48/48 increased from **46% of the original rise at 24 h to 66% at 48 h**. At 65%, 47 passed. This protocol stepped down from every preparation’s own high level. In the common-concentration series, the 48-hour threshold of 0.07075 was slightly above the prior plateau for one preparation. By 96 h the best fractional result was 42/48, first reached at 86%. Keeping the full original high plateau also gave 42/48 continuously, although all 48 met the original-cell criterion at the final reading.

## How the longer test followed the same cells

The study used the same 48 nondividing, 16-cell preparations after their original ligand climb and 120-hour high plateau. The ligand step, release states, ERK gains, cellular kinetics and future noise matched the 24-hour titration. The only interventions were the constant ligand levels. We counted a preparation at a given time if at least two particular NANOG-dominant cells and two particular GATA6-dominant cells stayed in their respective bands at every hourly reading since release. The 48-hour assessment therefore used 49 readings, and the 96-hour assessment used 97. A cell leaving its band at any reading ceased to count toward uninterrupted maintenance. The separate endpoint count allows exit and re-entry. Dominant cells met the original 80% own-marker and 10% opposing-marker cutoffs.

The common-dose series covered 0.060–0.100 model units, including 0.06225 and 0.06250. Previously tested lower concentrations that already failed at 24 hours also fail the longer continuous endpoint. A second series set ligand relative to each preparation's positive baseline and high plateau. The registered refinement sampled the boundaries of the best-performing intervals and the edges of single-marker retention. It resolved selected absolute dose intervals to 0.00025 and fractional intervals to one percentage point. Intermediate doses elsewhere remain untested. [Protocol and refinement rule](ligand_maintenance_time_protocol.md) · [Preceding 24-hour titration](ligand_maintenance_level_assessment.md)

## Numerical checks and saved results

Both timesteps agreed on the 38/48 and 9/48 counts and the identities of the passing preparations at 0.06250, the 48-hour passing window, and the best 96-hour yield. The primary grid comprised 44 absolute concentrations and 36 fractions. The separate upper-dose check added six concentrations. Both resolutions reproduced all 64 matching 24-hour prefixes in the primary series and the full 96-hour own-baseline and own-high controls. At any primary dose and horizon, no more than one history changed a group outcome between timesteps, and at most four of 768 terminal cell labels changed. All scaled ligand-balance errors were below 6.3 × 10⁻¹³. Independent calculations recovered the same retained cell IDs and the 96-hour retained cells were a subset of those retained at 48 and 24 hours.

[Counts by dose and horizon](../archive/study-reviews/2026-11-24-ligand-maintenance-time/doses.csv) · [Cell IDs and first loss times by history](../archive/study-reviews/2026-11-24-ligand-maintenance-time/histories.csv) · [Primary numerical audit](../archive/study-reviews/2026-11-24-ligand-maintenance-time/assessment.json) · [Upper-dose audit](../archive/study-reviews/2026-11-24-ligand-maintenance-time/upper_extension_assessment.json)

Full hourly states and run manifests are in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/ligand-maintenance-time-v1/`. [Simulation](../benchmarks/stage_response/ligand_maintenance_time.py) · [Scoring](../benchmarks/stage_response/ligand_maintenance_time_score.py)
