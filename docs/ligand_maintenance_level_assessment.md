# How much ligand kept both marker groups for 24 hours?

**0.06250 model ligand units was the lowest tested common concentration that sustained both groups in all 48 preparations.** At 0.06225, 47 passed. History 24 still retained its NANOG group but lost the required GATA6 group. This brackets the observed cohort transition to one dose increment of 0.00025 model units. Even the lowest high plateau in the cohort was above 0.0687, so every preparation experienced a step down at the successful common dose.

| Common ligand concentration | Preparations retaining their NANOG group | Preparations retaining their GATA6 group | Preparations retaining both |
|---:|---:|---:|---:|
| 0 | 48/48 | 0/48 | 0/48 |
| 0.05325 | 48/48 | 24/48 | 24/48 |
| 0.05825 | 48/48 | 44/48 | 44/48 |
| 0.06225 | 48/48 | 47/48 | 47/48 |
| **0.06250** | **48/48** | **48/48** | **48/48** |

The lowest successful concentration for an individual preparation ranged from 0.04400 to 0.06250 on the tested grid. Every preparation kept at least two NANOG-dominant cells at every dose, including zero ligand. GATA6 retention therefore determined which preparations passed. At 0.06250, **225 of the 450 originally GATA6-dominant cells** and **283 of 302 originally NANOG-dominant cells** kept their profiles across the full day on the fine timestep. Every preparation retained at least two members of each group who also persisted in its matched high-ligand control. Maintaining two identifiable groups allowed considerable turnover of individual marker profiles.

![Twenty-four-hour retention by constant absolute ligand and by the fraction of each preparation's own plateau rise retained.](figures/ligand_maintenance_level.png)

## Stepping down by the same fraction

All 48 passed when each retained **46% of its own baseline-to-plateau rise**. Retaining 45% gave 46/48, with histories 14 and 40 below the GATA6 criterion. At 46%, the imposed concentration ranged from 0.05504 to 0.07415 (median 0.06390). The absolute and fractional rules answer different dosing questions. Applying 0.06250 to every preparation retained between 13.5% and 69.9% of the original rise, depending on the preparation. Returning directly to each preparation's own baseline gave 3/48, reproducing the earlier withdrawal result.

| Share of the rise retained | Preparations sustaining both groups |
|---:|---:|
| 0% (own baseline) | 3/48 |
| 22% | 25/48 |
| 33% | 44/48 |
| 45% | 46/48 |
| **46%** | **48/48** |
| 100% (own high plateau) | 48/48 |

## What counted as maintenance?

The 48 preparations each repeated their own archived climb followed by 120 hours at their own high ligand concentration. At that point all contained both marker groups. Every dose branch began with the identical 16 cells as its matched control, including their marker levels, ERK gains and future noise. The ligand step occurred immediately after the initial reading. The primary test required at least two of the same NANOG-dominant cells and at least two of the same GATA6-dominant cells to remain in their respective groups at every hourly reading from 0 through 24. Each cell's dominant marker had to stay at or above 80% of its reference value and the other at or below 10%. A cell leaving its band even once ceased to count.

The absolute-dose series imposed a single concentration on all preparations. The fractional series retained a common share of each preparation's own rise above baseline, using $L=B+f(H-B)$. Here $B$ is ligand at +72 hours after the earlier restoration of the original kinetics, and $H$ is the preparation's high plateau. The median baseline was 0.04524 (range 0.03871–0.05765) and the median high level was 0.08490 (range 0.06873–0.09793). The same fraction can therefore correspond to different concentrations across preparations.

The dose grid, refinement rule and 24-hour endpoint were fixed before simulation. Fine and coarse timesteps shared the underlying noise increments. The protocol reports the smallest *tested* dose and the immediately lower tested dose. Group counts describe these paired, nondividing simulated preparations under a constant shared ligand input. The experiment measures short-term maintenance of expression profiles. Longer-term commitment and the concentrations required in embryos remain open. [Registered protocol](ligand_maintenance_level_protocol.md) · [Preceding plateau-duration study](ligand_plateau_duration_assessment.md)

## Numerical checks and saved evidence

Both timesteps identified the same cohort thresholds at half, 90% and full retention on both dose axes. Of 98 dose conditions, two had a single discordant history between timesteps (0.05250 absolute and a 29% fraction). Across all doses, at most 9 of 768 terminal cell labels differed. Each resolution reproduced every hourly cellular state of the archived baseline and high controls exactly. Independent cell-ID scans agreed, and the maximum scaled ligand balance error was below 9.4 × 10⁻¹⁴. No preparation that passed lost group-level retention at a higher tested dose on either axis.

[Counts by dose](../archive/study-reviews/2026-11-24-ligand-maintenance-level/doses.csv) · [Lowest passing dose by preparation](../archive/study-reviews/2026-11-24-ligand-maintenance-level/lowest_by_history.csv) · [Retained cell IDs](../archive/study-reviews/2026-11-24-ligand-maintenance-level/histories.csv) · [Resolution and threshold checks](../archive/study-reviews/2026-11-24-ligand-maintenance-level/assessment.json)

Full hourly states at the two resolutions are in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/ligand-maintenance-level-v1/`. [Simulation](../benchmarks/stage_response/ligand_maintenance_level.py) · [Scoring](../benchmarks/stage_response/ligand_maintenance_level_score.py)
