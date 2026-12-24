# A midcourse ligand increase sustained both original marker groups in 44 of 48 preparations

All 48 preparations retained both groups through the first 48 hours at 0.07075. Of 72 second concentrations tested, the best common schedule increased ligand to **0.09375 model units** and retained both groups through hour 96 in **44/48**. Both timesteps identified the same 44 preparations. Keeping 0.07075 for the full experiment gave 34/48 on the fine timestep and 33/48 on the coarse timestep. The best downward step gave 33/48. Holding 0.09375 from the start retained both groups in 45/48.

| Ligand, hours 0–48 | Ligand, hours 48–96 | NANOG group retained | GATA6 group retained | Both groups retained |
|---:|---:|---:|---:|---:|
| 0.07075 | 0 | 47 | 0 | 0 |
| 0.07075 | 0.06250 | 47 | 17 | 17 |
| 0.07075 | 0.07050 | 47 | 34 | 33 |
| 0.07075 | 0.07075 | 47 | 35 | 34 |
| 0.07075 | 0.08475 | 47 | 41 | 40 |
| 0.07075 | **0.09375** | **47** | **45** | **44** |
| 0.07075 | 0.10500 | 46 | 45 | 43 |
| 0.07075 | 0.14000 | 3 | 47 | 3 |
| 0.07075 | 0.20000 | 0 | 47 | 0 |

Counts in the table are preparations out of 48 on the fine timestep. The lowest maximizing second dose was 0.09375 on both timesteps. Every sampled dose from 0.09375 through 0.10125 retained the same 44 histories on both resolutions. The fine timestep alone continued to give 44 at some higher doses. Of the downward steps, 0.07025 and 0.07050 tied at 33/48 on the paired-timestep criterion. [Every dose and both resolutions](../archive/study-reviews/2026-11-25-two-stage-ligand/doses.csv)

![Paired four-day retention by second concentration and survival trajectories for the best two-stage schedule and two matched constant controls.](figures/two_stage_ligand.png)

## Which histories did the switch help?

Relative to staying at 0.07075, stepping up to 0.09375 gained ten histories on the fine timestep and eleven on the coarse timestep. Every history that passed without the switch also passed with the increase. Against the matched 0.09375 constant, the two-stage schedule gained history 18 and lost histories 11 and 15 at both timesteps. Thus a midcourse increase helped some preparations that otherwise lost their GATA6 group, and the earlier ligand exposure still influenced which histories passed.

At the selected dose the four failures occurred in different cells and at different times. On the fine timestep, history 11 fell below two continuously retained GATA6 cells at hour 52, history 29 at hour 61, and history 15 at hour 90. History 6 fell below two continuously retained NANOG cells at hour 87. Across the entire tested dose grid, history 6 never retained its NANOG group and history 15 never retained its GATA6 group. The other 46 preparations each passed at one or more second doses. A different second level for each preparation would therefore still leave two failures in this cohort.

At hour 96, all 48 preparations on the selected schedule had at least two original cells of each class back in their respective bands. Requiring the same cells only from hour 48 onward gave 47/48. Counting every hourly reading from hour 0 gave 44/48. Those four histories lost uninterrupted membership even though both groups were present at the end. [Per-history cell IDs and first loss hours](../archive/study-reviews/2026-11-25-two-stage-ligand/histories.csv)

## What counted as success?

Each schedule used the same 48 simulated preparations, with 16 individually indexed cells per preparation. After the earlier climb and 120-hour high plateau, hour 0 was the switch to 0.07075 model ligand units. From hour 48 through 96, one common second concentration was imposed on all 48 preparations. Branches shared the same complete cellular state at hour 48 and the same subsequent noise for every cell.

A preparation passed if at least two particular original NANOG-dominant cells and at least two particular original GATA6-dominant cells stayed in their respective bands at every one of the 97 hourly readings. A dominant cell expressed its own marker at or above 80% of its reference and its opposing marker at or below 10%. A cell that left its band during the first two days remained ineligible even if it returned before the switch. On the fine timestep, 266 NANOG and 235 GATA6 cells were still eligible across the cohort at hour 48. Every preparation had at least two of each.

The screen included drops to zero, no change, moderate increases and high steps up to 0.200. The search rule refined dose intervals near the best joint responses and the limits for retaining each individual marker. The primary count is the number of *the same preparations* passing at both timesteps. Dose limits apply to the tested schedules and to the sampled hourly marker profiles, with one 48-hour switch and fixed subsequent noise. [Registered protocol](two_stage_ligand_protocol.md) · [Previous constant-ligand comparison](ligand_maintenance_time_assessment.md)

## Numerical checks

The 43 starting doses and 29 refinement doses were run at two timesteps. The unchanged-clamp path reproduced every archived cell state in the second half exactly. The two 0.09375 constant controls were run from the original release state with matched noise. Independent membership calculations agreed on retained cell IDs. Across the two-stage doses, at most one preparation's joint outcome and three of 768 terminal cell labels differed between timesteps. The maximum scaled ligand-balance residual across the stepped branches was below 3.2 × 10⁻¹³. The selected schedule and the quoted cohort counts use the same preparations that were screened. [Audit and paired controls](../archive/study-reviews/2026-11-25-two-stage-ligand/assessment.json) · [Simulation](../benchmarks/stage_response/two_stage_ligand.py) · [Scoring](../benchmarks/stage_response/two_stage_ligand_score.py)

The post-switch hourly trajectories, matched controls and run manifest are in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/two-stage-ligand-v1/`. The first 48 hours are the hash-verified shared prefix recorded in the [registration](../archive/study-launches/2026-11-25-two-stage-ligand/registration.json).
