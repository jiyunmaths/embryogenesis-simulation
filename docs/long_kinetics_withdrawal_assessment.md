# The three-change groups persist intermittently and the four-change groups recover

The [paired ligand clamp and replay test](four_change_recovery_ligand_assessment.md) examines how the shared signal contributes to the late four-change recovery described below.

Restoring baseline kinetics at 40 hours gave two different time courses. The three-change preparations generally kept a mix of NANOG- and GATA6-dominant cells as individual cells left and returned to their marker bands. The four-change preparations all lost that mix in the earlier window, then all regained it. The first return occurred between +117 and +164 simulated hours after withdrawal, with a median of +145 h across 48 histories. This extends the [72-hour withdrawal results](subset_kinetics_withdrawal_assessment.md).

## Did the same cells persist in the three-change set?

These counts follow the cells tagged at withdrawal that were also in their starting band at +72 h. Each row uses the same cells across time.

| Original band | In the original band at +72 h | Also in it at +336 h | In it at every hourly reading from +72 to +336 h | Reached the opposite dominant band at least once during the extension |
|---|---:|---:|---:|---:|
| NANOG | 313 | 312 | 160 | 0 |
| GATA6 | 320 | 268 | 1 | 11 |

Of the 319 GATA6 tags that left their original band at some reading, 308 never entered the NANOG-dominant band during the extension. At the endpoint, 268 were GATA6-dominant again, 11 were NANOG-dominant, seven were coactive and 34 were intermediate, among the 320 tags. Marker-band departures frequently resolved back to GATA6 dominance.

A preparation counted as mixed when at least two cells of each dominant state were present together. At +336 h, **48/48 preparations had two original cells per band**, compared with 47/48 at +72 h. In 46/48, the same two or more original cells per group qualified at both endpoints. In 38/48, at least two original cells per group qualified at every hourly reading from +72 to +336 h when membership could vary. **Zero of 48** kept two particular original cells per group in band at every reading over that interval. Over the final 24 h, **40/48** met this same-cell criterion. The matched maintained branch retained the same two or more cells per group throughout the entire extension in 41/48 histories.

## When did the four-change set recover?

| Hours after withdrawal | Mixed preparations, any cells | Mixed preparations, original tags in their original bands | Original NANOG tags in band | Original GATA6 tags in band |
|---:|---:|---:|---:|---:|
| 72 | 0/48 | 0/48 | 7/162 | 232/558 |
| 96 | 0/48 | 0/48 | 55/162 | 0/558 |
| 120 | 1/48 | 1/48 | 139/162 | 8/558 |
| 168 | 48/48 | 47/48 | 145/162 | 207/558 |
| 240 | 48/48 | 47/48 | 146/162 | 232/558 |
| 336 | **48/48** | **47/48** | **142/162** | **241/558** |

All 48 histories had at least one recovery episode in which two particular cells of each marker state held those states for a full 24 hours (25 consecutive readings). The median start of the first such episode was +146.5 h (range +119 to +166 h). Requiring those same cells to carry the matching original tags gave 47/48 histories, with median start +147 h. Over the final 24 h, all 48 met the fixed-cell criterion with any cells and 44/48 met it with original tags. In the maintained four-change branch, 42/48 were mixed at +336 h.

The recovered groups had different members. At +336 h, 310 of the 558 original GATA6-dominant cells were NANOG-dominant, while 241 were GATA6-dominant, one was coactive and six were intermediate. By contrast, 142 of 162 original NANOG tags were back in their starting band. A recovered mixture therefore permits substantial reassignment of individual cells.

![Hourly marker retention and the number of mixed preparations under restoration and maintained kinetics. The dotted vertical line marks the previous endpoint.](figures/long_kinetics_withdrawal.png)

## Scope and numerical checks

The simulations followed the same 48 histories and their 16 nondividing cells with an evolving shared ligand, continuing intrinsic noise, fixed cell-specific ERK sensitivities and unchanged marker thresholds. The registered follow-up ends at +336 simulated hours on the assumed clock. It measures persistence in a communicating population. Sampling was hourly, so shorter excursions and the exact time of crossing between readings remain unresolved. Reference runs for the two-change set are also included. At +336 h all 48 were mixed and 47/48 had both original groups. [All landmarks, controls and recovery intervals](../archive/study-reviews/2026-11-24-long-kinetics-withdrawal/landmark_counts.md)

Continuation from +71 h reproduced every archived cellular component and ligand value at +72 h exactly in both branches, all three sets and both timesteps. At +336 h the largest fine/coarse discrepancy in a tagged-cell retention rate was 0.30 percentage points, and the two resolutions disagreed on at most one of 768 individual marker classes per branch. Both resolutions identified the same histories for the four-change recovery and for the three-change full-interval same-cell result. The final 24-hour same-cell result differed in one three-change restored history. All checks met their registered thresholds. The per-cell export reproduced each landmark count, and an independent sliding-window calculation reproduced each preparation's first mixed reading and first same-cell 24-hour episode. [Protocol](long_kinetics_withdrawal_protocol.md) · [Numerical audit and paired uncertainty intervals](../archive/study-reviews/2026-11-24-long-kinetics-withdrawal/assessment.json)

[Per-cell outcomes with history and cell ID](../archive/study-reviews/2026-11-24-long-kinetics-withdrawal/cells.csv) · [Per-history first returns and sustained episodes](../archive/study-reviews/2026-11-24-long-kinetics-withdrawal/histories.csv) · [Simulation code](../benchmarks/stage_response/long_kinetics_withdrawal.py) · [Scoring code](../benchmarks/stage_response/long_kinetics_withdrawal_score.py)

Hourly cellular states and shared ligand trajectories are stored in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/long-kinetics-withdrawal-v1/`.
