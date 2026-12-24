# The climb can start recovery and a subsequent plateau sustains both marker groups

A finite ligand climb gave 35 of 48 preparations a 24-hour episode with both NANOG- and GATA6-dominant cells. After ligand returned to baseline, only four preparations had a complete 24-hour episode and none sustained both groups throughout the final day. When the same climb was followed by a constant high plateau, all 48 sustained both groups during the final day. Stepping straight to that identical high concentration at +72 h gave only two sustained recoveries. Delaying the step increased the count to 32 or 38, depending on when it was applied.

## The comparison

The 48 preparations all came from the same four-change histories and were unmixed at +72 h after withdrawal of the kinetic changes. The early ligand dip was omitted throughout. Each preparation had its own baseline (ligand at +72 h) and high plateau (median ligand over its final 49 hourly readings, +288 to +336 h). Across histories the median baseline and high concentrations were 0.0452 and 0.0849 in model units. The climb began when the recorded ligand rose back above baseline, at a median of +100.8 h. Plateau arrival was the first reading at 90% or more of the baseline-to-high change followed by eight more qualifying hourly readings, at a median of +159 h (range +125 to +252 h). All times are measured from the 40-hour withdrawal, with the intervention study starting at +72 h.

A qualifying episode required at least two particular NANOG-dominant cells and two particular GATA6-dominant cells to hold their respective bands at all 25 readings spanning 24 hours. The table counts preparations. Different episodes within the same preparation may have different members.

| Ligand input | Sustained at least once | Sustained for a full day entirely after removal or high step | Sustained throughout the final 24 h |
|---|---:|---:|---:|
| Climb, then return to baseline | 35/48 | 4/48 | 0/48 |
| Immediate high step at +72 h | 2/48 | 2/48 | 2/48 |
| Climb, then constant high plateau | **48/48** | **48/48** | **48/48** |
| High step at the natural start of the climb | 32/48 | 32/48 | 29/48 |
| High step at natural plateau arrival | 38/48 | 38/48 | 33/48 |
| Baseline throughout | 3/48 | — | 0/48 |

![Per-history ligand interventions summarized by their median and the number of preparations completing a sustained recovery by each simulated hour.](figures/ligand_climb_plateau.png)

## When did each part matter?

**During the climb.** Of the 35 successful climb-only histories, 34 completed their first 24-hour episode by ligand removal and one episode straddled removal. Four of these histories had a later episode entirely after removal. Lengthening the climb changed its success rate. Removing it at 80%, 90% or 95% of the excursion gave 24, 35 and 41 sustained recoveries, respectively. At every cutoff, exactly four had a full-day episode after removal and zero maintained both groups throughout the final day. Five of 48 in the primary climb-only arm still met the group criterion at the single final reading.

**On the plateau.** After a climb, replacing the natural high trace with a constant plateau preserved the first sustained recovery hour in every preparation. All 48 also sustained both groups over the final 24 h with either plateau. The result was different when the cells entered the same high plateau directly from baseline. At matched plateau arrival and with identical subsequent ligand exposure, the preceding climb gained ten sustained recoveries (48 versus 38, paired difference 20.8 percentage points, 95% history-bootstrap interval 10.4–33.3). The same-cell final-day counts were 48 versus 33. An abrupt step can therefore work after a delay, while the preceding ligand history makes recovery more reliable in this cohort.

**Which profiles formed.** At +336 h, 696 of 768 cells were NANOG-dominant after the climb was removed. An immediate step left 735/768 GATA6-dominant. The climb followed by a plateau yielded 301 NANOG-dominant and 456 GATA6-dominant cells, with two coactive and nine intermediate. Among the 48 sustained recoveries in that arm, 43 had a full-day episode with cells retaining their original withdrawal-era marker assignments in both groups. [All conditions, onset times and terminal composition](../archive/study-reviews/2026-11-24-ligand-climb-plateau/recovery_counts.md)

## Scope and checks

The paired preparations shared their starting state, ERK gains, 16 cell IDs, restored kinetics and subsequent stochastic inputs. Differences in timing also change duration and cumulative exposure. The measurements apply to hourly marker profiles in this nondividing circuit through +336 h. The plateau definition was registered from ligand alone. The earlier baseline and unmodified rise-only trajectories were reused as hash-verified references. [Protocol](ligand_climb_plateau_protocol.md) · [Previous dip and rise study](ligand_dip_rise_assessment.md)

The two timestep levels identified exactly the same histories for ever-mixed, sustained, fully post-handoff sustained, and endpoint criteria across all arms. An independent scan of saved hourly cell identities reproduced the sustained-recovery calls. The fine and coarse first sustained start times differed by at most one hour in the three primary arms. In the delayed plateau-arrival control, the largest difference was 24 hours (history 43, +253 versus +277 h). The median difference was zero and its recovery classification agreed. At most two of 768 cells per arm changed endpoint label across resolutions. Each new trajectory matched the corresponding reference through divergence of the imposed ligand, and scaled ligand balance residuals stayed below 2 × 10⁻¹². [Per-history results](../archive/study-reviews/2026-11-24-ligand-climb-plateau/histories.csv) · [Audit and paired comparisons](../archive/study-reviews/2026-11-24-ligand-climb-plateau/assessment.json)

Full trajectories are stored in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/ligand-climb-plateau-v1/`. [Simulator](../benchmarks/stage_response/ligand_climb_plateau.py) · [Scoring code](../benchmarks/stage_response/ligand_climb_plateau_score.py)
