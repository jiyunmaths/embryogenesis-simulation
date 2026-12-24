# The later ligand rise restores both marker groups

The [climb and plateau experiment](ligand_climb_plateau_assessment.md) tests which parts of that rise support sustained recovery.

Replaying the later rise alone restored two or more NANOG-dominant and two or more GATA6-dominant cells for at least 24 hours in all 48 four-change preparations. Replaying the dip alone produced zero recoveries, even at a single hourly reading. The full dip-then-rise trajectory also restored both groups in all 48; its first sustained episode began a median of 23 hours later than the rise alone in the same preparations.

## What counted as recovery?

All preparations started unmixed at +72 hours after the kinetic changes were withdrawn. The dip was the part of each preparation's own ligand trace below its +72 h level, including the ascent back to that level. The rise was the subsequent trace above that level. These parts separated at a single return crossing per history, at a median of +100.8 h (range +89.3 to +118.3 h). Removing a part held ligand at that preparation's +72 h value for the corresponding time. The rise therefore began at the same age with or without the preceding dip. All other conditions, including each cell's subsequent random inputs, remained paired.

The primary score required the same two or more cells in each marker band across 25 consecutive hourly readings. The table reports when the qualifying episode **began**; confirmation required 24 further hours. Times are simulated hours since kinetics withdrawal. Histories without a qualifying episode contribute to the denominator and have no assigned onset time.

| Input from +72 h | Mixed at any reading | Sustained both groups for 24 h | First sustained episode, median start (range) | Sustained with original tags¹ | Same cells mixed for the final 24 h |
|---|---:|---:|---|---:|---:|
| Fixed at +72 h | 17/48 | 3/48 | +220 h (160–282) | 3/48 | 0/48 |
| Dip alone | 0/48 | **0/48** | — | 0/48 | 0/48 |
| Rise alone | 48/48 | **48/48** | +123.5 h (112–154) | 43/48 | 48/48 |
| Dip then rise | 48/48 | **48/48** | +146.5 h (119–166) | 47/48 | 48/48 |

¹ The stricter score requires cells tagged as NANOG-dominant or GATA6-dominant at the 40 h withdrawal to sustain their respective starting profiles. An individual cell must stay in band throughout the counted episode for either score.

![The actual ligand waveforms and the number of preparations that had completed a qualifying 24-hour episode by each hour.](figures/ligand_dip_rise.png)

## What did the dip change?

Adding the rise to the fixed control gained 45 sustained recoveries and lost none. Adding it after the dip gained 48 and lost none. Five histories in the rise-only arm briefly met the instantaneous mixed criterion before their ligand rose above baseline. All 48 first sustained episodes began *after* the rise started, a median of 21.2 h after that history's crossing.

Preceding the rise with the dip delayed the first sustained episode in 47 histories and left its timing unchanged in one. The median paired delay was 23 h (95% paired history-bootstrap interval 11–29 h). With the original-tag requirement, adding the dip gained four sustained recoveries and lost none (43/48 to 47/48). Both groups were recovered by +336 h under both rising inputs, but the cells taking each state differed.

| Ligand input | NANOG-dominant at +336 h | GATA6-dominant | Coactive | Intermediate |
|---|---:|---:|---:|---:|
| Fixed at +72 h | 721 | 16 | 10 | 21 |
| Dip alone | 754 | 4 | 5 | 5 |
| Rise alone | 297 | 457 | 3 | 11 |
| Dip then rise | 489 | 269 | 1 | 9 |

Each row describes the same 768 cell IDs in 48 preparations. Among the 558 cells originally tagged GATA6-dominant, 171 ended NANOG-dominant after rise alone versus 310 after dip then rise. This illustrates how a transient early ligand difference can alter the later balance while giving the same frequency of sustained coexistence. The replay isolates the entire above-baseline segment, which includes both the climb and the prolonged higher ligand level. Distinguishing the climb from the ensuing plateau would require a separate comparison.

## Numerical checks and records

Both timestep levels agreed on all histories' recovery classifications, including sustained episodes using the original tags. The levels also agreed on every endpoint cell classification; the first qualifying starting hours differed by at most one hourly reading. The full-sequence and flat runs reproduced every archived hourly cellular state from the matching controls. For each isolated segment, the trajectory before the split matched its respective reference exactly. The largest scaled imposed-ligand balance residual was below 1 × 10⁻¹². A second moving-window calculation verified sustained recovery directly from cell trajectories. The observation horizon was +336 h and the preparations contained 16 nondividing cells each. [Protocol](ligand_dip_rise_protocol.md) · [Prior clamp and replay](four_change_recovery_ligand_assessment.md) · [Per-history events and split times](../archive/study-reviews/2026-11-24-ligand-dip-rise/histories.csv) · [Numerical and paired results](../archive/study-reviews/2026-11-24-ligand-dip-rise/assessment.json)

The full trajectories are saved in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/ligand-dip-rise-v1/`. [Simulator](../benchmarks/stage_response/ligand_dip_rise.py) · [Scoring and independent checks](../benchmarks/stage_response/ligand_dip_rise_score.py)
