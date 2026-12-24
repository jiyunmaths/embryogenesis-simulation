# Brief marker dips, noise vulnerability and conditional recovery after a strong challenge

**All four original failures arose when a cell's dominant marker briefly dipped below its cutoff.** Each triggering cell returned to its original band within one or two hourly readings, with the opposing marker still low. By contrast, a controlled opposing ligand pulse could leave a cell in the opposite regulatory state long after ligand was restored. Both outcomes are possible in this circuit, and the uninterrupted-band criterion alone cannot distinguish them.

![Own-marker traces aligned at the four original losses, failure frequencies under new noise, and recovered versus switched cells after pulse withdrawal.](figures/marker_loss_memory.png)

## 1. What happened to the cells that triggered the four failures?

The original schedule held ligand at 0.07075 for 48 h and then at 0.09375 until hour 96. Failure occurred at the reading that left fewer than two continuously retained original cells of either marker class. The table follows the fine-timestep triggering cell on all three archived trajectories. Values are normalized to each marker's reference maximum. The dominant marker cutoff is 0.80. None of the four triggering events crossed the opposing-marker cutoff of 0.10.

| History/cell | Marker | First triggering exit → first return (h) | Lowest own marker in that excursion | Same cell under unchanged 0.07075 | Same cell under constant 0.09375 from hour 0 |
|---|---|---:|---:|---|---|
| 6/1 | NANOG | 87 → 89 | 0.7503 | Out at 87, back at 88 | Out at 87–88, back at 89 |
| 11/1 | GATA6 | 52 → 53 | 0.7940 | Five excursions, first at 51 | Stayed in band throughout |
| 15/9 | GATA6 | 90 → 91 | 0.7662 | Excursions at 89–90 and 92 | Excursions at 90 and 92 |
| 29/4 | GATA6 | 61 → 62 | 0.7886 | Out at 61, back at 62 | Out at 61, back at 62 |

History 15's triggering cell briefly left again at hour 92 on the staged path. Across all 63 initially dominant cells in the four index histories, 40 left their original band at least once. Of 79 excursions, 70 lasted one or two observed readings and nine lasted longer. Every one of the 63 cells finished in its own band, and none was observed in the opposite dominant band, even for one reading. A one-reading absence bounds the event at the hourly sampling resolution. The trajectories do not provide an exact continuous-time duration.

History 6 is sensitive to timestep at the individual-cell level. Four NANOG cells remained eligible at the fine switch and three at the coarse switch. The coarse trigger was cell 14 at hour 69 with return at 70. Both timesteps gave four failed preparations and a brief own-marker dip for each trigger; histories 11, 15 and 29 agreed on triggering cell and hour. [Hourly marker traces](../archive/study-reviews/2026-11-25-marker-loss-memory/cell_trajectories.csv) · [Excursion depths and returns](../archive/study-reviews/2026-11-25-marker-loss-memory/excursions.csv)

## 2a. Does the same preparation or cell fail with a new future?

We replayed the original hour-48 states and their fixed ERK gains at 0.09375, using the original future, zero future noise, and 24 independent future noise streams for each of the same 48 preparations. The original-noise replay reproduced the archived states exactly. Removing future noise preserved all 48 preparations and every cell still eligible at hour 48, through hour 96. With fresh noise, 39–47 preparations passed per replay (fine median 44). These are repeated futures for fixed histories.

| Index history | Fresh futures with group failure (fine) | Fresh futures in which the original triggering cell left its band | Fresh futures in which that same cell triggered group loss |
|---|---:|---:|---:|
| 6 | 0/24 | 6/24 | 0/24 |
| 11 | 10/24 | 6/24 | 6/24 |
| 15 | 2/24 | 10/24 | 1/24 |
| 29 | 8/24 | 6/24 | 6/24 |

The four selected histories failed in 20/96 history–future pairs (20.8%), compared with 83/1,056 (7.9%) among the 44 previously passing histories. This descriptive comparison conditions on the original result. Histories 11 and 29 each had exactly two eligible GATA6 cells at the switch; one exit by either cell sufficed to fail. In history 15 the original triggering cell exited in ten fresh futures but triggered group loss only once. Cell-specific rankings of exit frequency correlated weakly between the first and last twelve draws (Spearman 0.08 for NANOG and 0.16 for GATA6). The data support differences in vulnerability across checkpoints alongside a strong contribution from future noise. They leave the separate contributions of cell state, gain and prior history unresolved.

Finite repeat counts matter. A history with 10 failures in 24 draws has a 95% exact binomial interval of 22–63% for its conditional failure probability; zero in 24 gives an upper bound of 14%. The coarse timestep gave 4/24 failures for history 6 and 10, 2 and 8 for the other three histories. Across all 24 draws at most one preparation per draw differed between timesteps. [History-level outcomes](../archive/study-reviews/2026-11-25-marker-loss-memory/noise_histories.csv) · [Same-cell triggers](../archive/study-reviews/2026-11-25-marker-loss-memory/noise_trigger_cells.csv) · [Exit risk for every eligible cell](../archive/study-reviews/2026-11-25-marker-loss-memory/noise_cell_risk.csv)

## 2b. After an effective opposing pulse, do cells recover or switch?

We copied the hour-48 cells, gave both origins the same 0.09375 ligand for 24 h, applied a zero-ligand or high-ligand (0.200) pulse, and restored 0.09375. Intracellular concentrations stayed continuous. The challenge was deterministic to measure the response to the pulse independently of further noise. Every treatment had a time-matched sham. Primary results retain native ERK gains and count only a cell that stayed in its original band throughout its sham and left that band during the pulse. All 235 eligible GATA6 tags and 264 of 266 NANOG tags met these conditions under their respective opposing pulses. Counts below are cells from the same 48 preparations.

| Origin and opposing pulse | Effective cells | Reached opposite band during pulse | Recovered original band after washout | Settled in opposite band |
|---|---:|---:|---:|---:|
| GATA6, zero ligand for 24 h | 235 | 235 | 112 (44 histories) | 123 (45 histories) |
| GATA6, zero ligand for 72 h | 235 | 235 | 89 (43 histories) | 146 (47 histories) |
| NANOG, high ligand for 24 h | 264 | 2 | 0 | 264 (48 histories) |
| NANOG, high ligand for 72 h | 264 | 264 | 0 | 264 (48 histories) |

The GATA6 recoveries are evidence for conditional memory in individual cells: after all 235 had expressed NANOG dominance during the 24-hour pulse, 112 regained GATA6 under the restored common input. The other 123 maintained NANOG. For NANOG-origin cells, a later switch was often invisible at pulse withdrawal: only two had reached the GATA6 band at 24 h, yet all 264 eventually did. The matched shams retained their original NANOG state. With gains standardized to one from the common-input preconditioning onward, all 235 GATA6-origin cells settled NANOG after either low pulse. This sensitivity implicates the imposed gain setting in the recovery split. The two pulse directions have different strengths and do not establish a universal ordering of commitment strength.

For each settled call the final 25 hourly readings had to share the class. At the registered +480 h recovery readout, residual drift or unresolved marker status flagged 22 cell–pulse combinations in the native low-ligand arms, including 14 eligible displaced cells. A separately registered extension followed those cells and their shams until both solvers agreed and normalized drift fell below 1e-6 per model unit, at +960 or +1440 simulated hours. In the 72-hour low-pulse arm six eligible cells changed final classification relative to the original +480 h readout; the table includes the resolved outcomes. These long times are numerical settling horizons. [Settled outcomes](../archive/study-reviews/2026-11-25-marker-loss-memory/settled_challenge.csv) · [Individual pulse responses at +120 and +480 h](../archive/study-reviews/2026-11-25-marker-loss-memory/challenge_cells.csv) · [Extended cells](../archive/study-reviews/2026-11-25-marker-loss-memory/settling_extension.csv)

## Verification and scope

The stochastic study reused the original circuit, noise amplitude and paired timestep construction. The maximum scaled ligand-budget residual was below 1.2 × 10⁻¹³. DOP853 and RK45 agreed on deterministic sham eligibility, effective exposure and final classes, including the settling extension; the largest normalized trajectory difference in the original challenge was 6.83 × 10⁻⁵. The challenge supports conditional recovery and persistent rewriting under a supplied common ligand in these nondividing simulated cells. Sustained marker changes alone do not establish a lineage fate in an embryo.

[Registered design](marker_loss_memory_protocol.md) · [Settling extension registration](../archive/study-launches/2026-11-25-marker-loss-memory/settling_extension.json) · [Numerical and noise audit](../archive/study-reviews/2026-11-25-marker-loss-memory/assessment.json) · [Settling audit](../archive/study-reviews/2026-11-25-marker-loss-memory/settling_audit.json) · [Simulation](../benchmarks/stage_response/marker_loss_memory.py) · [Scoring](../benchmarks/stage_response/marker_loss_memory_score.py)

Full replay and challenge trajectories are in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/marker-loss-memory-v1/`.
