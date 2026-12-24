# Is donor GATA6 needed in the 56 residual pairings?

**Zero of 56 pairings stayed double-positive after receiving only donor NANOG and receptor.** All 56 recovered NANOG dominance. In copies of the same pairs, adding the donor’s higher starting GATA6 kept all 56 double-positive through the entire 1111-hour observation. Both arms retained the recipient’s initial active ERK and used the same fixed ligand, 0.05790566688642863 model units. Only the starting GATA6 concentration differed between the two arms.

| Starting concentrations supplied by the donor | Stayed double-positive | Settled NANOG-dominant |
|---|---:|---:|
| NANOG + receptor | 0/56 | 56/56 |
| GATA6 + NANOG + receptor | 56/56 | 0/56 |

Each run began at the original double-positive checkpoint with full GATA6 feedback restored and all four intracellular variables free to evolve. The NANOG–receptor transfers first left the double-positive band between simulated hours 65 and 83 (median 72) and first entered the NANOG-dominant band between hours 76 and 94 (median 83). All met the settled endpoint rule at hour 1111. Every triple-transfer control stayed double-positive at every hourly reading and reproduced its archived marker trajectory. [Registered comparison](lower_ligand_nanog_receptor_protocol.md) · [Pair IDs, outcomes and first-exit times](../archive/study-reviews/2026-11-26-lower-ligand-nanog-receptor/pairs.csv)

The 56 pairings reuse eight recipient cells and 14 donors from 22 simulated preparations. They were originally selected because both GATA6 + NANOG and GATA6 + receptor transfers led to NANOG recovery. The present test completes the three possible two-component combinations. In these specific pairings, each two-component transfer led to recovery, whereas transferring all three concentrations together preserved double positivity. This establishes a requirement for the donor’s starting GATA6 level in this matched transfer at this ligand. GATA6 remained expressed and active in both arms. [Previous double and triple transfers](lower_ligand_triple_swap_assessment.md)

DOP853 and independently expressed RK45 rates agreed on every hourly band. Coarser formation inputs preserved all 56 endpoint comparisons, including the 49 pairs that still met both original selection criteria on those inputs. Seven NANOG–receptor trajectories had at least one different hourly marker reading on coarser inputs. The frozen predictor forecast NANOG for all 56 in both arms and missed the effect of adding donor GATA6. [Numerical assessment](../archive/study-reviews/2026-11-26-lower-ligand-nanog-receptor/assessment.json) · [Simulation manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/lower-ligand-nanog-receptor-v1/run.json)
