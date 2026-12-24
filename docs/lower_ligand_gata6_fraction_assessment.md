# How much donor GATA6 kept each cell double-positive?

Across the same 56 donor–recipient pairings, the smallest tested increase that preserved double positivity ranged from **81.60% to 98.85% of the gap between the recipient’s and donor’s starting GATA6**, with a median of **96.18%**. The cells had to start close to the donor level. In absolute terms, their first successful starting concentrations occupied a narrow range, **0.72403 to 0.72515** in model units. [Individual brackets and concentrations](../archive/study-reviews/2026-11-26-lower-ligand-gata6-fraction/pair_thresholds.csv)

![First successful GATA6 percentage for each recipient and donor history](figures/lower_ligand_gata6_fraction.png)

Each entry gives the first successful percentage on the fine formation inputs. For every entry, setting GATA6 **0.01 percentage point lower** led to settled NANOG dominance. For example, recipient 1022 with donor 1025 recovered NANOG at 81.59% and stayed double-positive at 81.60%. With donor 1041, the same recipient recovered NANOG at 98.84% and stayed double-positive at 98.85%. Each donor supplies its own starting NANOG and receptor as well as the GATA6 value defining 100%. [All sampled transitions](../archive/study-reviews/2026-11-26-lower-ligand-gata6-fraction/sampled_transitions.csv)

| Starting GATA6 as a fraction of the gap | Stayed double-positive | Recovered NANOG dominance |
|---:|---:|---:|
| 80% | 0 | 56 |
| 90% | 8 | 48 |
| 95% | 26 | 30 |
| 98% | 50 | 6 |
| 99% | 56 | 0 |

### What varied and how persistence was scored

At 0% each target starts with its recipient GATA6. At 100% it starts with its donor GATA6. Intermediate percentages interpolate linearly in concentration. Each run starts with the donor’s NANOG and receptor and the recipient’s active ERK. All four intracellular concentrations then evolve under the original kinetics, with ligand held at 0.05790566688642863 model units. Persistence requires double positivity at all 1,112 hourly readings from hour 0 through 1,111 and a settled endpoint. Every sampled fraction below its pair’s transition settled NANOG-dominant. Each pair showed a single transition on the sampled grid. The thresholds describe sensitivity to the **starting state** under continued ligand exposure in eight recipients paired with 14 donors. [Protocol and numerical resolution](lower_ligand_gata6_fraction_protocol.md) · [Previous selection of these pairs](lower_ligand_triple_swap_assessment.md)

### Which thresholds reproduced?

Two solvers with independently expressed rates agreed on all 11,200 fine-input classifications. Using the coarser formation timestep reproduced 48 of 56 brackets exactly, moved one by 0.01 percentage point, and lowered seven by 15.77–19.77 percentage points. Those seven were exactly the pairs that no longer met the original selection criterion on coarser inputs. Among the 49 that retained it, the largest shift was 0.01 percentage point. Across all 56, the coarse minimum was 65.85%, while the median and maximum remained 96.18% and 98.85%. The individual brackets resolve the numerical search on a given starting state more finely than the starting states themselves reproduce across timesteps. [Solver and timestep comparisons](../archive/study-reviews/2026-11-26-lower-ligand-gata6-fraction/assessment.json) · [Raw simulation manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/lower-ligand-gata6-fraction-v1/run.json)
