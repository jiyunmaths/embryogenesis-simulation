# Which donor component changes NANOG recovery in recipient 1022?

**Swapping the starting receptor concentration flipped the final marker state in both directions.** With donor 1041’s lower receptor level (2.319673 model units), recipient 1022 recovered NANOG dominance with either starting NANOG value. With donor 1025’s higher receptor level (2.321804), the cell stayed double-positive at every hourly reading through hour 1111. Changing starting NANOG alone preserved each endpoint, but shifted recovery time by 43 simulated hours when the cell received donor 1041’s receptor.

| Starting NANOG donor (level) | Starting receptor donor (level) | Marker outcome | First hour of lasting NANOG dominance |
|---|---|---|---:|
| 1025 (1.613309) | 1025 (2.321804) | Stayed double-positive | — |
| 1025 (1.613309) | 1041 (2.319673) | Recovered NANOG dominance | 221 |
| 1041 (1.614107) | 1025 (2.321804) | Stayed double-positive | — |
| 1041 (1.614107) | 1041 (2.319673) | Recovered NANOG dominance | 178 |

Every combination started from GATA6 0.724500 and the same active ERK from recipient 1022, cell 3 (0.187169 on fine formation inputs). The extracellular ligand remained at 0.05790566688642863. Only the initial NANOG and receptor assignments varied. All four intracellular variables evolved under the original kinetics thereafter. Lasting NANOG dominance begins at the first hourly reading followed exclusively by NANOG-dominant readings through hour 1111. Each endpoint also passed the established final 25-reading and normalized terminal drift criteria. This comparison isolates the receptor’s effect for one recipient, two donor concentrations and this ligand level. [Registered inputs and scoring rule](../archive/study-launches/2026-11-26-recipient-1022-donor-swaps/registration.json)

Both original donor combinations reproduced every hourly marker label from the preceding common-GATA6 experiment. DOP853, RK45 and the repeat using coarser formation inputs agreed on all 1112 hourly labels in each of the four combinations, including the recovery times of 178 and 221 hours. [Outcomes by solver and formation timestep](../archive/study-reviews/2026-11-26-recipient-1022-donor-swaps/outcomes.json) · [Hourly simulation data manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/recipient-1022-donor-swaps-v1/run.json) · [Earlier 56-pair comparison](lower_ligand_gata6_absolute_assessment.md)
