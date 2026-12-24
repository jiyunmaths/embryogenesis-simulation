# Which second transfer helps higher GATA6 block NANOG recovery?

**Both donor NANOG and donor receptor increased the number of cells that stayed double-positive.** With GATA6 alone, eight of the nine recovering cells stayed double-positive with at least one donor. Both combined transfers reached all nine. The larger difference was in how many donors could block recovery in the same recipient. GATA6 plus NANOG kept cells double-positive in 77 of 171 matched pairings. GATA6 plus receptor did so in 115, up from 20 with GATA6 alone.

The nine recipients originally recovered NANOG after the temporary 3% increase in GATA6 production. The 19 donors originally stayed double-positive despite a forecast of NANOG recovery. Each cell came from a different simulated preparation. We copied the indicated concentrations from the same donor, restored the original circuit, held ligand at 0.05790566688642863 model units and followed the recipient quietly for 1111 simulated hours. All cells counted as double-positive stayed in that band at every hourly reading and met the final 25-reading and low-drift criteria. Every other assignment settled NANOG-dominant. [Protocol](lower_ligand_double_swap_protocol.md) · [Frozen assignments](../archive/study-launches/2026-11-26-lower-ligand-double-swap/registration.json)

| Donor concentrations copied into the recovering cell | Persistent double-positive pairs | Recipients blocked by any donor | Recipients blocked by all 19 donors | Additional pairs blocked relative to GATA6 alone |
|---|---:|---:|---:|---:|
| GATA6 | 20/171 | 8/9 | 0/9 | — |
| GATA6 and NANOG | 77/171 | 9/9 | 0/9 | 57 |
| GATA6 and receptor | 115/171 | 9/9 | 1/9 | 95 |

Both combined transfers preserved all 20 original blocks. Among the 151 pairs that recovered with GATA6 alone, 57 stayed double-positive with either addition, another 38 did so only with donor receptor, and 56 recovered with both combinations. In the archived controls on these same recipients, transferring NANOG alone or receptor alone blocked recovery in 0/171 pairings. The 171 pairings are repeated interventions on the same nine recipients and 19 donors. [All matched comparisons](../archive/study-reviews/2026-11-26-lower-ligand-double-swap/pairs.csv)

History 1022, cell 3, illustrates the change in the number of responsive cells. It recovered with all 19 GATA6-only donors, but five donors blocked recovery with either addition. In history 1014, cell 0, donor receptor expanded blocking from 13 to all 19 donors, while donor NANOG left the count at 13. The receptor addition increased the blocking count for each of the nine recipients. The NANOG addition increased it for eight. [Counts for each recipient](../archive/study-reviews/2026-11-26-lower-ligand-double-swap/recipients.csv)

![The outcome of each matched donor and recipient across all three transfers.](figures/lower_ligand_double_swap.png)

## Why the recipient's starting state matters

In all 171 pairs, donor NANOG was lower and donor receptor abundance was higher than in the recovering recipient. The circuit provides a different immediate route for each change. Lowering starting NANOG relieved repression of GATA6 production and increased the initial net GATA6 rate in every pair. Increasing starting receptor abundance at constant ligand increased the initial ERK activation rate in every pair. The initial GATA6 rate was identical to GATA6 alone in that receptor arm. By the first hour, both combined transfers had higher GATA6 and lower NANOG than the matched GATA6-only trajectory in every pair.

Thus the original combination of higher NANOG and lower receptor abundance helped many recipients recover even after receiving donor GATA6. Changing either starting concentration made persistence of both markers more common. Changing receptor produced the larger effect over these measured donor ranges. The two transfers use the actual donor differences and have different magnitudes. Their endpoint counts do not give a per-unit sensitivity or establish a universal ranking. The frozen predictor called NANOG for every assignment in all three arms. [Early concentration and rate comparisons](../archive/study-reviews/2026-11-26-lower-ligand-double-swap/assessment.json)

## Numerical checks

The GATA6-only control reproduced every archived hourly marker band and endpoint class in each panel. The fine-input DOP853 and independently expressed RK45 solvers agreed on every hourly band in both combined arms. With the coarser formation inputs, the GATA6-only baseline was 32/171. Adding NANOG increased it to 82/171 and adding receptor to 122/171. Both reached all nine recipients with at least one donor, and both preserved all 32 coarse baseline blocks. Relative to the fine inputs, five combined NANOG outcomes and seven combined receptor outcomes changed. The conclusions concern these selected simulated states under this fixed ligand. [Numerical audit](../archive/study-reviews/2026-11-26-lower-ligand-double-swap/assessment.json) · [Raw output manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/lower-ligand-double-swap-v1/run.json)
