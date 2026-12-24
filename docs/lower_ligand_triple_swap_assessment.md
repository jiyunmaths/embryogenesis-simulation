# Does donor ERK also have to be transferred in the 56 residual pairings?

**Transferring donor GATA6, NANOG and receptor together kept all 56 pairings double-positive while preserving each recipient’s own starting ERK activity.** Adding donor ERK changed the marker outcome in 0/56. ERK evolved normally from its assigned initial value throughout each run. This result establishes sufficiency of the three transferred concentrations under the tested circuit and ligand level.

We selected the same 56 fine-input pairs that recovered NANOG under both previous double transfers. They involve eight distinct recipient cells and 14 distinct donors from 22 preparations. For every comparison we restarted from the original double-positive checkpoint after temporary 3% higher GATA6 production, restored the original kinetics, and held ligand fixed at 0.05790566688642863 model units. The triple and full transfers differed only in their initial ERK concentration. Donor ERK exceeded recipient ERK by 0.000925–0.001750 model units across these pairs. [Protocol](lower_ligand_triple_swap_protocol.md) · [Frozen pair IDs, arms and forecasts](../archive/study-launches/2026-11-26-lower-ligand-triple-swap/registration.json)

| Donor concentrations at restoration | Recovered NANOG | Stayed double-positive |
|---|---:|---:|
| GATA6 + NANOG | 56/56 | 0/56 |
| GATA6 + receptor | 56/56 | 0/56 |
| GATA6 + NANOG + receptor | 0/56 | 56/56 |
| GATA6 + NANOG + receptor + active ERK | 0/56 | 56/56 |

“Stayed double-positive” requires both markers to meet their band thresholds at every hourly reading from hour 0 to hour 1111, together with a settled endpoint under the original four-variable drift criterion. All 56 triple transfers met this rule. The double-transfer controls first left the double-positive band at hours 101–127 with donor GATA6 and NANOG, and at hours 113–159 with donor GATA6 and receptor. The four-component transfer reproduces the full donor state at its original ligand, providing a positive control. The new finding comes from retaining recipient ERK in the triple transfer. The frozen classifier forecast NANOG for all 56 triple transfers, missing all 56 persistent double-positive outcomes. [Matched cell-level outcomes and exit times](../archive/study-reviews/2026-11-26-lower-ligand-triple-swap/pairs.csv)

![Hourly double-positive counts under the two double transfers and the matching triple and full transfers.](figures/lower_ligand_triple_swap.png)

## Numerical checks and interpretation

The fine-input DOP853 and independently expressed RK45 calculations agreed on every hourly marker band in all four arms. The two double transfers reproduced their archived trajectories’ marker bands, and the full-state controls reproduced the archived donor bands. Maximum normalized control endpoint differences were below 1.6 × 10⁻¹⁵ across the three panels.

On coarser formation inputs we retained the original 56 pair IDs. All 56 stayed double-positive with the triple transfer and all 56 did so with the full transfer. On those inputs, 49/56 pairs still recovered NANOG in both double-transfer controls. The triple transfer therefore also kept all 49 of the coarse-eligible subset double-positive. These are repeated interventions in selected simulated preparations. The comparison tests the need to *replace the initial ERK value* at this ligand; ERK signaling remains active in both trajectories. [Numerical assessment](../archive/study-reviews/2026-11-26-lower-ligand-triple-swap/assessment.json) · [Raw simulation manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/lower-ligand-triple-swap-v1/run.json)
