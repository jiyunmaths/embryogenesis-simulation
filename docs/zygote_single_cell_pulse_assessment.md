# An opposing pulse to one mother persists in both daughters

A pulse to one cue-selected mother was sufficient to redirect her family through the next division in this simulated tissue. All 31 other mothers continued sensing the ligand produced and transported in that particular run. Their own sampled marker profiles agreed with their untreated controls throughout.

| Mother's profile at t = 24 and pulse | Mothers switched at t = 27 | Families with both daughters still switched | Families with either daughter back in the original profile |
|---|---:|---:|---:|
| N-high, high perceived ligand | 32/32 | 32/32 G-high | 0/32 |
| G-high, low perceived ligand | 32/32 | 32/32 N-high | 0/32 |

Each row contains 16 targets under each sign of the first-cleavage cue. Each of the 32 maternal addresses was therefore tested in both directions in the same deterministic geometry. Both mechanical timesteps gave the table independently. The untreated sham preserved each mother's starting profile in both daughters in every family.

The three-unit pulse ended at t = 27. The first sampled entry into the opposite marker band across the targets was between t = 25.425 and 26.325. Each mother was still in that band immediately before dividing, between t = 28.90 and 32.00. Both daughters were in it at birth, at the first readings at least one and three time units later, and at t = 36. A separate read of the trajectories found the induced profile at all 9,516 available post-birth daughter readings per clock. The result demonstrates that challenging other cells was unnecessary for this finite persistence. Both daughters inherited maternal chemical amounts and continued exchanging ligand in the tissue. Distinguishing inherited intracellular memory from ongoing support by that ligand requires a separate comparison.

## Geometry replay and validation

We reused the completed 120³ mechanical trajectories because chemical state did not alter mechanical forces in this experiment. The chemical solver evolved endogenous ligand separately in each treatment on interpolated volumes and contact conductances recorded every 0.075 model time units. Every division used the actual time, both event geometries and the original conservative transfer. Thus the target's pulse could alter the ligand reaching untreated cells. Their largest absolute log ligand difference from sham was 0.081 even though their classifications agreed.

The eight sham and multicell-pulse controls reproduced every sampled and division-time marker label of the original GPU runs. The maximum absolute log concentration discrepancy at the sampled times was 0.004994. The primary ligand balance residual stayed below 4 × 10⁻¹⁴. Halving the chemistry step and doubling the ordinary geometry sampling interval preserved all scored labels. Between mechanical clocks the largest absolute log difference in a scored daughter's N, G or ligand was 0.00156.

[Registered protocol](zygote_single_cell_pulse_protocol.md) · [Solver and scoring](../benchmarks/stage_response/zygote_single_cell_pulse.py) · [Paired numerical checks](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-single-cell-pulse-v1/comparison.json) · [Fine family records](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-single-cell-pulse-v1/oblique_fine/primary.json) · [Refined family records](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-single-cell-pulse-v1/oblique_refined/primary.json)
