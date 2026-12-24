# About 46% of untreated ligand sustains G-high in every challenged family

**45.6% was the smallest tested fraction that kept all 32 mothers and both daughters of each mother G-high through t = 36.** At 45.5%, all mothers stayed G-high until division, but four daughters in three families later left the band. The common cutoff lies above 45.5% and at or below 45.6% at the tested resolution.

| Fraction of the matched untreated signal after t = 27 | Families retaining G-high throughout |
|---:|---:|
| 40.0% | 0/32 |
| 43.0% | 7/32 |
| 44.0% | 16/32 |
| 45.0% | 16/32 |
| 45.5% | 29/32 |
| 45.6% | 32/32 |

The least demanding family (`minus_11111`) passed at 42.8% and failed at 42.7%. The three families that determined the common cutoff were `plus_00011`, `plus_00111` and `minus_10001`. At 45.5%, one daughter left G-high in each of the first two families and both daughters left it in the third. On the refined mechanical clock their first exits fell between t = 34.48 and 35.75. Scoring only the mother would have missed all three failures.

## What the fraction measures

Each mother initially had an N-high profile and switched to G-high during her individual t = 24–27 pulse. After withdrawal, the target sensed the specified fraction of the local ligand in her untreated counterpart at each integration stage. Each daughter then sensed that same fraction of her own matched untreated daughter's local ligand. Every neighbor continued sensing its endogenous ligand. The cutoff is specific to this pulse, the fixed marker bands, and the nine time units of follow-up in one simulated tissue.

## Numerical checks

The sweep bracketed each family separately on grids spaced by 10, 1 and 0.1 percentage points. The score checked the mother and each daughter at every completed chemistry step, including the states on both sides of division. Each candidate fraction used a separate coupled chemical continuation. The zero- and full-sensing arms reproduced the previous outcomes. The two fractions bordering the common cutoff were then run for all families on both mechanical clocks, with chemistry-step refinement and with the ordinary geometry knots thinned. All six variants reproduced the same three failing families at 45.5% and full retention at 45.6%.

One individual family's lowest passing fraction (`plus_01101`) was 42.9% on the fine mechanical clock and 43.0% on the refined clock. The other 31 family brackets agreed across all six variants. The same 32 addresses supply the biological comparison throughout.

[Protocol](zygote_partial_sham_ligand_protocol.md) · [Per-family brackets and common-dose confirmation](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-single-cell-partial-sham-v1/comparison.json) · [Mother and daughter readouts at the common cutoff](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-single-cell-partial-sham-v1/oblique_refined/primary/confirm.json) · [Experiment code](../benchmarks/stage_response/zygote_partial_sham_ligand.py)
