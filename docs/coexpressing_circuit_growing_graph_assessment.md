# Coexpression and inheritance on the growing contact graph

At half FGF4 production, the t=8 gain increase met the joint coexpression and daughter-inheritance criteria in **all 20 histories** with the early split at t=6, and in the same 20 histories with the early split at t=12. The two clocks are matched conditions, not independent cohorts.

The [protocol](coexpressing_circuit_growing_graph_protocol.md) starts on the original 25-cell periodic tiling and rebuilds its face contacts at 25→50 and 50→100 cleavage. FGF4 continues to be produced and degraded under the same kinetics, and cells use their instantaneous contact-weighted reception. There is no imposed ligand reset or added diffusion. Equal daughter volumes and inherited amounts preserve each mother's concentrations at birth. Both the ERK fraction and the fixed cell sensitivity are inherited. The model has no ongoing mechanics or embryo time calibration.

| Early split | Gain schedule | First majority double-positive duration, median (range) | Histories that passed the 15-unit coexpression gate | Both persistent profiles at t=200 | Both profiles inherited through t=210 |
| --- | --- | ---: | ---: | ---: | ---: |
| t=6 | Stay at gain 1 | 10.5 (9.8–11.8) | 0/20 | 0/20 | GATA6 inheritance ineligible |
| t=6 | Switch at t=8 | 35.0 (28.3–43.1) | 20/20 | 20/20 | 20/20 |
| t=12 | Stay at gain 1 | 10.6 (9.7–12.0) | 0/20 | 0/20 | GATA6 inheritance ineligible |
| t=12 | Switch at t=8 | 33.4 (27.0–42.0) | 20/20 | 20/20 | 20/20 |

The same coexpression verdict holds using 15%, 20% and 25% of high reference concentrations as marker floors. In the gain-switch arms, **39–48 of the 50 daughters** born at t=6 and **27–36 of 50** born at t=12 individually stayed double-positive for at least 15 units after birth within the first majority episode. Both dominant profiles were already represented in all switch histories by t=100.

The second wave divided the same 50-cell state at t=200 after maternal eligibility was scored. A mother is eligible if she kept one dominant marker profile throughout t=195–200. Both daughters must then hold that profile at every sampled time from birth through the nominated end of follow-up. The history-level criterion requires at least two such families of each profile.

| Early split | Maternal profile | Eligible families | Both daughters retained through t=210 | Through t=220 | Matched uncut mothers retained through t=220 |
| --- | --- | ---: | ---: | ---: | ---: |
| t=6 | NANOG-dominant | 545 | 545 | 545 | 545 |
| t=6 | GATA6-dominant | 340 | 272 (80.0%) | 246 (72.4%) | 340 |
| t=12 | NANOG-dominant | 549 | 549 | 549 | 549 |
| t=12 | GATA6-dominant | 317 | 255 (80.4%) | 223 (70.3%) | 317 |

At t=220, one daughter retained the maternal GATA6 profile in 75 and 80 families, respectively, and neither did in 19 and 14. Every treated history still had at least two successful families of each profile at t=220. The late split changes contact reception even though daughter concentrations match at birth. The matched uncut trajectories support a division-associated loss of GATA6 retention in the tiled model. Family totals are descriptive and are nested within each history.

All 80 primary trajectories and all eight LSODA/Radau comparisons passed. The maximum state discrepancy was 2.86e-7, the maximum relative FGF4 budget error was 1.12e-7, and the largest conserved-amount discrepancy at division was 2.85e-14. The graph-preserving clone check agreed to 6.67e-16 in the circuit RHS. The assay concerns marker persistence over the observed window in a prescribed contact network.

Registered data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/coexpressing-circuit-growing-graph-v1/`.
