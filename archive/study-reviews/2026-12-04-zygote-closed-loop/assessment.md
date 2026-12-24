# Closed-loop development from a zygote

Both independent zygotes developed to 64 cells with live ligand, marker-dependent mechanics, and geometry-dependent diffusion and ligand capacity. Both produced N-high and G-high inner cells before pocket inflation. Both retained multiple fluid pockets at t=36 and fell short of the registered persistent-cavity criterion.

## Matched primary trajectories

| History | First inner N/G split | First inflated pocket | Final N-high / G-high inner cells | Both daughters retained mother's profile | Final wet compartments | Largest fluid share | Final outer axis ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1314 | 10.5 | 15.0 (56 cells) | 6 / 8 | 3/3 eligible mothers | 14 | 28.9% | 1.016 |
| 1315 | 10.5 | 13.5 (48 cells) | 6 / 7 | 3/3 eligible mothers | 5 | 58.6% | 1.069 |

The table shows the primary Radau clock. All 27 scored inner cells maintained their profiles over the final five time units and both founder lineages contained both profiles in each run. The inheritance denominator requires the mother to be resolved and internal before cleavage and both daughters to be internal at the endpoint. In the reported six families both daughters retained their mother's label from birth through t=36 under ongoing endogenous ligand. The statistic evaluates observed marker inheritance in this environment.

## What the interventions changed

- **Pump off.** All 128 matched endpoint descendant labels agreed with their full-feedback controls, despite eliminating inflation entirely. This supports the separation between marker formation and cavitation in this model with live feedback.
- **Marker-dependent mechanics off.** All 128 matched endpoint labels again agreed. Which descendants were internal changed. In history 1315 the number of wet compartments changed from five to 14, and both runs changed the location of their largest pocket. The direction of the effect on outer axis ratio differed across histories.
- **Dry-scaffold extracellular signaling.** Replacing live ligand exchange and capacity with the matched dry reference changed each history's cellwise ligand by about 0.13 model units RMS at the endpoint, around 3% of the native mean. The endpoint marker labels remained the same in all 128 comparisons. This intervention tests the extracellular geometry route. Daughter volume and chemical amounts still follow the live developmental state.
- **Cleavage cue.** Both no-cue histories still formed both profiles. Their no-cue endpoint labels agreed with the primary +0.01% cue runs. Reversing that weak cue in 1314 changed 16/64 descendant labels, including three among cells that were inner in both arms. Without the cue, first-cleavage volume shares were still about 49.91/50.09% in 1314 and 50.04/49.96% in 1315. Equal splitting of ligand production and uptake capacities turns these geometric differences into slightly unequal rates per volume.
- **Tenfold slit mobility in 1314.** This yielded the same trajectory within saved precision. The fully coupled 1314 run recorded no resolved shared aperture at the primary clock. The marker-to-mechanics cut in 1314 produced one temporary connected pair, which subsequently separated.

Primary added water reached about 0.85–0.86% of the original envelope volume. History 1315 passed 5% elongation relative to the dry envelope, but an inflated lens crossed the envelope in that trajectory. Across models, the outer shell can deform through the directional wet-contact stress law. The shape scale is therefore conditional on that assumed compliance. The reported axis ratios describe the outer hull and the fluid shares describe only the connected volume in the pocket representation.

## Whole-loop refinement

At half the coupling and hydraulic timesteps, with BDF replacing Radau, all 128 endpoint descendant labels matched and all six scored mothers again transmitted their labels to both daughters. Cell positions and internal membership changed slightly. Both histories still formed both profiles before any pocket filled, and both retained multiple wet compartments. First pocket filling moved earlier by 1.25 model units in 1314 and 2.0 in 1315. At t=36 the largest pocket held 44.7% in refined history 1314 and 51.1% in refined history 1315. The leading pocket's position shifted by 0.57 and 0.10 reference radii under refinement, respectively. No nominal history recorded a resolved slit connection at either clock.

History 1315's refined shell transiently reached a similar peak axis ratio of 1.069 at t=24.25, when a pocket reached the boundary. Its endpoint ratio fell to 1.018, compared with 1.069 on the primary clock. The association between inflation and shape is present in the model, but the stronger endpoint elongation and specific pocket arrangement are clock sensitive. Across all 16 trajectories, water and salt balances closed within 3.6×10⁻¹⁵ and ligand within 1.7×10⁻¹². Independent hull moment reconstruction agreed within 6.7×10⁻¹⁶. A separate quadrature on the archived 1311 slit reproduced the new slit conductance to 1.3×10⁻⁷ relative. Those numerical checks leave the material properties and aperture behavior conditional on the model laws.

[Model and feedback equations](method.md) · [Registered protocol](protocol.md) · [Trajectory plot](closed_loop.png) · [Per-arm results and checks](summary.json)
