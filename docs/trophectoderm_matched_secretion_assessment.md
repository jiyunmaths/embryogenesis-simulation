# FGF4 source placement with matched secretion

All 15 runs finished cleanly in histories 1311–1315 on the radial late-cavity model at dt = 0.125 through t = 34.5. The two replay arms had the same time-varying total secretion and a different spatial allocation. The source-preserving replay reproduced all native NANOG/GATA6 labels and ICM membership at 64 cells and at the endpoint. Its maximum endpoint centroid displacement was 3.5 × 10⁻⁸ embryo radii. The largest absolute step-integrated secretion discrepancy against native was 2.15 × 10⁻⁸ model amount units, within the registered tolerance. One BDF runtime warning appeared. All trajectories reached the endpoint and passed the numerical checks.

## ICM markers and cavity placement

| History | Shared ICM cells at 64 cells | Endpoint ICM, source-preserving → distributed | Endpoint change in cavity center (% of embryo radius) |
| --- | ---: | ---: | ---: |
| 1311 | 19 | 14 → 14 | 0.024 |
| 1312 | 20 | 14 → 14 | 0.079 |
| 1313 | 22 | 15 → 15 | 0.316 |
| 1314 | 18 | 14 → 14 | 0.210 |
| 1315 | 18 | 13 → 14 | 0.630 |

Redistribution changed no NANOG/GATA6 label at either scored time, including 97 cells classified as ICM in both arms at 64 cells and 70 at the endpoint. Every scored ICM cell was NANOG-high in both arms. The extra endpoint ICM-class cell in 1315 (`000100`) moved from unresolved to ICM by its TE/ICM marker values while remaining geometrically outside and NANOG-high. These results concern marker categories and the tested secretion schedule, which produced no GATA6-high ICM cells.

The largest normalized cavity-center displacement at any shared sampled time was 0.922% of embryo radius, in 1315 at t = 30.125. End water differed by at most 0.00015 pL on roughly 448 pL. The model generated a detectable displacement above the replay difference, with nearly identical opening times and water. The experiment evaluates source location given a common temporally prescribed input and the imposed radial divisions.

## Corrected position and marker scoring

Across the five native trajectories the strict rule found 78 sustained position changes. Zero were followed by a direct TE↔ICM switch within three units. Three cells resolved from an unresolved class to the corresponding class, four already displayed the corresponding class, 59 had an observed absence of switching in the window, and 12 were censored. The regression tests cover a briefly present mother, an already-matching cell, a true switch, an unresolved-to-class transition, and matched source integration with different recipient NANOG levels. The follow-up runner applies the corrected scoring to its saved outputs while retaining the registered stage-one runner as an archived reference.

[Protocol](trophectoderm_matched_secretion_protocol.md) · [Runner](../benchmarks/trophectoderm_matched_secretion.py) · [Regression tests](../tests/test_trophectoderm_matched_secretion.py)
