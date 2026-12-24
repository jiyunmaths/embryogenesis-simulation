# Fine-step FGF4 replay preserves the ICM label switches and reduces the cavity displacement

Both histories completed the normal-dose, matched-output comparison at dt = 0.0625 through t = 34.5. The accepted native and replay records pass the ligand, water, envelope, and surface checks. The source-preserving replays match their native controls on all NANOG/GATA6 labels and ICM membership at each of five saved stages. Maximum step-integrated secretion discrepancy in the accepted fine replays was 2.17 × 10⁻⁸ model amount units. The comparisons below were recounted from saved cell addresses and cavity centroids.

The initial 1313 sham is archived as a label-gate failure. At 64 cells it classified the outside TE-class cell `101010` as GATA6-high one saved sample before the native run. Both 1313 replays were then run with identical native chemistry before compaction, when the two layouts have equal source weights. After compaction they use the same prescribed total from the archived fine donor. The corrected sham passes. History 1311 used the original replay procedure. The coarse and fine experiments each use a donor generated at their own timestep.

## Cell profiles

| History | Whole-tissue labels changed at 64 cells, coarse / fine | Same changed address and label pair at 64 cells | Same switches among cells classified as ICM in all four replays at 64 cells | Same changed address and label pair at t = 34.5 |
| --- | --- | ---: | --- | ---: |
| 1311 | 10 / 8 | 8 | 4 of 21, all NANOG-high to GATA6-high | 8 |
| 1313 | 28 / 28 | 27 | 12 of 23, six in each direction | 28 |

The same 28 addresses differ in 1313 at 64 cells across both timesteps. For one address the original-layout coarse and fine labels themselves differ at that stage, so only 27 of the 28 ordered label pairs match. At t = 34.5 all 28 ordered pairs match. In 1311 the eight fine whole-tissue changes are a subset of the ten coarse changes at both stages.

In the fine runs at 64 cells, ICM NANOG-high:GATA6-high counts change from 10:12 to 6:16 in 1311 and stay 10:14 in 1313. The address-level comparison shows 12 marker switches in 1313 despite the unchanged counts. At the endpoint the fine counts change from 5:10 to 3:12 in 1311 and from 7:6 to 6:5 in 1313. This stage has more turnover in ICM membership across clocks. Among addresses classified as ICM by both layouts at both clocks, one shared switch remains in 1311 and two in 1313 at the endpoint.

## Cavity placement

| History | End displacement at dt = 0.125 (% of embryo radius) | End displacement at dt = 0.0625 (% of embryo radius) | Angle between displacement vectors | Fine sham displacement (% of embryo radius) |
| --- | ---: | ---: | ---: | ---: |
| 1311 | 12.10 | 3.57 | 111.4° | 0.078 |
| 1313 | 7.90 | 5.57 | 29.8° | 0.103 |

Displacement is the three-dimensional difference between the original and biased cavity centroids, normalized by embryo radius and expressed in the shared simulation coordinates. The fine displacement exceeds the corresponding fine sham in each history. Both magnitudes shrink, especially in 1311, where the vector also changes direction substantially. The fine original and biased cavities end at radial distances of 8.15% and 7.36% of embryo radius in 1311 and 7.59% and 7.98% in 1313. End water differs by 0.037 pL in 1311 and 0.007 pL in 1313, on approximately 448 pL. The native 1311 centroid itself shifts by 15.3% of embryo radius between timesteps at comparable volume, so cavity direction is sensitive to timestep even without changing source location.

[Refinement protocol](trophectoderm_normal_source_replay_refinement_protocol.md) · [1313 control correction](trophectoderm_normal_source_replay_prefix_protocol.md) · [Original replay](trophectoderm_normal_source_replay_assessment.md)
