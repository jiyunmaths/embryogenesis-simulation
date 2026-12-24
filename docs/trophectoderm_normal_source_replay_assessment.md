# Normal-dose FGF4 source placement in radial histories 1311 and 1313

All six runs completed cleanly through t = 34.5 at dt = 0.125. The source-preserving replay reproduced all native NANOG/GATA6 labels and ICM membership at all five scoring times in both histories. The fresh native runs also reproduced these readouts from the archived all-cell controls. The two replays shared the same instantaneous total prescribed emission. The largest step-integrated discrepancy against the native reaction ledger was 2.10 × 10⁻⁸ model amount units. The run log contained a zero-volume pressure warning, and every trajectory passed the registered solver, envelope, ligand, water and surface checks.

## Marker profiles

| History | ICM NANOG-high:GATA6-high at 64 cells, original → ICM-biased | Cells changing labels among the same ICM members | Whole-tissue cells changing labels | ICM NANOG-high:GATA6-high at t = 34.5, original → ICM-biased |
| --- | --- | --- | ---: | --- |
| 1311 | 10:12 → 6:15 | 4 of 21, all NANOG-high → GATA6-high | 10 | 6:5 → 3:9 |
| 1313 | 9:14 → 10:14 | 12 of 23, six in each direction | 28 | 7:7 → 4:8 |

The ICM lost one member at 64 cells in 1311 and gained one in 1313. The shared-address results establish marker reassignment within the same ICM population, including the balanced swaps that an aggregate count misses in 1313. At the endpoint, two of eight shared ICM members in 1311 still differ, both toward GATA6-high. Five of ten in 1313 still differ, four toward GATA6-high and one toward NANOG-high. All whole-tissue label differences present at 64 cells are still present at t = 34.5.

From the 32- to 64-cell stage, the mean sensed FGF4 among the same donor-defined ICM cells was 1.63% higher in 1311 and 1.67% higher in 1313, averaging over the saved times with an ICM present. Whole-tissue counts first diverged at t = 9.375 and t = 9.125, respectively. The exact replay reproduces the individual labels of Claude's ICM-biased branch in 1311. In 1313 their whole-tissue counts agree at 64 cells, while eight cell addresses receive different labels.

## Cavity placement

| History | End centroid displacement (% of embryo radius) | Original → ICM-biased distance from center (% of embryo radius) | End water (pL) |
| --- | ---: | --- | --- |
| 1311 | 12.10 | 8.27 → 8.14 | 448.067 → 448.238 |
| 1313 | 7.90 | 8.56 → 7.82 | 448.199 → 448.169 |

The centroid positions come from the shared simulation coordinates. Sham shifts at the endpoint were 0.00033% and 0.110% of embryo radius. The direction of the cavity displacement from the embryo center changed much more than its magnitude, and each run ended with one cavity. The first opening times differed by less than 0.005 model units. The source layout therefore affected cavity placement in these histories. The experiment measured the combined feedback through chemistry and mechanics at a single timestep and does not isolate which mechanical term carries the effect.

[Protocol](trophectoderm_normal_source_replay_protocol.md) · [Runner](../benchmarks/trophectoderm_normal_source_replay.py) · [Earlier source-location assessment](fgf4_source_location_assessment.md)
