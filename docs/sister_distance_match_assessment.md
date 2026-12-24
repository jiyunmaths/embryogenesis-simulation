# Does proximity explain the sister-cell marker result?

**Sisters sustained opposing NANOG/GATA6 rankings in 11.9% of comparisons, versus 13.2% for daughters matched by birth time and nuclear separation.** The difference was **−1.35 percentage points** across three equally weighted embryos. It was negative in NG-2 and NG-7 and positive in NG-5. The direction also changed under tighter spatial matching. These movies show little consistent residual difference after matching. They provide limited evidence that nuclear separation itself explains the earlier sister–control gap. [Registered protocol](sister_distance_match_protocol.md) · [Scores and matched families](../archive/study-reviews/2026-11-23-sister-distance-match/result.json)

## What changed when distance was added?

| Comparison | Mothers | Focal daughters | Sisters | Controls | Sisters minus controls |
|---|---:|---:|---:|---:|---:|
| Original birth-time comparison | 77 | 154 | 8.94% | 14.27% | −5.33 pp |
| Birth time, restricted to the 60 mothers with a spatial match | 60 | 120 | 11.89% | 15.54% | −3.66 pp |
| Birth time, restricted to the same 94 daughters with a spatial match | 60 | 94 | 11.89% | 13.93% | −2.04 pp |
| Birth time and distance, same 94 daughters | 60 | 94 | 11.89% | 13.24% | −1.35 pp |

All seven sister pairs that met the original outcome remained among the 60 mothers with a match. Seventeen mothers had no spatial match for either daughter, and another 26 had a match for only one. Restricting the original comparison to the eligible mothers and daughters reduced the gap by **3.29 points**. Holding that group fixed and selecting controls by distance reduced it by a further **0.69 points**. The intermediate row with 120 daughters shows the effect of restricting mothers alone. Each birth-time-only comparison retains the original pool of unrelated partners for the focal daughters in that row. [Parent study](sister_marker_order_assessment.md) · [Per-daughter control counts and scores](../archive/study-reviews/2026-11-23-sister-distance-match/result.json)

| Embryo | Matched mothers | Sisters meeting rule | Birth-time-only controls, same focal daughters | Birth-time-and-distance controls | Spatially matched difference |
|---|---:|---:|---:|---:|---:|
| NG-2 | 20/28 | 4/20 (20.0%) | 28.9% | 27.5% | −7.5 pp |
| NG-5 | 18/23 | 2/18 (11.1%) | 5.6% | 4.6% | +6.5 pp |
| NG-7 | 22/26 | 1/22 (4.5%) | 7.3% | 7.7% | −3.1 pp |

The pooled raw counts were **7/60 real sister pairs** and **21/146 distinct control pairs**. The weighted estimates above let each mother contribute equally within its embryo, including mothers with few nearby age-matched candidates. A control pairing could qualify when viewed from either focal cell. The 146 distinct pairings contributed 184 directed matches and reuse daughters. Biological replication is three embryos.

![Opposing marker rankings by embryo and the change in the sister–control difference as families, daughters, and distances are matched.](../archive/study-reviews/2026-11-23-sister-distance-match/spatial_comparison.png)

## How we measured shared surroundings

For each focal daughter, we compared her with her sister and with daughters born within one hour in the same embryo that had a different earliest recorded ancestor. A spatial control had to be **0.80–1.25 times as far from that focal daughter as her sister was**. We measured both 3D nuclear separations in the same actual movie frame, the first scheduled reporter image shared by the two families. Matching uses coordinates before a five-reading run can complete. The marker score still uses the original nine readings aligned to each daughter’s first postdivision sample. Success requires the same member of the pair to rank higher in NANOG and lower in GATA6 on five consecutive hourly readings within eight hours. [Outcome definition](sister_marker_order_protocol.md) · [Movie methods](https://doi.org/10.1016/j.cub.2025.07.031)

The match materially improved spatial balance. On the same focal daughters the typical multiplicative discrepancy between control and sister distance fell from **1.90-fold to 1.13-fold**, calculated by exponentiating the weighted mean absolute log-ratio. The corresponding signed geometric mean control/sister distance ratio fell from **1.77 to 1.04**. All 1,386 scheduled nuclear positions were present. We used ratios in the exported XYZ coordinates. The reference tracking workflow describes isotropic preprocessing. The physical length calibration of the three specific exported movies remains unverified. [Candidate distances and frames](../archive/study-reviews/2026-11-23-sister-distance-match/candidate_geometry.json) · [Tracking workflow](https://github.com/abiswas-odu/lineage_track/blob/master/tree_generation/volume_track_nuclei_divisions.m)

## What survives alternative matching rules?

| Spatial rule | Matched mothers | Sister rate | Control rate | Difference |
|---|---:|---:|---:|---:|
| Tighter distance ratio, 1/1.10–1.10 | 40 | 11.1% | 10.0% | +1.16 pp |
| Wider distance ratio, 1/1.50–1.50 | 70 | 9.6% | 11.4% | −1.76 pp |
| Closest qualifying distance per focal daughter | 60 | 11.9% | 14.0% | −2.09 pp |
| Both sisters must have spatial controls | 34 | 20.6% | 16.0% | +4.60 pp |
| Exactly simultaneous first reporter images | 35 | 12.1% | 14.8% | −2.76 pp |
| Match separation over the first five shared hourly readings | 44 | 15.1% | 11.9% | +3.16 pp |
| Rank run must persist through hour eight | 60 | 10.2% | 9.0% | +1.21 pp |

The five-reading spatial check spans four elapsed hours and conditions on subsequent movement. Different matching rules admit different families; their estimates do not isolate effects of motion. Reweighting the exported z axis by 0.5, 2, or the acquisition-scale stress factor 2/0.208 gave primary gaps of −2.30, −3.82 and −3.03 points, respectively. Omitting one embryo at a time gave **−5.30 to +1.72 points**. These are sensitivity checks, not confidence intervals. [All registered comparisons](../archive/study-reviews/2026-11-23-sister-distance-match/result.json) · [Reference acquisition settings](https://doi.org/10.1242/dev.202817)

This test addresses whether proximity to a focal daughter accounts for the observed ranking difference. Neighbours at the same distance can have different contacts, compartment positions and exposure to FGF. Those features, and any shared inherited state, remain unresolved by the distance comparison.

## Verification

An independent recount rebuilt the 154 reporter paths from the upstream node tables, aligned XYZ by actual frame IDs, and used scalar Euclidean distances and an independently implemented marker score. It recovered all 1,680 candidate comparisons in both directions combined, the 184 selected uses and the same per-embryo rates. The largest numerical discrepancy in the distance checks was 1.43 × 10⁻¹⁴ or smaller. [Verification record](../archive/study-reviews/2026-11-23-sister-distance-match/audit.json)

```sh
python -m benchmarks.stage_response.sister_distance_match
python -m benchmarks.stage_response.sister_distance_match_audit
python -m benchmarks.stage_response.sister_distance_match_figure
python -m pytest -q tests/test_sister_distance_match.py tests/test_sister_marker_order.py tests/test_icm_daughter_formation.py tests/test_double_positive_formation.py tests/test_raw_division.py
```
