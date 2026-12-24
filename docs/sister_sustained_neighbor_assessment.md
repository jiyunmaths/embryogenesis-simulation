# Does spending longer near NANOG-high cells predict later GATA6 gain?

The more exposed sister had a larger GATA6 change over the following four hours in **22 of 49 pairs (44.9%)** with unequal exposure. In 19 of those 22, her GATA6 increased. In the remaining three, both sisters’ readings fell and hers fell less. The other 28 pairs had equal estimated exposure. Thirteen of these pairs were near a high neighbor at every reading, and seven at none. All 77 pairs from three untreated embryos contributed to the adjusted estimate.

## What counted as exposure

We used the first joint hourly sample after division as hour zero. At each of five hourly readings through hour four, we located each sister’s three nearest other nuclei in 3D, excluding both sisters. A sister was exposed at that reading if at least one of these neighbors ranked in the top quarter for NANOG among the other nuclei in the same frame. We averaged the exposure flags at the two ends of each one-hour interval and summed the four intervals. This estimates time near any high neighbor from the movies’ hourly readings. A cell could move or change its NANOG ranking between images. All 385 family-by-hour observations had complete position and NANOG coverage among the 31–63 other tracked nuclei. [Protocol](sister_sustained_neighbor_protocol.md) · [Public dual-reporter movies](https://doi.org/10.1016/j.cub.2025.07.031)

For the response we subtracted each daughter’s hour-four GATA6 from her hour-eight GATA6. We compared those changes within each pair, adjusting for the sisters’ differences in NANOG and GATA6 at hour four. Each embryo received equal weight in the combined regression. The unit of change is one interquartile range (IQR) of nuclear GATA6 in that embryo’s entry frame.

| Embryo | All pairs | Unequal exposure | More exposed sister had larger GATA6 change | Adjusted GATA6 difference per extra exposure hour (IQR) |
|---|---:|---:|---:|---:|
| NG-2 | 28 | 17 | 6/17 | −0.043 |
| NG-5 | 23 | 17 | 9/17 | +0.178 |
| NG-7 | 26 | 15 | 7/15 | −0.221 |
| Combined | 77 | 49 | 22/49 | −0.010 |

## Would other neighbor labels predict as much?

We kept positions, daughter outcomes, and starting marker levels fixed and recalculated exposure in 4,999 draws per control. In the first control, we randomly assigned high status to the same number of neighboring nuclei at each reading, using a consistent random priority along each undivided track. **57.3%** of draws produced a slope at least as positive as the observed one. In the second, we exchanged whole NANOG trajectories between tracks observed at the same times within an embryo. This retained the observed changes in neighbor NANOG over time. Of 279 tracks, 273 had a compatible exchange partner. **55.2%** of those draws produced a slope at least as positive. The central 95% of each shuffle distribution ran from roughly −0.13 to +0.12 IQR per hour. These distributions describe relabeling within these three movies.

Adjusting for markers at hour zero gave +0.012 IQR per extra hour. Adjusting at both hours zero and four gave −0.015. Omitting the hour-four neighborhood reading gave −0.010. Using the closest one or five other nuclei gave −0.046 and +0.066, respectively. Defining exposure as time spent closer than the other sister to a high nucleus gave +0.035. The small positive association in the earlier single-frame test did not extend to a consistent positive relation between exposure duration and subsequent change. [Single-frame result](sister_nanog_neighbor_assessment.md) · [All estimates and sensitivity checks](../archive/study-reviews/2026-11-23-sister-sustained-neighbor/summary.json)

This assay addresses whether a geometric NANOG-reporter measurement predicts **further GATA6 change during hours four to eight**. Local FGF4 exposure, ERK activity and events between hourly readings remain unmeasured. Biological replication is three embryos. An independent reconstruction checked all 385 neighborhoods, primary and per-embryo coefficients, both full-distribution tail counts and 25 regenerated assignments per control. [Paired observations](../archive/study-reviews/2026-11-23-sister-sustained-neighbor/families.json) · [Independent audit](../archive/study-reviews/2026-11-23-sister-sustained-neighbor/audit.json)

To reproduce from the repository root with the public movie exports mounted, run

```sh
python -m benchmarks.stage_response.sister_sustained_neighbor
python -m benchmarks.stage_response.sister_sustained_neighbor_audit
```
