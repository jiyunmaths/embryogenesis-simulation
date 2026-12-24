# Does the sister nearer a NANOG-high neighbor gain more GATA6?

In three untreated mouse embryos, the sister who started nearer a NANOG-high nucleus had a larger eight-hour change in GATA6 in 42 of 77 pairs (54.5%). In 27 of those pairs her GATA6 rose. In the other 15 both sisters’ GATA6 fell and hers fell less. The association persisted after accounting for starting markers, but random sets of neighbors frequently gave a difference as large.

## What the movies measure

We followed both daughters of the same mother for eight hours. Mothers entered the cohort at the 32-cell landmark. We measured proximity at the first joint hourly sample after division, within 45 minutes of the first tracked daughter frame. Each pair had 31–60 other nuclei with readable NANOG and three-dimensional positions. We excluded both sisters, ranked the remaining nuclei by NANOG on that frame, and measured each sister’s distance to the nearest nucleus in the top quarter. In 24 pairs both sisters had the same nearest NANOG-high neighbor. All 77 pairs had distinct distances. NANOG-high here describes relative reporter intensity within a frame. The movies supply neither a calibrated ligand concentration at each sister nor a contemporaneous ERK measurement. [Public dual-reporter study](https://doi.org/10.1016/j.cub.2025.07.031) · [Prespecified analysis](sister_nanog_neighbor_protocol.md)

## How much did proximity explain?

We calculated the GATA6 change from each daughter’s own starting value, then compared sisters while adjusting for their initial differences in both NANOG and GATA6. We scaled changes by the interquartile range (IQR) of GATA6 across nuclei in each embryo’s entry frame, and gave each embryo equal weight in the combined fit.

| Movie | Pairs in which the nearer sister had a larger change | Adjusted nearer-minus-farther change (GATA6 IQRs) |
|---|---:|---:|
| NG-2 | 17/28 | +0.161 |
| NG-5 | 9/23 | −0.038 |
| NG-7 | 16/26 | +0.476 |
| Combined | 42/77 | +0.252 |

The unadjusted embryo-weighted difference was +0.232 IQRs. Omitting NG-7 reduced the adjusted difference to +0.052. Averaging GATA6 over hours six through eight gave +0.250. Additional adjustment for optical depth and distance to the nearest nucleus of any NANOG level gave +0.183. Expanding the high group to the top third gave +0.119, while restricting it to the top tenth gave +0.418. [Full sensitivity results](../archive/study-reviews/2026-11-23-sister-nanog-neighbor/summary.json)

To test whether the neighbors’ NANOG status added information, we held the sisters, their markers and all positions fixed. We assigned high status to the same number of randomly chosen neighbors, sharing random priorities across frames for each cell track. The 4,999 shuffled estimates averaged +0.205 IQRs, and 1,903 were at least as large as the observed +0.252 (one-sided randomization probability 0.381). The middle 95% of shuffled estimates ranged from −0.101 to +0.500. That range describes relabeling within these movies. The three embryos are the biological replicates.

![The adjusted change in each movie and the distribution produced by assigning high status to random neighbors](../archive/study-reviews/2026-11-23-sister-nanog-neighbor/sister_neighbor_comparison.png)

The movies give little evidence that a near neighbor’s high NANOG specifically predicts the sister’s later GATA6 increase. This leaves open whether local ligand exposure matters over the intervening eight hours. An independent reconstruction from the native tracking tables reproduced the primary estimate, all three movie estimates and all 4,999 shuffled estimates. [Per-family observations](../archive/study-reviews/2026-11-23-sister-nanog-neighbor/paired_observations.json) · [Reconstruction audit](../archive/study-reviews/2026-11-23-sister-nanog-neighbor/audit.json)

From the repository root, with the pinned public movie exports mounted, run

```sh
python -m benchmarks.stage_response.sister_nanog_neighbor
python -m benchmarks.stage_response.sister_nanog_neighbor_audit
python -m benchmarks.stage_response.sister_nanog_neighbor_figure
```
