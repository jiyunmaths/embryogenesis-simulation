# Do sisters keep opposing NANOG and GATA6 rankings after division?

**Seven of 77 sister pairs (9.1%)** had the same daughter higher in NANOG and lower in GATA6 on five consecutive hourly readings during the first eight observed hours. Among birth-time-matched daughters of different recorded lineages, **112 of 840 distinct pairings (13.3%)** met the same rule. Weighting each mother equally within its embryo and then each embryo equally gave **8.9% for sisters and 14.3% for controls**, a difference of **−5.3 percentage points**. Two embryos showed fewer such runs in sisters and one showed slightly more. [Protocol fixed before scoring](sister_marker_order_protocol.md) · [Per-embryo scores](../archive/study-reviews/2026-11-23-sister-marker-order/summary.json)

| Embryo | Real sister pairs | Sisters meeting rule | Distinct control pairings meeting rule | Matched control rate | Sisters minus controls |
|---|---:|---:|---:|---:|---:|
| NG-2 | 28 | 4 (14.3%) | 63/236 | 26.2% | −12.0 pp |
| NG-5 | 23 | 2 (8.7%) | 18/248 | 7.0% | +1.7 pp |
| NG-7 | 26 | 1 (3.8%) | 31/356 | 9.6% | −5.8 pp |
| Equal-embryo mean | | **8.9%** | | **14.3%** | **−5.3 pp** |

![Left, opposing ranks in sisters and matched controls by embryo. Right, hourly orderings in every real pair that met the five-reading rule.](../archive/study-reviews/2026-11-23-sister-marker-order/sister_order.png)

## What we compared

There were 97 usable nuclei at the 32–33-cell landmark in three untreated movies. We observed 95 first divisions. Both daughters of 77 mothers had nine uninterrupted, paired NANOG and GATA6 readings from hour zero through hour eight. Hour zero was the first scheduled reading on or after birth, at most 45 minutes later. The entry frame in a fourth movie, NG-4, was quality-flagged. We admitted all starting marker profiles. Each of the 77 families had an eligible comparison family. [Individual tracks and native node IDs](../archive/study-reviews/2026-11-23-sister-marker-order/families.json) · [Published movie study](https://doi.org/10.1016/j.cub.2025.07.031)

For each pair, either daughter could lead. The same daughter had to have strictly higher NANOG and strictly lower GATA6 for five readings in a row, spanning four hours. A tie or an order reversal interrupted the run. For controls, two mothers had to divide within one hour of each other in the same embryo and have different earliest ancestors in the recorded trees. We compared all four possible cross-family daughter pairings at corresponding hours after their first reading. All four had equal weight for that pair of mothers. A mother's control rate was averaged over its eligible partners. This prevents mothers with many contemporaneous partners from dominating the comparison. Control pairings share cells, and the independent biological units here are the three embryos. [Pairwise hourly rankings](../archive/study-reviews/2026-11-23-sister-marker-order/pair_orderings.json)

## Does the result depend on the observation rule?

| Check | Matched families | Sisters, equal-embryo rate | Controls, equal-embryo rate | Difference |
|---|---:|---:|---:|---:|
| Any five consecutive readings through hour eight | 77 | 8.9% | 14.3% | −5.3 pp |
| Five consecutive readings ending at hour eight | 77 | 7.8% | 8.9% | −1.2 pp |
| Control pairs measured on exactly the same movie frames | 71 | 9.8% | 15.4% | −5.6 pp |
| Both channel differences exceed 10% of their entry interquartile ranges | 77 | 2.7% | 10.1% | −7.3 pp |
| Both differences exceed 25% of their entry interquartile ranges | 77 | 1.3% | 7.3% | −6.0 pp |

Six of the seven successful sister pairs still met the rule on hours four through eight. Many sister runs contained small fluorescence differences. Only two survived the 10% margin and one survived the 25% margin. Those margins describe sensitivity to the size of the measured difference. They do not estimate microscope noise. Removing one family at a time and rebuilding all its partners gave primary differences from −6.8 to −4.2 pp. Removing one embryo at a time gave −8.9 to −2.0 pp. These ranges describe sensitivity to omissions, not population confidence intervals. [Checks and influence of individual families](../archive/study-reviews/2026-11-23-sister-marker-order/summary.json)

None of the 18 sister pairs whose entire traced subtree ended in the annotated inner cell mass met the five-reading rule. Thirteen had a birth-time-matched control within that same retrospective subgroup. Their equal-embryo rates were 0% for sisters and 23.8% for controls (12 of 40 distinct control pairings). The group is small, and the annotation identifies the descendants' eventual location. Compartment at the starting frame remains unknown. [Entry and daughter qualification](icm_daughter_formation_assessment.md)

These movies give no consistent evidence that sisters preferentially adopt opposing marker rankings during the observed eight hours. The comparison measures relative nuclear fluorescence. Even a sustained ordering allows both sisters to express both proteins or to change in the same direction. Birth-time matching also leaves spatial position and local signaling as potential contributors to the difference between real and cross-family pairs.

## Reproduction

A second scorer reconstructed complete lineages backward from the upstream raw NANOG and GATA6 tables and enumerated all cell pairings directly. It recovered all 154 daughter paths, all 840 primary control ordering strings, and the same per-embryo counts and weighted control rates. [Independent audit](../archive/study-reviews/2026-11-23-sister-marker-order/audit.json)

```sh
python -m benchmarks.stage_response.sister_marker_order
python -m benchmarks.stage_response.sister_marker_order_audit
python -m benchmarks.stage_response.sister_marker_order_figure
python -m pytest -q tests/test_sister_marker_order.py tests/test_icm_daughter_formation.py tests/test_double_positive_formation.py tests/test_raw_division.py
```
