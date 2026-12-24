# Formation from initially double-positive cells in untreated movies and a fixed circuit

Starting near the 32-cell stage, **2 of 31 movie cells sustained a NANOG-only profile and 0 of 31 sustained a GATA6-only profile** under the registered 12-hour rule. Two movie cells did show GATA6-only for three consecutive hourly observations and subsequently left it. The same rule detected both outcomes in the fixed circuit. Only three embryos contributed to the primary comparison. These data distinguish transient marker expression from persistence over the observed window. They leave the rate of irreversible lineage commitment open. [Protocol](double_positive_formation_protocol.md) · [Individual records](../archive/study-reviews/2026-11-23-double-positive-formation/founders.json) · [Movie source](https://doi.org/10.1016/j.cub.2025.07.031)

## What counted as a transition?

At entry, both markers had to reach their own median across jointly measured cells in the same embryo or simulation. To score as single-positive, one marker had to stay at or above its starting median and the other at or below its starting 25th percentile. We froze these thresholds, sampled once per hour and required the same single-positive profile at the final three or more readings of that cell. Observation stopped at 12 hours or earlier if the cell divided or its track became unreadable. “Only” describes relative marker levels. The movies lack a calibrated fluorescence threshold for protein absence. A cell labeled unresolved could remain double-positive, fluctuate or have too little follow-up. [Scoring implementation](../benchmarks/stage_response/double_positive_formation.py)

| Cohort | Starting cells | NANOG-only | GATA6-only | Unresolved | First reading of sustained NANOG-only run | First reading of sustained GATA6-only run |
|---|---:|---:|---:|---:|---|---|
| NG-2 | 10 | 1 | 0 | 9 | 9 h | — |
| NG-5 | 11 | 1 | 0 | 10 | 6 h | — |
| NG-7 | 10 | 0 | 0 | 10 | — | — |
| Movie cells pooled | 31 | 2 (6.5%) | 0 | 29 (93.5%) | 6 and 9 h | No sustained event |
| Circuit cells pooled | 42 | 6 (14.3%) | 8 (19.0%) | 28 (66.7%) | Median 8.5 h, range 3–10 | Median 9.5 h, range 5–10 |

The two experimental onset intervals were (5, 6] and (8, 9] hours after entry. The third reading confirmed them at 8 and 11 hours. The first cell divided after its hour-8 reading. The second cell still qualified at hour 12 and subsequently lost the profile in the 16-hour analysis. The circuit medians describe the cells that reached the scoring threshold under an assumed 2.3-hour NANOG half-life. The source measurement was in mouse embryonic stem cells. Both circuit times and experimental times have one-hour sampling resolution. [Individual records](../archive/study-reviews/2026-11-23-double-positive-formation/founders.json) · [Clock assumption](progenitor_circuit_erk_order_protocol.md) · [Half-life measurement](https://doi.org/10.1371/journal.pone.0059928)

![Hourly profiles of all 31 movie cells and all 42 circuit cells. White dots mark the first reading of a terminal sustained run.](../archive/study-reviews/2026-11-23-double-positive-formation/formation.png)

## How much does division change the comparison?

Fifteen movie cells remained observable through hour 12. Sixteen divided earlier, including all ten NG-7 founders. Of the 29 unresolved movie cells, 15 divided and 14 completed 12 hours. NG-4 had a flagged entry frame and contributed no primary cells. The circuit had 24 independent preparations, of which 22 contained an eligible starting cell. It preserved the same 16 cells throughout. Cells within an embryo or simulated preparation share their environment. The following rates first average within each eligible unit, then weight units equally. [Per-unit scores and entry counts](../archive/study-reviews/2026-11-23-double-positive-formation/result.json)

| Equal-unit observed fractions | NANOG-only | GATA6-only |
|---|---:|---:|
| Movies, actual same-cell observation times | 6.4% | 0.0% |
| Fixed circuit, full 12 hours | 8.0% | 14.4% |
| Fixed circuit, observed movie follow-up times | 4.7% | 8.4% |

For the last row we truncated each simulated founder to each observed movie founder’s duration and reapplied the entire scoring rule. Short observation accounts for part of the circuit’s excess GATA6-only frequency. A difference remains under the matched schedules. With three embryos, and no biological calibration equating the initial circuit state with this embryonic stage, its magnitude is uncertain. Following both daughters to 12 hours and splitting each founder’s weight equally gave 3.3% NANOG-only, 0% GATA6-only, 90.6% other or unresolved, and 6.1% with insufficient time since division for three readings, averaged by embryo. Daughters started their own persistence clock. [Matched schedules](../archive/study-reviews/2026-11-23-double-positive-formation/opportunity_pairs.json) · [Lineage outcomes](../archive/study-reviews/2026-11-23-double-positive-formation/result.json)

## Which conclusions survive the controls?

- **Cell population.** The movie landmark uses total tracked cell count. There was no verified ICM label at entry. Ten founders had a fully traced subtree ending exclusively in cells the authors annotated as ICM. None of those ten sustained either single-positive state. The two observed NANOG-only transitions therefore provide no direct evidence of epiblast commitment in a verified starting ICM cell. [Source annotations](https://github.com/ddenberg/Cell-Fate-Specification/blob/4ffe2f269d264643dd4a3818dbb731c3343e6546/data/load_dataset.m)
- **Persistence and threshold.** In the primary movies, eight cells entered NANOG-only at least once, three held it for at least three readings, and two retained it through their last reading. The corresponding GATA6-only counts were three, two and zero. At the 15th and 35th percentile low cutoffs, 1–2 of 31 movie cells sustained NANOG-only and none sustained GATA6-only. Circuit counts ranged from 5–7 NANOG-only and 3–9 GATA6-only among the same 42 founders. [Independent recount](../archive/study-reviews/2026-11-23-double-positive-formation/audit.json)
- **Window and stage.** Extending the primary window to 16 hours left one of the two NANOG-only movie calls and zero GATA6-only. At the separate 24-cell landmark the counts were one NANOG-only and zero GATA6-only among 29 founders in four embryos. Starting the circuit at model age 50 instead of 10 gave zero NANOG-only and one GATA6-only among 17 eligible founders. This changes both the starting population and its subsequent trajectory. [Sensitivity scores](../archive/study-reviews/2026-11-23-double-positive-formation/result.json)
- **Clock and numerical checks.** Substituting a 0.5-hour half-life gave 8 NANOG-only and 17 GATA6-only circuit outcomes. A 6-hour half-life gave zero and four, respectively, from the same 42 founders. At the primary clock both integration timesteps agreed for every founder’s endpoint and onset. Replays matched the saved full state and ligand exactly at the ends of all 144 checked one-model-time-unit intervals per timestep. The independent recount verified 153 movie and 311 circuit records across the declared comparisons. [Audit](../archive/study-reviews/2026-11-23-double-positive-formation/audit.json)

The fixed circuit can generate both sustained marker profiles from observed coexpression. The movies give an onset time for two NANOG-only events and document transient GATA6-only excursions. To distinguish a true difference in formation from the limitations of this readout, the next experimental comparison needs a stage-matched ICM cohort, an independently calibrated marker background and enough continuous lineage follow-up to score both endpoints. [Movie study](https://doi.org/10.1016/j.cub.2025.07.031)

## Reproduction

The replay reads pinned parent batches and saves hourly NANOG and GATA6 values on the data drive. The scorer writes the project review, and the audit independently rebuilds all same-cell tracks from the upstream raw-marker tables and hourly simulation values.

```sh
python -m benchmarks.stage_response.double_positive_formation_replay
python -m benchmarks.stage_response.double_positive_formation
python -m benchmarks.stage_response.double_positive_formation_audit
python -m benchmarks.stage_response.double_positive_formation_figure
python -m pytest -q tests/test_double_positive_formation.py tests/test_raw_division.py tests/test_progenitor_circuit_erk_order.py
```
