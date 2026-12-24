# Does the embryo–circuit disagreement survive repeated ERK readings?

**Yes, for a substantial subset of pairs.** In the first image, 130 pairs had lower ERK reporter signal in the cell that later stained GATA6-positive than in its NANOG-positive partner. In **57 pairs from 12 embryos**, this ordering appeared on every image at 0, 5, 10, 15 and 20 minutes. Across the 17 informative embryos, the fraction of initially reversed pairs that remained reversed on all five images averaged **40.3%** (95% embryo-bootstrap interval **25.2–55.8%**). All 130 pairs were readable at every time. [Protocol](progenitor_erk_reversal_persistence_protocol.md) · [Original imaging study](https://doi.org/10.1016/j.devcel.2020.09.030)

## What happened to the same pairs?

“Reversed” means the eventual GATA6-positive cell had the lower cytoplasmic-to-nuclear ERK reporter ratio. Each pair contains the same two tracked cells throughout. Their GATA6/NANOG labels come from staining after the movie.

| Minutes from first image | Reversed on that image, pairs | Embryo-weighted fraction | Reversed on every image so far, pairs | Embryo-weighted fraction |
|---:|---:|---:|---:|---:|
| 0 | 130/130 | 100% | 130/130 | 100% |
| 5 | 88/130 | 65.5% | 88/130 | 65.5% |
| 10 | 93/130 | 70.6% | 78/130 | 59.3% |
| 15 | 83/130 | 59.2% | 64/130 | 46.0% |
| 20 | 80/130 | 59.2% | 57/130 | 40.3% |

The 80 pairs reversed at minute 20 include **23 that had crossed to the circuit-predicted ordering and then returned**. The other 50 initially reversed pairs ended with higher ERK in the future GATA6-positive cell. Raw pair fractions and embryo-weighted fractions differ because embryos contribute different numbers of pairs. Cells can appear in multiple pairs. [Individual pair paths](../archive/study-reviews/2026-11-23-progenitor-erk-reversal-persistence/pairs.json) · [Counts by embryo](../archive/study-reviews/2026-11-23-progenitor-erk-reversal-persistence/embryos.json)

![Time course and paths of initially reversed ERK reporter pairs](../archive/study-reviews/2026-11-23-progenitor-erk-reversal-persistence/reversal_paths.png)

The left panel weights embryos equally. Its vertical bar is the 95% interval for the primary persistence estimate at minute 20. The right panel shows every initially reversed pair. Rows are sorted by their sequence of signs so that repeated paths are visible.

## How much of the original discrepancy remains?

Across **all 419** cross-class pairs, the embryo-weighted reversed fraction was **34.2%** in the first frame and **30.9%** in the minute-20 frame. At minute 20, 113 pairs were reversed, including 33 that had started in the circuit-predicted order. The 57 pairs reversed on every frame accounted for **16.9% of all pairs** with equal embryo weights (95% interval 8.8–26.7%). The five-frame subset quantifies the share of the original disagreement that persists under a stringent repeat-reading rule. No missing-value assumptions affect these estimates. [Full scores and completeness](../archive/study-reviews/2026-11-23-progenitor-erk-reversal-persistence/summary.json) · [Previous circuit test](progenitor_circuit_erk_order_assessment.md)

When we reassigned each cell’s entire follow-up trace to another possible recipient of the same endpoint class in the same embryo, mean persistence was **17.8%** (central 95% of shuffles 12.0–24.3%). All 4,999 shuffled values were below the observed 40.3% (one-sided corrected p = 0.0002). The exact mean expected under this shuffle was 17.75%. Thus knowing which individual cell supplied each trace added information beyond knowing the embryo and both marker classes.

The five images establish persistence at the sampled times. They leave room for transitions between frames. A sustained difference in signaling and a stable cell-specific difference in reporter response or image measurement could each preserve this ordering. **The next test is whether the persistent reversals track imaging depth.** Use within-embryo differences in the two cells’ z-positions and comparable cross-class pairs. Depth also reflects biological position, so an association would motivate a check of the underlying images before assigning it to measurement bias.

## Verification

A second extraction joined first-frame and fixation tracks directly from the published table and recovered all 419 pairs and their 2,095 pair-time reporter differences. It reproduced the embryo-weighted primary estimate and independently evaluated the shuffle expectation. The results archive includes input checksums, quality counts, and raw signed differences for each pair. [Independent recount](../archive/study-reviews/2026-11-23-progenitor-erk-reversal-persistence/audit.json) · [Pinned author data](https://github.com/therealkatlab/Simon2020/tree/351a636f60d5bb428cccb4e3f92814c2defc58c9/R_and_data)

```sh
python -m benchmarks.stage_response.progenitor_erk_reversal_persistence
python -m benchmarks.stage_response.progenitor_erk_reversal_persistence_audit
python -m benchmarks.stage_response.progenitor_erk_reversal_persistence_figure
```
