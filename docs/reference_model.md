# Reference model for identity work (frozen 9 Dec 2026)

## What is frozen

- **Model.** `embryo/reference_model.py`: the coupled live model (moving cells, lens-law water, cavity as a pocket
  body with the shell envelope, cavity ligand compartment without decay) with the w15 graded commitment: memory
  on GATA6, strength 3, threshold 1, mean time 8, log-normal spread 1.5 between cells, sensing gain 1, no NANOG
  lock. Histories 1311–1315, step 0.125.
- **Scoring.** The benchmark reading of saiz-coupled-calibration-v1 (NANOG-high fraction of all cells at the
  window end, treated minus control, against the embryo-mean `p_epi`), with the stage map and windows of
  commitment-memory-v2. Runner and verifier of commitment-graded-v1 are pinned by that study's registration.
- **Results it stands on.** commitment-graded-v1 (CPU), reproduced cell by cell by control-split-v1 (GPU).
- **Guard.** `tests/test_reference_model.py` checks the settings and, with `LIVE_CAVITY_SLOW=1`, that a coarse run
  of history 1316 reproduces stored cell labels (`tests/fixtures/reference_model_1316.json`, made on the CPU).

Later studies change one thing against `reference_model.params()` and say so. They do not edit the settings.

## What it is not

The spread in commitment time is assigned per cell. The model shows that such a spread is sufficient for a
graded stage response; it does not show where the spread comes from.

## Comparison with the calibration litters, three readings

Post hoc desk analysis (`benchmarks/reference_comparison.py`, output in
`output/benchmarks/reference-model-v1/comparison.json`). No new runs; late litters not opened.

| Reading | Embryos | Model | Effect error (points) | Mean control error | Error of a perfect model (5–95%) |
|---|---|---|---|---|---|
| Benchmark | EPI / all ICM cells | NANOG-high / all 64 cells | 7.22 | 9.79 | 7.25 (3.2–12.1) |
| Decided cells only | EPI / (EPI + PrE) | NANOG-high / decided cells | 8.28 | 4.81 | 7.81 (3.4–13.1) |
| Inner cells only | EPI / all ICM cells | NANOG-high / inner cells (10–16 per run) | 5.91 | 6.23 | 7.25 (3.2–12.1) |

Under every reading the reference sits at the error a perfect model would score from embryo-to-embryo and
cell-counting noise. The conclusion does not depend on which reading is used.

**Decided cells and undecided cells, separately**

| Litter (cells at start) | Embryo control: decided share / undecided | Embryo treated: decided share / undecided | Model control / treated (no undecided cells) |
|---|---|---|---|
| 041114_R5 (37.5) | 0.466 / 0.28 | 0.994 / 0.02 | 0.494 / 0.981 |
| 072814_R3P (46) | 0.443 / 0.05 | 0.897 / 0.09 | 0.494 / 0.866 |
| 032514_R4 (82.5) | 0.416 / 0.04 | 0.689 / 0.18 | 0.494 / 0.653 |
| 051514_R3 (77.3) | 0.529 / 0.04 | 0.792 / 0.07 | 0.494 / 0.662 |

- Counting only decided cells halves the control error (9.8 to 4.8 points). Most of the earliest litter's
  control gap was one embryo with 20 of 26 cells still undecided.
- The model has no undecided cells at any window end. Embryos keep 2–28% (median about 5%), in treated as well
  as control embryos. This is the same shortfall as the too-synchronous fates, seen from the end.
- Inner cells give a slightly lower model control (0.42–0.43) and the smallest effect error, but on 10–16 cells
  per run. The model has no trophectoderm rule: its outer cells carry NANOG/GATA6 labels like inner ones.

## What the calibration litters can and cannot do

- Three or four embryos per arm. A perfect model scores about 7 points and passes the 10-point limit on every
  error about one time in five (`reviews/2026-12-09-claude-benchmark-noise-floor.md`).
- They can reject a model: no memory (23.8), memory without spread (14.4), gain 1.30 (20.9), NANOG lock (26.0).
- They cannot rank models at 6–8 points, so they cannot decide between assigned and emergent spread, or between
  spread 0.7 and 1.5. That needs distribution-level targets (undecided fraction by stage, commitment times) or
  data with more embryos.

## Open mismatches carried by the reference

Division stops at 64 cells (later stages by extrapolated clock); fates clonal by 4-cell founder; no undecided
cells late; memory one-sided; two clocks (see the one-clock study); no trophectoderm rule.
