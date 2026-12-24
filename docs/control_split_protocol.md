# Control split (`control-split-v1`): protocol

Drafted and registered 9 Dec 2026. Runner `benchmarks/control_split.py`; verifier
`reviews/2026-12-09-claude-control-split-verify.py` (written before any registered outcome); tests
`tests/test_control_split_study.py`.

## Question

The coupled model ends with NANOG-high : GATA6-high close to 32 : 32 in almost every untreated run. What sets
that split, and can it move? Embryo controls give 0.41 (mean of 13 embryos; 0.48 among decided cells), see
`reviews/2026-12-09-claude-benchmark-noise-floor.md`. That note also shows the calibration litters cannot
resolve model changes below about 7 points, so this study does not score the benchmark and reads no embryo
data. It asks only how the model's own split responds.

## Background known before registration

- In the five w15 control runs of commitment-graded-v1 (CPU), the split follows 4-cell founders: whole 16-cell
  clones share a fate in four of five histories (16-cell blocks; history 1313 has two exceptions).
- Declared pilot, history 1316 at step 0.5, GPU gradient, one run per setting, NANOG-high of 64 at t = 34.5:
  base 32; no commitment 32; sensing gain 0.70 → 64, 0.85 → 34, 1.15 → 24, 1.40 → 24; ligand exchange ×0.3 → 32,
  ×3 → 32; cue 0 → 32, cue 1e-3 → 32. Forecasts below are informed by this pilot and are not blind.

## Design

Untreated runs only, histories 1311–1315, step 0.125, to t = 34.5. Couplings on: moving cells, lens-law water,
cavity as a pocket body with the shell envelope (wall tension 0.34 mN/m), cavity ligand compartment without
decay, seed spread 0.03, body fraction 0.8. Commitment as the w15 variant of commitment-graded-v1 (strength 3,
threshold 1, memory time 8, spread 1.5, no NANOG lock).

| Variant | Change |
|---|---|
| base | none |
| g070, g085, g0925, g1075, g115, g130, g150 | sensing gain 0.70, 0.85, 0.925, 1.075, 1.15, 1.30, 1.50 for the whole run (`signal_treatment` from t = 0) |
| x3 | cell–cell ligand exchange × 3 |
| cue0 | first-cleavage cue 0 (default 1e-4) |

50 runs. The split is the NANOG-high fraction of all cells at t = 34.5; f(v) is its mean over the five
histories. Inner-cell fractions, founder purity and settling time are reported, not scored.

**GPU.** The energy gradient runs on the GTX 1080 Ti through `gradient_device` (batched gradient of
`embryo/power_cell_batch.py`, agreement with the reference about 1e-8, not bitwise). Four workers share the
card. C2 checks the base variant against the CPU runs of commitment-graded-v1.

## Forecasts

| | Statement | Probability |
|---|---|---|
| C1 | All 50 runs complete | 0.85 |
| C2 | base: end labels by cell address equal the CPU runs of commitment-graded-v1 (w15 control) in all five histories | 0.85 |
| C3 | f does not rise with gain across the eight gain levels (tolerance 0.01 per step) | 0.60 |
| C4 | f(x3) and f(cue0) are each within 0.05 of f(base) | 0.70 |
| C5 | f(g115) lies in 0.33–0.45 | 0.50 |
| C6 | Some gain variant other than base has f in 0.38–0.48 with every history in 0.30–0.55 | 0.45 |
| C7 | g070: NANOG-high fraction at least 0.95 in at least four histories | 0.65 |
| C8 | No run has an undecided cell at t = 34.5 | 0.70 |
| C9 | In at least 80% of the 35 runs with gain 0.85 or more, the NANOG-high count is a multiple of 8 | 0.45 |
| C10 | f(g150) is at least 0.05 below f(g115) | 0.35 |

## Qualification and limits

C1 is the gate; statements needing an incomplete variant stay unscored; one run; failures kept. Limits known
in advance: the model scores all 64 cells while embryos are scored on ICM cells; division stops at 64 cells;
the gain is a uniform sensitivity factor with no claimed biological route; no treated arm, so nothing here
says whether a shifted split keeps the stage response.
