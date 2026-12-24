# Emergent commitment (`emergent-commitment-v1`): protocol

Drafted and registered 9 Dec 2026. Runner `benchmarks/emergent_commitment.py`; verifier
`reviews/2026-12-09-claude-emergent-commitment-verify.py` (written before any registered outcome); tests
`tests/test_emergent_commitment_study.py`, `tests/test_commitment_dilution.py`.

## Question

The reference model (`docs/reference_model.md`) gets its graded stage response from a commitment time assigned
to each cell. Can differences in commitment time arise from development, with the same rule and the same
constants in every cell?

## What the screen showed (post hoc, on recorded trajectories, before this study)

Per-cell trajectories of the reference with identical rules (spread 0), histories 1311–1314:

- Cells of one 4-cell founder see the same ligand to about 1% and decide within 0.1–0.2 units of each other.
  Commitment times of GATA6-high cells have a standard deviation of 0.2–0.9 units, 0.1–0.4 within a founder.
- Three rules that read only the cell's own markers (the current memory, a memory on marker dominance, a self-
  amplifying memory) all give that same small spread when replayed on the trajectories. They are rejected.
- Cells divide at different times between 32 and 64 cells (last division from t = 9.6 to 16.6, within-founder
  spread 2.2). A memory halved at division gives a replayed spread of 1.1–1.5 (1.0–1.3 within a founder); a
  memory reset at division gives 1.9–2.2 (1.7–2.2).
- The assigned spread of the reference gives 3.5–5.2 (3.0–4.9).

The replay ignores the memory's feedback on the genes. It justifies building the rule, nothing more.

## Design

Reference model with identical rules (commitment spread 0) and `commit_dilution`: each daughter starts with
(1 − dilution) of its mother's memory. Histories 1311–1315, step 0.125.

| Variant | Dilution at division | Memory time |
|---|---|---|
| d50t8 | 0.5 (halved) | 8 |
| d100t8 | 1 (reset) | 8 |
| d100t12 | 1 (reset) | 12 |

Each: control to t = 34.5, complete block for the four calibration litters and two later stages. 105 runs.
Stage map, windows, reading rule and observations as in the reference scoring. Comparison arms already run:
identical rules without dilution (commitment-memory-v2, time 8: 14.43 points, switch-like) and the assigned
spread (commitment-graded-v1 w15: 7.22 points). Couplings on: moving cells, lens-law water, cavity as a pocket
body, ligand compartment. Two-clock reference timing is kept so the comparison arms match; one-clock-v1 found
the one-clock version fate-neutral in four of five histories. GPU energy gradient (declared).

**Commitment time** of a GATA6-high cell of the last snapshot: the time from which its lineage's memory stays
at or above one half. Spread: standard deviation over those cells, and root mean within-founder variance (4-
cell founders), per history, averaged over histories.

## Success criteria, fixed in advance

The calibration litters cannot rank models within about 3 points of the reference (noise floor about 7). The
criteria are therefore mostly distribution-level:

1. commitment times differ within founders (E2, E3);
2. the response to a block from about 80 cells is partial (E4);
3. the effect error is clearly better than identical rules without dilution (E5), and a tie with the reference
   counts as success (E6).

If only the assigned spread produces the graded response, that is reported as the limit of the model.

## Forecasts

No outcome pilot was run for this study; forecasts rest on the replay.

| | Statement | Probability |
|---|---|---|
| E1 | All 105 runs complete | 0.85 |
| E2 | d100t8: commitment-time spread at least 1.5 units | 0.65 |
| E3 | d50t8: within-founder spread at least 1.0 unit | 0.60 |
| E4 | d100t8: partial response (treated between control + 0.05 and 0.95) in both litters treated from about 80 cells | 0.65 |
| E5 | d100t8: effect error below 14.43 points | 0.65 |
| E6 | Some variant: effect error at most 10.22 points | 0.40 |
| E7 | Every variant: treated at least 0.95 in the litter treated from 37.5 cells | 0.80 |
| E8 | Every variant: control within 0.05 of 0.494 at all four window ends | 0.70 |
| E9 | Some variant leaves at least 2% of cells undecided at some calibration window end | 0.15 |
| E10 | d100t12 has a smaller effect error than d100t8 | 0.40 |

## Qualification and limits

E1 is the gate for statements over all variants; others need their own variant complete. One run; failures
kept. Limits known in advance: division stops at 64 cells, so division can spread commitment only up to
t = 16.6; the memory is still one-sided (GATA6); dilution at division is a plausible but unverified property;
the division order is set by the history seed, not by the cells' state.
