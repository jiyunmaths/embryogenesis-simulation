# commitment-speed-v1: build notes

Claude session, 24 November 2026. **Built; registered 24 November (`commitment_speed_protocol.json`); not run when registered.** Running needs a separate go-ahead.
Design: `commitment_speed_protocol_DRAFT.md`.

## What is built

- Runner `benchmarks/stage_response/commitment_speed.py` (modes `smoke`, `feasibility`, `run`). It reuses `high_both_progenitor.Batch`
  unchanged for the noise law and integration. 15 main batches, 2 ramp, 2 revert, 24 histories each, plus 10 deterministic references.
- Scorer `archive/study-launches/2026-11-24-commitment-speed/design/score_commitment_speed.py`; tests `tests/test_commitment_speed.py` (29 pass). One
  test rebuilds a full noisy step sequence independently from the published equations, and one continues the saved state without noise.
- **Mutation check:** 20 deliberate bugs, all caught, with the unmodified copy passing first. My first attempt was void: the copy lacked a file, so its unmodified
  tests failed and every bug looked caught. The valid check then found four survivors (noise not stopping, coarse noise scale, the S5 and S6 lines), each now
  covered by a test.
- Only pilot seeds (20261129, histories 900 up) have been integrated, and only gate values printed. No registered-seed trajectory exists. Six pilot batches were run at
  full length, and their outcomes were not printed.

## Gate change, made before registration

The draft's reference gate compared Euler with BDF at every unit sample against 2e-3. On pilot seeds it failed (largest 0.022 in the first run, 0.19 at
the coarse level on another history). The end states agree to about 1e-12, and the error halves with the step (ratio 1.87 to 2.04 in 28 pilot references), so this is first-order timing
error during fast commitment rather than a wrong answer. The gate is now:

| Gate | Limit | Pilot worst case (28 references) |
|---|---|---|
| End difference, both levels | 2e-3, and end classes equal | 3e-12; all equal |
| Class agreement at every unit, per cell | at least 99% | 99.96% |
| Coarse/fine error ratio (when fine error > 1e-4) | 1.7 to 2.3 | 1.87 |
| BDF against Radau | 1e-6 | 6.9e-9 |

The transient maximum is reported. These limits were chosen after seeing the pilot values. The ratio gate could fail if a cell passes very close to a separatrix in
the registered history 0.

## Choices made while building, where the draft was silent

1. **Sampling:** every 0.125 units while noise runs, then every unit. Dc and T90 are read on these samples, so they are accurate to 0.125.
2. **Dc** is the time from the first sample at or above 0.23 to the first at or above 0.90. An arm that never reaches a line has no Dc and fails S1 to S3. **T90** runs from the switch.
3. **S6** uses histories with at least one N and one G cell; at least 12 are needed. **S8:** each cell's first time in a class, median per history;
   histories missing a lineage do not hold. **S9:** cells committed at t = 60 that hold the same class at t = 300, pooled over histories.
4. **S4, S5, S7** use end classes at t = 300 in the main arm, at the fine level. Coarse-level verdicts are reported.
5. **Ramp:** factors vary linearly with t, reach the target at t = 5. **Revert:** the published kinetics return at t = 60, when noise stops.
6. **References** use gain spread (variation c), except for one identical-cell control. Identical cells at an unstable state are not used, because rounding error grows there. The piecewise solver stops at each parameter change.
7. **Gates, unchanged from the draft in intent:** fine/coarse at the end and at noise end (0.03), constant last 101 samples, budget, projection, start state, replay of the revert prefix (bitwise), completeness, and the two Dc implementations agreeing.
8. The published bounds define classes in every arm, and projection rates are scaled by the larger of the published and the arm's bounds.
9. **Pilot feasibility passed every other gate** for six main batches: end and noise-end class difference 0.003, mean G and N difference 0.002, constant tail in all. Nine main batches, both ramps and both reverts have not
   been integrated at full length.

## Expected resources

Feasibility (6 batches and 10 references) took 386 s on 4 workers, so a full run should take about 15 minutes.
