# calibrated-formation-check-v1: build notes

Claude session, 24 November 2026. **Registered 24 November 2026 (`calibrated_formation_check_protocol.json`) after the user's "Yes, register it"; not run. Running needs a separate go-ahead.** Design: `calibrated_formation_protocol_DRAFT.md`,
which is left unedited because another session's registration pins its hash.

## Why there are two implementations

- 18:36:04: this session wrote `benchmarks/stage_response/calibrated_formation.py`, after the user's "Yes, build it".
- 18:35:56 to 18:37:51: Codex wrote `docs/formation_and_erk_registration.md` from the same draft, replaced that file with its own runner
  (18:37:36), registered it (18:37:43) and scored it (18:37:51; `archive/study-reviews/2026-11-24-calibrated-formation/`).
- Codex's runner is untouched and still matches its registered hash. Mine was restored from this session's transcript as
  `benchmarks/stage_response/calibrated_formation_check.py`. It overwrote nothing of Codex's.
- **The outcomes exist on disk. This session has not opened `summary.json` or `lineages.json`,** nor any assessment or ledger entry about them.
  The run in this file would therefore be an independent recomputation by a session that has not seen them. It is not a new blind test.

## What is built

- Runner with modes `smoke` (real lineages, invented movie values, prints checks only), `values` (what registration must freeze) and
  `run` (refuses without `docs/calibrated_formation_check_protocol.json` or with changed inputs).
- Tests: `tests/test_calibrated_formation_check.py` (31 pass). They include two that fail if a real founder reading reaches any scoring
  step in `smoke` or `values`, and one that exercises the full `run` path on invented movie values.
- Scorer, comparison script and circuit-side stability check: `archive/study-launches/2026-11-24-calibrated-formation-check/design/`.
- Smoke: all 10 checks pass in 1.3 s. Full limits for all nine gain settings take about 20 s.

## Circuit-side results (already seen; no movie outcome)

| Limit, nominal gain | This build | Codex registration |
|---|---:|---:|
| Entry s, below | 1.0813 | 1.0813 |
| Movement, above | 0.2680 | 0.2681 |
| Exit, above | 0.3143 | 0.3168 |
| Exit toward G, above | 0.1833 | 0.1833 |

Codex keeps the design script's rounded jitter and gaps; this build recomputes both. Across three seeds (4,000 draws) the largest shift
is 0.012, inside the 0.02 gate. The coarse timestep gives the same four limits to four decimals.

## Choices made while building, where the draft was silent or wrong

1. **Noise follows the gain.** The draft kept one set of limits. If movie values are rescaled, their noise is too, so each gain
   setting gets its own circuit interval. The exit limit then runs from 0.31 to 0.34 and the G limit from 0.17 to 0.21. Codex uses fixed limits.
2. **Exits need at least 3 unresolved founders' weight in each test embryo;** otherwise F3 to F5 do not hold at that setting. Codex requires only a
   nonzero weight. The circuit keeps the design convention (an empty group counts as zero exits).
3. **Scale B has no circuit counterpart** (the circuit has no non-ICM cells). The draft said otherwise. It is reported for movies only.
4. **A reading with one marker missing is dropped as a pair.** The first version averaged the other marker. A test found this.
   The real tracks have no such reading, and no missing reading at all in the scored hours.
5. **The draft's exit limit of 0.32 becomes 0.314.** A small difference from unrounded jitter.
6. **The planted stationary check is weak.** Identical cells at the coexpressing state never exceed any limit (0 of 400), because a
   cell has to move 0.2 on d with noise near 0.1. It checks the code rather than the test's calibration.
7. **Forecasts:** those in the draft, unchanged. Codex's registration file contains none.

## Added at registration

`compare_with_codex.py` was written from Codex's code, before opening its outputs. It runs only after this run is scored, is
reported and not scored, and also recomputes the robust verdicts under fixed limits (Codex's rule and the draft's). At registration Codex's
`summary.json`, `lineages.json`, `audit.json`, `founder_contributions.json` and `formation_and_erk_results.md` existed and were unopened.
