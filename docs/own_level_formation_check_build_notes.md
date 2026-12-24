# own-level-formation-check-v1: build notes

Claude session, 24 November 2026. **Registered 24 November 2026 (`own_level_formation_check_protocol.json`) after the user's "Yes, register it"; not run.** Running needs a separate go-ahead.
Design: `own_level_formation_protocol_DRAFT.md`.

## What is built

- Runner `benchmarks/stage_response/own_level_formation_check.py`, modes `smoke` (real lineages, invented movie values, prints checks only), `values`
  (what registration freezes) and `run` (refuses without `docs/own_level_formation_check_protocol.json` or with changed inputs).
- Scorer `archive/study-launches/2026-11-24-own-level-formation-check/design/score_own_level.py`, written before any scored movie value existed.
- Tests `tests/test_own_level_formation_check.py` (43 pass). They include one that poisons every real NG-5/7 track value and fails if smoke notices,
  one that fails if `values` scores an end window or a test embryo's terminal cells, and the full `run` path on invented values.
- **Mutation check:** 16 deliberate bugs, 15 caught. The survivor (no clipping of end values) changes nothing, because
  eligibility keeps one SE below half the entry level. Two others survived at first and now have tests.
- Smoke: all 11 checks pass in about 1.5 s.

## Circuit-side and gate results (no movie outcome)

| Nominal setting (floor 0, f = 1.5) | This build | Draft |
|---|---:|---:|
| Co-rise limit | 0.00 | 0.00 |
| Loss toward NANOG (GATA6 falls) | 0.317 | 0.32 |
| Loss toward GATA6 (NANOG falls) | 0.25 | 0.24 |
| GATA6-only rise | 0.175 | 0.18 |

- The draft's entry means were rounded; this build recomputes them, weighted by branch.
- Across four seeds (4,000 draws) the largest limit shift is 0.0097, and the coarse timestep's is 0.0011. The gate is 0.02.
- Synthetic gates at each embryo's approximate noise: planted classes recovered in 100% of draws (level error 0.11 to 0.13 against a 0.25 gate), uniform
  coexpression passes in 0%, stationary population exceeds a line in 0%. The last is weak, as in the earlier study.

## Choices made while building, where the draft was silent or wrong

1. **Standard errors follow the readings actually used.** Part A uses the median number of terminal readings per cell. Part B uses each window's own count.
2. **Robust uses each setting's own line.** The relative noise depends on the floor, so the limits do too (loss toward NANOG 0.225 to 0.324; GATA6-only rise at most 0.213, so its line is the declared 0.25 everywhere).
3. **Part B needs at least 3 eligible founders' weight in each test embryo** at a setting, otherwise its items do not hold. B5 needs the same in both groups.
4. **Part A uses all three floors with separately clipped values.** A cell with no reading in the last two hours is dropped.
5. **Part C uses the nominal floor only.** Its population is every scorable ICM founder, not only eligible ones.
6. **Circuit draws with no eligible cell count as zero,** as before. Movies instead become unavailable.
7. **The movies' last-frame folds (NG-2 26 h, NG-5 23 h, NG-7 16 h) are reported only.**
8. **The circuit's Part A rate is reported** at the two test embryos' entry noise scaled to two readings.
9. **The draft's 0.5 and 6 h clocks are reported for limits at the nominal setting only.**
10. **Scoring C1:** if neither test embryo supplies levels, C1 is dropped and the Brier score uses the remaining 13 entries.
11. **Planted-recovery gates set here:** at least 95% of planted populations pass and the median of each draw's worst level error is at most 25%. Uniform false pass is at most 2%.
12. **"Circuit replay" clock:** limits use 2.3 h per half-life and the stricter of ages 10 and 50.

## Seen while building

Entry means and eligible weights, floors, jitter and terminal marginals for NG-4/5/7 (all listed in the draft). **Not computed:** any per-cell fold change,
end-window value, joint terminal split or Part A result for NG-4, NG-5 or NG-7. The Part C levels depend on those splits. The forecasts in the draft are unchanged.

## At registration

- Codex's `lineage-heldout-persistence` (20:43, NG-2 only) cites the draft. Its protocol was read and it does not score Parts A, B or C for NG-4, NG-5 or
  NG-7. Its assessment was not opened. No Codex file was edited, and none pins the draft.
- The draft's status lines were updated before the pins were made. Forecasts are unchanged.
- If the output folder already exists when the run is launched, that run is scored only if its protocol hash matches, and nothing is rerun.
