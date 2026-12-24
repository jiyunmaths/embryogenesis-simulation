# noise-gain-settled-v1: build notes

Claude session, 25 November 2026. **Built and registered (`noise_gain_settled_protocol.json`); not run when registered.** Running needs a separate go-ahead. Design: `noise_gain_settled_protocol_DRAFT.md`.

## What is built

- Runner `benchmarks/stage_response/noise_gain_settled.py` (modes `smoke`, `feasibility`, `run`). It imports `noise_gain_map` unchanged (hash equal to v1's pin; all 43 v1 pins match). 72 batches, 8 deterministic references (4 per part), 1 replay of commitment-speed-v1.
- Scorer `archive/study-launches/2026-11-25-noise-gain-tail/design/score_noise_gain_settled.py`; tests `tests/test_noise_gain_settled.py` (44 pass, with v1's 36).
- **Mutation check:** 71 deliberate bugs in the runner and scorer, with the unmodified copy passing first. The first pass caught 66; four survived and one did not apply (text mismatch). The survivors (worst eigenvalue, the pooled share's degrees of freedom, last change time, Part B's verdict in the scorer) now have tests, and all five were
  re-checked and caught. The full-run-path test was left out of the mutation runs. An earlier attempt matched file names too loosely and was discarded before it finished.
- **Part B's seed was changed from 20261207 to 20261210 during the build.** The first version of the full-run-path test integrated 2 time units on 20261207 to check job wiring; it asserted no S, item or fate value and printed none. The test now uses its own seeds (5 and 6). **No trajectory on
  20261210 exists.** On v1's seed, tests integrate only the first 3 units of two histories in two batches, to check equality with v1's saved files; the first version of the full-run-path test also ran 2 units of every Part A batch. Everything else used the pilot seed or toy seeds.

## Choices made while building, where the draft was silent

1. **Dilution.** The projection-hit fraction, projection rate and reference class agreement are averages over the run, so 300 extra quiet units would halve them and loosen the checks. All three are put back on v1's 300-unit basis (hits and rate doubled, disagreements doubled). The raw agreement is also saved.
2. **Both parts' references count for both parts**, as the draft's "a reference, replay or input failure fails both" implies.
3. **Failures:** a failed batch blocks its own part; a failed reference or replay blocks both.
4. **Part A prefix** compares saved classes, levels, sample times and gains up to t = 300 with v1's files bitwise, for every batch. The draft also listed "row values at t = 60"; those are derived from the same saved classes, so they are not compared separately.
5. **Part B fresh** means gains differ from Part A's at every CV > 0 and the CV-0 levels differ.
6. **Inputs (39):** `speed_scan_random.json`, the commitment-speed replay case, v1's 36 case files and v1's `result.json` (the scorer compares Part A against it).
7. **BDF continuation** runs from the t = 600 Euler state of each level (rtol 1e-10, atol 1e-12); only the class at t = 3000 is used. Jacobian by forward differences.
8. **Pooled S** (12 vectors, 2,000 bootstraps over vectors, seed 20261209) is in the result and reported only.

9. **Scorer, changed at registration, before any outcome:** if Part B does not complete, the scorer now prints the two parts' verdicts before it stops (it used to stop first, which would have hidden Part A's verdict). No Brier score is computed then, because ten of the twelve entries need Part B. One test added. The mutation check was not repeated for this edit.

## Feasibility on the pilot seed (1,058 s on 4 workers alongside the mutation check; gate values only)

The seven slowest pilot batches, the references and the replay. Every check passed. The null-share, replicate-gain and start checks passed as well.

| Check | Worst value | Limit |
|---|---|---|
| Class at t = 600 equal to t = 3000 | all 14 batch-levels | all |
| Constant over t = 500–600 | all 14 | all |
| Normalised rate at t = 600 | 2.8e-8 | 1e-6 |
| Largest Jacobian real part | −0.018 | −0.001 |
| End class fractions, fine against coarse | 0.000 | 0.03 |
| Noise-end class fractions | 0.007 | 0.03 |
| Mean G and N | 9e-5 | 0.03 |
| Projection hits / rate (300-unit basis) | 0.006 / 4e-4 | 0.05 / 0.005 |
| Budget | 3e-11 | 1e-10 |
| Euler against BDF at t = 600 | 3e-12 | 2e-3 |
| Class agreement (300-unit basis) | 100% | 99% |
| Coarse/fine error ratio | 2.00 in the two measured | 1.7–2.3 |
| BDF against Radau | 1.1e-10 | 1e-6 |
| Replay of commitment-speed-v1 | bitwise | bitwise |

End fractions agree exactly in these seven; in v1, 28 of 36 batches did. Individual cells can still differ between timesteps.

The budget reached 3e-11 here against 4e-12 in v1's feasibility; it accumulates with run length. The limit is unchanged.

**What was not exercised:** the other 29 pilot batches on the Euler path to t = 600, and any registered-seed batch beyond the short tests. The pilot BDF check covered all 36 batches.

## Resources (replaces the draft's estimate)

Batches took 320 to 550 s each, the later ones with other jobs running. On 4 workers the 72 batches should take about 100 to 165 minutes. Timeout 5 h.
