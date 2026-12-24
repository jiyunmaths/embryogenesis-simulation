# coloured-formation-v1: build notes

Claude session, 26 November 2026. **Built; registered 26 November (`coloured_formation_protocol.json`, pins `archive/study-launches/2026-11-26-coloured-formation/registration_pins.json`); not run.** Design: `coloured_formation_protocol_DRAFT.md`.

## Files

- Runner: `benchmarks/stage_response/coloured_formation.py`, with modes smoke, feasibility and run. Run mode refuses without `docs/coloured_formation_protocol.json` or with changed inputs.
- Tests: `tests/test_coloured_formation.py` (46 tests).
- Independent scorer, written before any registered outcome: `archive/study-launches/2026-11-26-coloured-formation/design/score_coloured_formation.py`.
  - It recomputes S (its own ICC, with the error sum of squares by subtraction), *both* and the N share from the saved fine-level classes.
  - It uses its own κ̂ interpolation (lowest-Omega solution) and its own items.
  - Grids, lines, forecasts and κ_lin (three decimals) are typed from the draft, not imported.
- Design and build scripts in `archive/study-launches/2026-11-26-coloured-formation/design/`:
  - `start_spectrum.py`/`.json`;
  - `feasibility_gates.json`, `feasibility.err`;
  - `mutate.py`, `mutplug.py`, `mutation*.log`.

## Build choices

- **White path unchanged.** `integrate` with white noise equals `noise_gain_map.integrate` bitwise: classes, levels, states, hits and corrections. `run_batch` rows for white batches equal `noise_gain_settled.run_batch` rows, rest checks included.
  - The replay reproduces noise-gain-settled-v1 Part B's (none, 100, 0.10) batch bitwise to t = 600. The test runs history 9; the registered gate runs histories 0, 9 and 47.
- **Coloured noise without a kernel edit.**
  - During t < 60, the coloured arm passes `lasting_fates.coloured_inputs` (c·√dt·η fine, the mean of two η coarse) through the unchanged `Batch.step`, with a = exp(−dt/τ) and c = √((1+τ)/(2τ)) for each τ.
  - η starts from its own stream [seed, 9, …] and is dropped at t = 60.
  - One coloured unit equals stepping `Batch` by hand with the same streams (test).
- **κ_lin.** `kappa_lin(rate, τ) = (1+τ)/(1+|rate|·τ)`, using the one-cell Jacobian at each kinetics' homogeneous point.
  - Values: none 2.704, Kin2 x0.5 1.562, vsn1 x2 2.924. At τ = 1 and 5 for none: 1.84 and 4.15.
  - The draft's 2.71 and 2.93 were rounding slips, corrected to 2.70 and 2.92 before any outcome.
  - A test integrates a linear mode under white and coloured noise at decay rates 0.089, 0.5 and 1. The variance ratio matches κ_lin within 8%.
- **κ̂.** Log-linear interpolation on the white ladder.
  - A non-monotone ladder, or one with fewer than two distinct values, gives "undefined".
  - Outside the ladder's range, or at a repeated extreme, gives "censored" with a bound.
  - Two implementations in the runner, plus the scorer's third, agree on 600 random ladders, with ties.
- **η gate.** A standalone run of the η streams for 600 units, gated on mean square and autocorrelation. The `eta_prefix` gate requires every coloured batch's window statistics to equal the standalone run's first 60 units exactly.
- **Checks inherited** from noise-gain-settled-v1:
  - start, budget, projection rate and constant tail;
  - fine/coarse at the noise end and at t = 600;
  - null share 0.08 at CV 0, two-sided;
  - replicate gain blocks and shared normals;
  - rest rate, rest eigenvalue and the class at t = 3000;
  - the four noise-off references at t = 600.
  - Hit fraction and projection rate are put on the 300-unit basis.

## Changes to the draft made at build (before registration)

1. **Hit limit:** the inherited 0.05 on white batches, not the draft's 0.10. Feasibility gave at most 0.0088 (white) and 0.036 (coloured) over the 60-unit window. Coloured batches report it.
2. **η gate:** 600 units of the same streams, plus exact equality with the batches' windows, instead of the 60-unit window alone. The window's sampling error at τc = 5 was about 0.012 against a 0.02 limit.
3. **κ̂ ladder:** monotone with ties allowed, plateau extremes censored, and the lowest Omega at an interior tie. A strict rule would have made the "both" ladder undefined, since it is 1 at Omega 12.5 and 25 in the white map.
4. **κ_lin rounding** in the draft corrected to 2.70 and 2.92.

## Feasibility (pilot seed 20261216, full length, 48 histories, gate values only)

**Batches:**
- Kin2 x0.5, white Omega 12.5, at CV 0.10 and CV 0;
- vsn1 x2, white Omega 12.5, CV 0;
- Kin2 x0.5, coloured Omega 25, CV 0.10;
- none, coloured Omega 25, CV 0;
- none, coloured Omega 200, CV 0.10, τ = 5.

The four references, the three η checks and the replay also ran.

| Gate | Value | Limit | Pass |
|---|---:|---:|---|
| Hit fraction, white (max, 300-unit basis) | 0.0088 | 0.05 | yes |
| Hit fraction, coloured (reported) | 0.036 | – | – |
| Projection rate | 1.2e-3 | 5e-3 | yes |
| Budget | 2.3e-11 | 1e-10 | yes |
| Fine/coarse class fraction: noise end / t = 600 | 0.0052 / 0.0143 | 0.03 | yes |
| Fine/coarse mean level | 0.0015 | 0.03 | yes |
| Rest rate / rest eigenvalue | 2.2e-12 / −0.041 | 1e-6 / −0.001 | yes |
| Class at t = 3000 equals class at t = 600 | all | – | yes |
| η mean square at τ 1 / 2.248 / 5 | 0.9999 / 1.0004 / 1.0008 | ±0.02 | yes |
| η autocorrelation minus expected | +0.0004 / +0.0008 / +0.0002 | ±0.02 | yes |
| η prefix equality | exact | – | yes |
| Replay (3 histories, 600 units) | bitwise | – | yes |
| References: endpoint, class agreement, order, solver | 1.5e-12, 0.9998, 2.00–2.03, 1.6e-10 | as v1 | yes |

Feasibility ran under the draft's 0.10 hit limit. Every value also passes the inherited 0.05.

Batches took 290–400 s with 4 workers, while mutation testing also ran. Settling took about 2 s. The 68 batches should therefore take about 1.5–2 hours, with a timeout of 6 h.

## Mutation testing

See `mutation_pass1.log`, `mutation_pass2.log` and `mutation.log`.

**Pass 1:** 76 of 94 mutants were caught.
- One survivor is equivalent and was removed: `a != b` in the κ̂ bracket search. On a monotone ladder, a pair with a ≠ b that contains y_C always comes first.
- The other 17 led to new tests:
  - hit-fraction rebasing;
  - κ_both using Omega 100–400 only;
  - the F2, F6, F7, F8 and F10 edges;
  - a one-sided null share;
  - replicate gain blocks;
  - the κ two-implementation check;
  - fine against coarse items in assess;
  - the scorer's constants, ICC and *both*;
  - the scorer's items against the runner's on 16 scenarios.
  - The scorer's item logic was moved into `items_from` so it could be tested this way.

**Pass 2:** one survivor, the κ two-implementation test, which needed both values defined. That test was fixed, and one scorer mutant pattern was updated after the refactor.

**Final pass,** after the hit limit returned to 0.05: **93 of 93 non-equivalent mutants caught**, with 1 equivalent removed. The mutation runs deselect the 108-second full replay; replay mutants are caught by `test_replay_detects_changes`.

## After registration

Running needs its own go-ahead. Do not edit the runner, tests, scorer, draft or these notes after registration.
