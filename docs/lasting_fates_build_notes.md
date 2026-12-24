# lasting-fates-v1: build notes

Claude session, 26 November 2026. **Built; registered 26 November (`lasting_fates_protocol.json`, pins `archive/study-launches/2026-11-25-lasting-fates/registration_pins.json`); not run.** Design: `lasting_fates_protocol_DRAFT.md`.

## Files

- Runner: `benchmarks/stage_response/lasting_fates.py` (modes smoke, feasibility, run; run refuses without `docs/lasting_fates_protocol.json` or with changed inputs).
- Tests: `tests/test_lasting_fates.py` (49 tests).
- Independent scorer, written before any registered outcome: `archive/study-launches/2026-11-25-lasting-fates/design/score_lasting_fates.py`. It recomputes the fine-level quantities with its own label code, scores L1–L10 and Brier, and compares with the runner's items. Lines and forecasts are typed from the draft, not imported.
- Design and build scripts: `archive/study-launches/2026-11-25-lasting-fates/design/` (`cost_probe.py`, `pilot.py`/`pilot.json`, `feasibility_low_omega.py`, `feasibility_hits.py`, `feasibility_gates.json`, `mutate.py`, `mutplug.py`, `mutation.log`).

## Build choices

- **Integrator unchanged.** White arms call `high_both_progenitor.Batch.step` exactly as `noise_gain_map.integrate` does. A test shows the white path equals `noise_gain_map.integrate` bitwise. The replay against noise-gain-settled-v1 Part A (first 60 units) is bitwise for all three histories tried at build.
- **Coloured noise without a kernel edit.** Batch.step adds √(dt·(p+d)/Omega)·xi. The coloured arm passes xi = c·√dt·η_k at the fine level and c·√(2dt)·(η_2j + η_2j+1)/2 at the coarse level, so both levels follow one noise path. Here η_{k+1} = a·η_k + √(1−a²)·z_k, a = exp(−dt/τc), z is the registered stream [seed, 7, …], and η_0 comes from its own stream [seed, 9, …]. τc = 4.72/2.1 = 2.248 units and c = 0.8500.
- **η diagnostics** are running sums over every history, cell and variable, every 8th fine step, for the whole run: mean square, and mean lagged product at 225 samples (2.25 units; exact expectation e^-1.0009). A 200-unit trace from one history would have had a sampling error of about 5%, too wide for a 2% check.
- **Readouts** as in the draft. Labels are carried forward through other classes. A cell that first becomes labelled inside the window is not a switch. P24 uses lag 58 samples (7.25 units). r has an exact Poisson 90% interval. The runner has two implementations (vectorised and loop) and the scorer a third (cumulative index). All three agree on random switching to 1e-12.
- **Fine/coarse checks** compare class fractions and mean levels at t = 200 and t = 600, as noise-gain-map's do. They are not cell by cell, because cells can switch at slightly different times on the two levels.
- **Classes are saved every 0.125 units and levels every unit** (about 15 MB per batch, compressed less).

## Changes to the draft made at build (before registration)

1. **Hit gate on white batches only** (see above; the draft records it).
2. **Coloured check reworded.** The draft's "forced to white reproduces bitwise" cannot hold, because the coloured input is c·√dt·η, not ξ. It is replaced by the η variance and autocorrelation gate plus two tests: white path bitwise, and variance matching on a linear gene (white 1.00, coloured 1.00 ± 0.06 over 3,000 paths).

## Feasibility (pilot seed 20261206, full length, gate values only)

Batches: Kin2 x0.5 Omega 25 CV 0.30 white; none Omega 25 CV 0 white; Kin2 x0.5 Omega 25 CV 0.15 coloured. Plus the four references and the full replay.

| Gate | Value | Limit | Pass |
|---|---:|---:|---|
| Hit fraction, white (max) | 0.0489 | 0.10 | yes |
| Hit fraction, coloured | 0.216 | reported | – |
| Projection rate | 3.1e-3 | 5e-3 | yes |
| Budget | 8e-14 | 1e-10 | yes |
| Fine/coarse class fraction, t = 200 / 600 | 0.0026 / 0.0013 | 0.03 | yes |
| Fine/coarse mean level | 0.0011 | 0.03 | yes |
| η mean square / autocorrelation − expected | 1.0026 / +0.0017 | ±0.02 | yes |
| Replay (48 histories, 60 units) | bitwise | – | yes |
| References (endpoint, classes, order, solver) | 1e-12, 1.0, 2.00, 1e-10 | as v1 | yes |

Before the gate change, `projection_hits` failed on the coloured batch alone. Batch time was 384–396 s with 4 workers in parallel, so the 30 batches should take about 50 minutes (timeout 5 h).

## Mutation testing

See `mutation.log`. The first pass caught 58 of 83 mutants. Two survivors are equivalent and were removed from the list: the coarse step's time argument does not affect the abrupt drive after t = 0, and `qualified` already requires `complete`. The rest led to 15 new tests: OU recursion and coarse averaging, η's own stream, η variance in an integrated run, the exact lag expectation, row diagnostics, replay detecting a changed class or level, labelled-inside-window, L2/L3 wiring, completeness needing references, fine/coarse gate edges, white-only hit gate, and four scorer scenarios. In the second pass the switch-count survivor proved equivalent too (the N→G and G→N counts already require a label before the change). The two diagnostics survivors were caught once the row-diagnostics test ran 15 units with clipping present. **Final: 83 of 83 non-equivalent mutants caught; 3 equivalent removed.**

## After registration

Running needs its own go-ahead. Do not edit the runner, tests, scorer, draft or these notes after registration.
