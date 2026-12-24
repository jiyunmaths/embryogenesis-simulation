# noisy-pulse-v1: build notes

Claude session, 25 November 2026. **Built and registered (`noisy_pulse_protocol.json`); not run when registered.** Running needs a separate go-ahead. Design: `noisy_pulse_protocol_DRAFT.md`.

## What is built

- Runner `benchmarks/stage_response/noisy_pulse.py` (modes `smoke`, `feasibility`, `run`). Codex's files are read only. 720 jobs: 480 noisy (5 replicates each, 2,400 histories) and 240 noise-off.
- Scorer `archive/study-launches/2026-11-25-noisy-pulse/design/score_noisy_pulse.py`, written before any trajectory on seed 20261212; tests `tests/test_noisy_pulse.py` (90 pass).
- Inputs (54): `intact_fine_native_high.npz`, the 40 formation files, three `fresh-reverse-pulse` files, ten single-cell files. `run` refuses if any differs from registration.
- **Mutation check:** 121 planted bugs, baseline passing first. 102 caught at first; 19 survived. Tests were added and 17 of the 19 are now caught. The other two are equivalent to the original (a different finite-difference step; a flag set on jobs whose flag is never read). The check did not rerun all 121 afterwards, and the last test (the full run path) was added after it.

## Found while building

1. **My kernel was not bitwise Codex's.** It multiplied by 0.01 where Codex's divides by 100; these round differently. The pilot's test happened not to show it, and the draft said "bitwise equal". The kernel now divides by Omega, and agrees bitwise over 30 random states of 1,600 steps. The pilot's numbers come from the old kernel; they change at rounding level only, and the feasibility run below replaces them.
2. **Lines include their edges "exactly" in text but not in floating point**: a mean of 0.8 can be 0.8000000000000002. The rules now allow 1e-12. Found by a test, before any outcome.
3. **The "invalid value" warning** from scipy's BDF is harmless: it differences an uninitialised work array (`bdf.py:248`, `415`) before those entries are used.
4. **Incomplete runs stop at the first check** (`complete`), so missing preparations cannot reach the readouts.

## Choices where the draft was silent

- **K** averages replicates within a preparation, then preparations equally; the draft said "share of the tagged cells".
- **Single-cell target** is the lowest-index tag of the class. Codex pulsed every tag separately; the anchor uses Codex's record for that target.
- **K8's whole-tissue value** is the same target cell's final class in the whole-tissue arm.
- **Noise-off tissues** use no random numbers. `fresh` with noise off must keep all 16 cells identical on both timesteps.
- **BDF continuation** from t = 600 runs on the fine level (class at t = 3000); rest rate and eigenvalue are checked on both.
- **Stream check:** the first 48 normals agree across arms and Omega within a preparation and replicate, and differ between them.
- **Noise-off anchors** are compared at t = 600 with Codex's +1440 h (434 units) classes of all 16 cells.

## Wording corrected at registration (code unchanged)

The draft claimed more than the runner does in four places: the memory null covers high48 and low24 at both Omega, not every arm; the stream check compares first draws, and the shared fine/coarse draws are a unit test; the run refuses on changed data, and code is covered by the pins; and "which cells change during the noise" is not computed (the class series is saved).

## Feasibility on the pilot seed (90 histories: 5 preparations, every arm, Omega 100, 400 and off; gate values only; 57 s on 4 workers alongside the mutation check)

| Check | Worst value | Limit |
|---|---|---|
| Kernel bitwise equal to Codex's | yes | yes |
| Classes constant over t = 500–600 | all | all |
| Class at t = 600 equal at t = 3000 | all | all |
| Largest normalised rate at t = 600 | 1.6e-13 | 1e-6 |
| Largest Jacobian real part | −0.085 | −0.001 |
| Fine/coarse class fractions | 0.000 | 0.03 |
| Budget | 4e-12 | 1e-10 |
| Projection | 9e-4 | 0.05 |
| Latest class change after withdrawal | 206 units (noise ends at 200) | – |

**All 200 noise-off anchors equal Codex's endpoints** (40 of 40 in each of five arms; `design/anchors.txt`), with eigenvalue −0.062 at worst and fine equal to coarse.

**Not exercised:** the other 35 preparations with noise on, replicates 1 to 4, and the memory-null, two-implementations and completeness checks at full size (the full-run-path test covers them on a test seed with short histories).

## Disclosures

- Nothing on seed 20261212 has been integrated. Tests use seed 77001 (720 short histories in the full-run-path test; a scorer run there prints to captured output only) and toy states. The pilot and feasibility used 20261211 and printed no fates.
- Codex's `fresh_reverse_pulse` outcomes and the withdrawal spread were seen before the draft.

## Resources (replaces the draft's estimate)

About 0.6 s per history here under load: roughly 10 to 30 minutes on 4 workers. Timeout 3 h.
