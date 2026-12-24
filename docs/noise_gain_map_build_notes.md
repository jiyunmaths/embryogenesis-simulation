# noise-gain-map-v1: build notes

Claude session, 24 November 2026. **Built; registered 24 November (`noise_gain_map_protocol.json`); not run when registered.** Running needs a separate go-ahead. Design: `noise_gain_map_protocol_DRAFT.md`.

## What is built

- Runner `benchmarks/stage_response/noise_gain_map.py` (modes `smoke`, `feasibility`, `run`). It uses `high_both_progenitor.Batch` unchanged; Omega is set on that module inside each job and restored.
  36 batches of 48 histories, 4 deterministic references, one replay of commitment-speed-v1.
- Scorer `archive/study-launches/2026-11-24-noise-gain-map/design/score_noise_gain.py`; tests `tests/test_noise_gain_map.py` (36 pass). One test rebuilds full noisy step sequences at Omega 25 and 400 independently from the published equations, and one continues the
  saved state without noise.
- **Mutation check:** 38 deliberate bugs, all caught, with the unmodified copy passing first. The first pass caught 36. The two survivors (composition counting G instead of N, and a scorer reading that ignored I8) each now have a test, and were re-checked.
- Only pilot seeds (20261206) have been integrated, and only gate values printed. No registered-seed (20261205) trajectory exists.

## Change made before registration

**Null limit for the gain share, 0.06 → 0.08.** In a toy with exchangeable cells (`design/null_share.py`, no simulation output read) the share has SD 0.02, and |S| > 0.06 occurs in up to 0.9% of batches (rare fates). There are nine CV-0 batches at two timesteps, so the old limit could
fail on chance alone in several percent of runs. At 0.08 the rate is at most 0.3% per batch. The limit was set from this toy and not from any simulation.

## Feasibility on pilot seeds (442 s on 4 workers, gate values only)

Seven batches at full length: Kin2 x0.5 (25, 0.20), (400, 0); none (25, 0), (100, 0.05), (400, 0.20); vsn1 x2 (25, 0.20), (400, 0.05). Every gate passed.

| Gate | Worst value | Limit |
|---|---|---|
| End class fractions, fine against coarse | 0.003 | 0.03 |
| Noise-end class fractions | 0.004 | 0.03 |
| Mean G and N | 0.002 | 0.03 |
| Projection hits / normalised rate | 0.008 / 5e-4 | 0.05 / 0.005 |
| Budget | 4e-12 | 1e-10 |
| Euler against BDF at t = 300 (4 references) | 1e-12 | 2e-3 |
| Class agreement in references | 100% | 99% |
| Coarse/fine error ratio | 2.00 in the two measured | 1.7–2.3 |
| BDF against Radau | 1e-10 | 1e-6 |
| Gain share at CV 0 (two batches) | within limit | 0.08 |
| Replay of commitment-speed-v1 | bitwise | bitwise |
| Constant tail | all 14 | all |

The other 29 batches have not been integrated. Feasibility read the null gate as pass or fail only.

## Choices made while building, where the draft was silent

1. **Gain share S:** mean squares pooled over the six vectors and the N and G indicators, replicate effect removed. Undefined when nothing varies within a vector; an undefined S fails any item that needs it.
2. **Composition V** uses vectors with an N fraction between 0.1 and 0.9 over the eight replicates; undefined otherwise, and I9 then fails.
3. **I5:** ranges include the edge (≤ 0.15). "At least two of three kinetics" means all three diagonals in the same kinetics.
4. **I3** is strict (greater). I8 (≤ 0.25) and I6/I7 (≥ 0.75) include their edges.
5. **References** run without noise; order ratio applies only if the fine error exceeds 1e-4. For none the ratio is therefore not measured (error below that).
6. **Dropped from the reported list:** agreement of each replicate with the noise-free fate, and S by time other than t = 60 and 300 (both can be computed from the saved classes; the noise-free fate needs batches outside the 36). Intrinsic CV is in the design scripts.
7. **Replay** compares saved classes and levels of two histories with commitment-speed-v1 at full length, bitwise. It needs `commitment-speed-v1/cases/kin2x0.5-b-main.npz`, which is an input hash.

## Expected resources

Pilot batches took 150 to 215 s each. 36 batches and references on 4 workers should take 25 to 35 minutes.
