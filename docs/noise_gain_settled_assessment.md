# noise-gain-settled-v1: assessment

Run 25 November 2026, 12:23–13:49 (5,170 s; 4 workers, nice 19, no GPU), after the user's "Yes, run it". Protocol: `docs/noise_gain_settled_protocol.json`. Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noise-gain-settled-v1/`; score and post hoc logs in `noise-gain-settled-v1-logs/`. Scored with the pinned scorer. One run. All 84 pins matched before
and after, and the result carries the registered protocol hash (`c2aa4828…`). No job failed.

## Verdict: both parts qualified. Seven of ten items replicate; three are not resolved

Every check passed in both parts, including the bitwise match of Part A to v1 up to t = 300 and the replay of commitment-speed-v1. The log holds one BDF "invalid value" warning (`bdf.py:415`). Traced later the same day: scipy's BDF differences an uninitialised work array (`np.empty`, `bdf.py:248` and `415`) on its first steps, before those entries are used, so the warning is harmless. Every continuation and reference reports success with finite states, which the checks require.

| Item | Line | Part A | Part B | Status | Forecast (B) |
|---|---|---|---|---|---:|
| I1 vsn1 x2 S | ≥ 0.50 | 0.523 yes | 0.523 yes | replicated | 0.60 |
| I2 Kin2 x0.5 S | ≤ 0.35 | 0.460 no | 0.312 yes | **not resolved** | 0.03 |
| I3 none above Kin2 x0.5 | greater | 0.683, 0.460 yes | 0.690, 0.312 yes | replicated | 0.97 |
| I4 CV 0.05, all S ≤ 0.50 | ≤ 0.50 | 0.505 (none) no | 0.448 yes | **not resolved** | 0.45 |
| I5 depends on CV·√Omega | ≥ 2 of 3 | 3 of 3 | 2 of 3 (Kin2 fails) | replicated | 0.88 |
| I6 Kin2 x0.5 both, CV 0 | ≥ 75% | 92, 100, 100% | 79, 100, 100% | replicated | 0.97 |
| I7 vsn1 x2 both, CV 0, Omega 400 | ≥ 75% | 100% | 100% | replicated | 0.98 |
| I8 none both, CV 0, Omega 400 | ≤ 25% | 0% | 0% | replicated | 0.98 |
| I9 V ≤ 0.5 in all three | ≤ 0.5 | worst 0.472 yes | worst 0.612 no (Kin2) | **not resolved** | 0.55 |
| I10 S rises with Omega | strict | yes | yes | replicated | 0.97 |
| A checks / B checks | all | pass | pass | – | 0.93 / 0.86 |

Brier 0.146 over 12 entries, but this is **not a success**: six items were close to predetermined. On the four that were not (I1, I2, I4, I9) the mean squared error is 0.43, worse than answering 0.5 (0.25).

Part A counts as "qualified by requalification, not blind": v1's outcomes stand, and no item differs between t = 300 and 600.
The scorer's Part B line "kinetics-dependent" (I1 with I2) applies to Part B alone. Since I2 is not resolved, it is **not claimed**.

## What I got wrong

1. **I2 at 0.03.** The bootstrap over six vectors gave v1's value a 90% interval of 0.42–0.50 and I treated it as a standard error. Random 6/6 splits of the twelve vectors scatter by 0.06 in the difference at this point (0.03 to 0.10 over the grid). Six vectors are too few for a percentile bootstrap. Split-test p for this point is 0.009 and 2 of 27 points fall below 0.05, about what
   chance gives, but it is the same point in the same kinetics as I2.
2. **The pilot understated the slow tail.** The worst rate at t = 600 was 4.8e-7 (none, Omega 100, CV 0.05, Part A), against 3e-8 on the pilot seed and a limit of 1e-6. The slowest decay was 0.0096 per unit, against 0.018. The limits held with a factor of two, not thirty. Part A also has a cell change at t = 364, **after v1's endpoint**, so v1's
   t = 300 classes were not final for 0.13% of cells in (none, 400, 0.05); no item moved.

## Post hoc reading (not registered; scripts `archive/study-launches/2026-11-25-noise-gain-tail/posthoc_checks.py` and `posthoc_checks2.py`)

1. **The map is reproducible.** S in A against B over 27 points: r 0.977, mean absolute difference 0.040, largest 0.148. S rises with CV·√Omega in all three kinetics in both parts (Spearman 0.975, 0.975, 0.975 and 0.975, 0.949, 0.975).
2. **Kin2 x0.5 is the only unstable kinetics.** B is lower than A at Kin2 x0.5 by 0.14 to 0.15 at Omega 100 (CV 0.05, 0.10) and by 0.11 at Omega 400 (not significant). The vsn1 x2 and "none" values agree to 0.00–0.09. Pooled over twelve vectors, S at the I2 point is 0.385 (bootstrap 0.341–0.431, itself too narrow).
   That is mixed, and it straddles the line.
3. **Gain spread differed by chance.** Realised spread per vector: A 0.10–0.14 (mean 0.116), B 0.07–0.12 (0.098), both nominally 0.10. This could contribute to B's lower Kin2 x0.5, but the other two kinetics do not shift, so it is not shown to explain it.
4. **A fixed cell count is not established for Kin2 x0.5.** V is 0.472 (A) against 0.612 (B), so I9 is near its line; at CV 0 it is 0.31–0.89. For none and vsn1 x2 it is 0.04–0.16 wherever CV > 0.
5. **Noise without gain spread breaks symmetry in the switched kinetics at every strength tested** (Kin2 x0.5 79–100%, vsn1 x2 100%), and the published circuit needs strong noise (100, 40–50, 0% at Omega 25, 100, 400).

## What this changes

- **Gain against chance is largely one number, CV·√Omega** (I5, replicated), but in Kin2 x0.5 the collapse failed in one of two samples, so the claim is firmer for none and vsn1 x2.
- **v1's "late swaps" worry is settled at the level of the items.** Extending to t = 600 changed one cell and no item.
- **How much chance matters in Kin2 x0.5 is still not resolved.** Sharper claims need more gain vectors, not more noise replicates.

## Limits

One circuit, 16 cells, fixed gain for life, no division or geometry. Six gain vectors per part. Shared noise and gain streams make points dependent. Omega and the gain spread are uncalibrated. Nothing here identifies a molecule or tests an embryo.
