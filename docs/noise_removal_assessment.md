# Under noise, removed N-dominant cells are replaced; excess ones are not shed

12 November 2026. Protocol: `noise-removal-v1`. Written by Claude (Fable 5.2)
at the user's request. [Method](noise_removal.md),
[protocol](noise_removal_protocol.json).

**After every N-dominant cell is removed from a noise-formed shared-pool
population, surviving cells convert. At system size 300 the N-dominant fraction
returns to its pre-removal value by time 300; at system size 1,000 it has
recovered about 60% and is still rising. When coactive cells are removed
instead, the raised N-dominant fraction stays raised.** All registered gates
pass. The noise scale is uncalibrated, so this is a model-level result.

## What was run

The 96 shared-pool populations of `noise-formation-v1` at system sizes 1,000
and 300 were regenerated to time 100 (bitwise equal to the saved parent
states), then forked into four branches on the same noise and followed to 300
at two paired step sizes. One run, 295 seconds on one CPU thread. No removal
run under noise preceded registration.

Eligible populations: 93 of 96 at 1,000 (three had no N-dominant cell) and 89
of 96 at 300 (seven had too few coactive cells for the matched control).

## Results

| Readout | Size 1,000, time 200 | Size 1,000, time 300 | Size 300, time 200 | Size 300, time 300 |
|---|---:|---:|---:|---:|
| N-dominant cells removed (total) | 219 | 219 | 407 | 407 |
| New N-dominant survivors | 69 | 95 | 263 | 285 |
| Same cells converting in the untouched branch | 3 | 5 | 13 | 21 |
| Paired excess per population | 0.71 ± 0.06 | 0.97 ± 0.06 | 2.81 ± 0.11 | 2.97 ± 0.10 |
| Mean recovery ratio | 0.46 | 0.61 | 0.94 | 1.02 |
| N-dominant fraction of survivors | 5.4% | 7.5% | 26.4% | 28.6% |
| Pre-removal fraction | 14.7% | 14.7% | 28.6% | 28.6% |
| Populations within half a cell of target | 22 | 27 | 33 | 44 |
| Populations above target by more than half a cell | 0 | 1 | 25 | 27 |
| New N-dominant with noise switched off | 0 | 0 | 46 | 46 |

![N-dominant fraction of living cells in each branch](images/noise-removal.png)

## Registered decisions

1. **Recruitment: met at both sizes.** The paired excess over the untouched
   branch is about 17 standard errors at 1,000 and 31 at 300.
2. **Restoration: partial at 1,000, restored at 300.** The mean recovery ratio
   at 300 is 0.61 and 1.02. At 1,000 it rose from 0.46 to 0.61 between 200 and
   300 and had not levelled off, so the horizon limits that reading. At 300 the
   mean fraction matches the pre-removal value, but single populations scatter:
   44 of 89 are within half a cell of target and 27 are above it.
3. **Noise dependence: as expected at 1,000, not at 300.** With noise switched
   off no survivor converts at 1,000. At 300, 46 survivors convert within about
   25 time units and none later. I expected none. At that noise level the
   survivors are already spread out, and the ligand drop after removal tips the
   nearest ones deterministically. The noise-on and noise-off converting sets
   are different: 31 cells convert in both, 254 only with noise and 15 only
   without it. Thus 239 is the net count increase, not a count of particular
   cells whose conversion requires noise (saved-array review, 12 November).
4. **Coactive removal: no reversion.** No N-dominant cell left its band in any
   population. The N-dominant fraction stays at 18.4% (against 14.7%) and 41.9%
   (against 28.6%).

The forecast registered from the formation run, partial recovery at 1,000 and
near-complete recovery at 300, held.

## What this adds

- **This is the first recovery toward the original composition in the project.**
  The deterministic removal cohort could only recruit cells already marked by
  the imposed gains, and reached 33% replacement. Under noise any coactive cell
  can convert, and at system size 300 the mean fraction is restored.
- **The regulation is one-sided.** Too few N-dominant cells are corrected by
  conversion. Too many are not corrected, because the N-dominant state does not
  revert. A population can be topped up but not trimmed.
- **Speed depends on noise.** At system size 300 the initial response is rapid,
  but the instantaneous mean recovery ratio is only about 0.67 twenty units
  after removal and approaches one much later. The registered window-average
  ratio rises from 0.94 at time 200 to 1.02 at 300. At system size 1,000 recovery
  remains incomplete after 200 units of follow-up.

## Limits

- The system size is uncalibrated, and both the fraction and the recovery speed
  depend on it. Only two levels were tested, in the shared pool only.
- Mean restoration at 300 comes with wide scatter between populations; it is a
  population-average statement.
- The removal law (capacity leaves with the cell, concentration continuous) is
  a declared choice, not a model of ablation.
- One stochastic solver at two step sizes (largest fraction difference 0.0013).
  My independent recount reproduces the size-1,000 totals and ratios exactly;
  at 300 it differs only by including the seven ineligible populations. There
  is no separate audit of the kind used in the earlier studies.
- No addition test, no local ring, no division, no comparison with embryo data.
  Bands are model activity regions.

## Next decision

Two candidates, neither launched. The first is the reverse perturbation that
this result predicts will fail: add N-dominant cells and confirm the fraction
is not trimmed, including at system size 100 where G-dominant cells exist.
The second is calibration of the system size, since every quantitative
statement here depends on it; expression variability in the Saiz calibration
litters is the obvious constraint and needs the observation map first.

## Saved evidence

`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noise-removal-v1`:
`registration.json`, `fine.npz`, `coarse.npz`, `result.json`, `source/`,
`noise-removal.png`. Tests: `tests/test_noise_removal.py` (4 pass).
