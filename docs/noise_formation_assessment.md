# Intrinsic noise breaks symmetry, and ligand communication limits the outcome

11 November 2026. Protocol: `noise-formation-v1`. Written by Claude (Fable 5.2)
at the user's request. [Method](noise_formation.md),
[protocol](noise_formation_protocol.json).

**Sixteen identical cells with ongoing expression noise and no imposed cue form
discrete G/N activity states. Communicating populations settle on a limited
N-dominant fraction that barely moves from time 100 to 300, while cells that
cannot communicate keep converting until almost all are N-dominant.** All
registered numerical gates pass. The noise scale is uncalibrated, so this is a
model-level result.

## What was run

One run of 96 populations, six noise levels and three ligand contexts on the
same noise increments, at two paired step sizes, to time 300. It took 888
seconds on one CPU thread. Noise acts on G, N and R with chemical-Langevin
scaling by a system size; larger system size means weaker noise. No stochastic
circuit run preceded registration.

## Composition at time 300

Mean fractions over 96 populations (window-averaged activity bands).

| System size | Context | N-dominant | G-dominant | Coactive | N-dominant at 100 |
|---:|---|---:|---:|---:|---:|
| none, 10,000 | all three | 0% | 0% | 100% | 0% |
| 3,000 | Shared pool | 2.5% | 0% | 97.5% | 2.5% |
| 3,000 | Local ring | 0% | 0% | 100% | 0% |
| 3,000 | Clamped | 3.3% | 0% | 96.7% | 3.2% |
| 1,000 | Shared pool | 14.8% | 0% | 85.2% | 14.3% |
| 1,000 | Local ring | 2.1% | 0% | 97.9% | 2.1% |
| 1,000 | Clamped | 44.0% | 0% | 55.7% | 24.1% |
| 300 | Shared pool | 31.2% | 4.5% | 64.3% | 29.8% |
| 300 | Local ring | 26.6% | 0.6% | 72.6% | 22.4% |
| 300 | Clamped | 96.4% | 0% | 3.5% | 70.0% |
| 100 | Shared pool | 47.2% | 46.2% | 5.1% | 44.2% |
| 100 | Local ring | 49.5% | 11.6% | 36.1% | 47.7% |
| 100 | Clamped | 99.9% | 0% | 0% | 91.9% |

![N-dominant fraction over time and composition at time 300](images/noise-formation.png)

## Registered decisions

1. **Formation: met at system size 1,000 and below.** The non-coactive fraction
   reaches 5% in the shared pool at 1,000 (14.8%) and in both communicating
   contexts at 300 and 100. Noise-free rows stay exactly uniform. At 10,000 no
   cell leaves the coactive band; at 3,000 the fraction is 2.5%, below the
   criterion.
2. **Communication: met wherever states form.** The paired N-dominant count
   difference from the clamped control is −0.13 ± 0.06 cells at 3,000,
   −4.68 ± 0.20 at 1,000, −10.43 ± 0.14 at 300 and −8.44 ± 0.08 at 100 (shared
   pool; local ring −0.53, −6.70, −11.17, −8.07).
3. **Regulation criterion: met at 1,000 and 3,000, not evaluable at 300 and 100.**
   The N-count variance ratio to the clamped control is 0.26 (bootstrap 95%
   0.17–0.38) at 1,000 and 0.74 (0.52–0.996) at 3,000 for the shared pool. At
   300 and 100 the ratio exceeds one because the clamped control has saturated
   near 16 of 16 and has almost no variance left. The criterion was badly
   chosen for that regime, and I report it as not met there.
4. **Drift.** From time 100 to 300 the shared-pool N-dominant fraction changes
   by +0.5, +1.4 and +3.0 points at 1,000, 300 and 100. The clamped control
   changes by +19.9, +26.4 and +8.0 points (the last limited by saturation).
   No shared-pool or clamped cell that is N-dominant at 100 has left that band
   at 300; the local ring loses 5 of 344 at 300 and 20 of 732 at 100.

## What this adds

- **Symmetry breaking without an imposed cue.** The earlier studies turned an
  imposed reception difference into states cell by cell. Here identical cells
  separate because of their own fluctuations.
- **Communication does limit composition under noise.** In the cue studies the
  ligand moved the switching threshold only slightly. With noise, cells sit
  near that threshold, so a ligand rise of a few percent (0.0585 to 0.0599 at
  1,000) is enough to stop further conversion. Without it the N-dominant state
  absorbs nearly every cell.
- **Strong noise gives a near-balanced N/G split.** At system size 100 the
  shared pool ends with 47% N-dominant, 46% G-dominant and 5% coactive, with
  6 to 9 N-dominant cells in every population.

Post hoc, not registered: the shared-pool N-count variance is below the
binomial value at the same mean at 1,000, 300 and 100 (1.18 against 2.02, 1.29
against 3.43, 0.52 against 3.99). This points the same way as decision 3 and
avoids the saturated control, but it was chosen after seeing the results.

## Limits

- The system size is not calibrated to molecule numbers, and the composition
  depends strongly on it (2.5% to 47% N-dominant). No value is supported by data.
- The fraction is set mostly within the first 20 to 30 time units, while
  expression rises from zero. Later conversion is slow. This matches the
  cue-timing result and means the starting state matters.
- A limited, stable fraction is not yet proportion regulation. No removal or
  addition was tested under noise.
- Noise acts on G, N and R only. ERK and ligand are deterministic, and negative
  updates are set to zero (0.08% of updates, mostly G near zero in N-dominant
  cells).
- Step-size agreement is at the level of band fractions (largest difference
  0.0046 against a limit of 0.03), not individual switching paths.
- The independent reader reconstructs band fractions, counts and paired
  differences in 90 checks. It is much lighter than the audits of the earlier
  studies, and there is one solver.
- Bands are model activity regions. The resemblance of the system-size-100
  mixture to embryo proportions is not a comparison with data.

## Next decision

The discriminating test is now removal and recovery under noise: remove the
N-dominant cells from shared-pool populations at time 100 and ask whether the
count returns toward its pre-removal value, against matched coactive removal
and untouched controls. The deterministic removal study could only recruit
cells that the imposed gains had already marked. Under noise any coactive cell
can convert, so recovery to the original fraction is possible in principle and
its absence would be informative. Not launched.

## Saved evidence

`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noise-formation-v1`:
`registration.json`, `arrays.npz`, `result.json`, `independent_audit.json`,
`source/`, `noise-formation.png`. Tests: `tests/test_noise_formation.py` (6 pass).
