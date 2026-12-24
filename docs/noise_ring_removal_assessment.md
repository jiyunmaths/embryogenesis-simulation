# On the ring, removed N-dominant cells are replaced next to the gap, and N-dominant cells brought together revert

12 November 2026. Protocol: `noise-ring-removal-v1`. Written by Claude
(Fable 5.2) at the user's request. [Method](noise_ring_removal.md),
[protocol](noise_ring_removal_protocol.json).

**Replacement does not need a shared pool. After every N-dominant cell is
removed from a noise-formed ring population and the ring closes, surviving
cells convert: fully at system size 100 and about 70% of the way at system
size 300 by time 300. Before removal, the neighbours of an N-dominant cell
almost never convert; after removal they convert at the same rate as cells far
from any gap. Unlike in the shared pool, N-dominant cells can revert: when
coactive removal makes two of them neighbours, about a quarter to a third
leave the N-dominant band.** All numerical gates pass. One of the three
registered criteria (locality) is not met as written. The noise scale is
uncalibrated, so this is a model-level result.

## What was run

The 96 ring populations of `noise-formation-v1` at system sizes 300 and 100
were regenerated to time 100 (bitwise equal to the saved parent states), then
forked into four branches on the same noise and followed to 300 at two paired
step sizes. One run, 335 seconds on one CPU thread. No ring removal run
preceded registration.

Eligible populations: 94 of 96 at system size 300 (two had no N-dominant cell)
and 96 of 96 at 100. The coactive control had a full match in 92 and 40.

## Results

| Readout | Size 300, time 200 | Size 300, time 300 | Size 100, time 200 | Size 100, time 300 |
|---|---:|---:|---:|---:|
| N-dominant cells removed (total) | 344 | 344 | 732 | 732 |
| New N-dominant survivors | 90 | 145 | 380 | 388 |
| Same cells converting in the untouched branch | 42 | 68 | 37 | 48 |
| Paired excess per population | 0.51 ± 0.07 | 0.82 ± 0.08 | 3.57 ± 0.07 | 3.54 ± 0.08 |
| Mean recovery ratio | 0.44 | 0.71 | 1.01 | 1.03 |
| N-dominant fraction of survivors (mean of populations) | 7.7% | 12.6% | 47.4% | 48.3% |
| Pre-removal fraction | 22.9% | 22.9% | 47.7% | 47.7% |
| Populations within half a cell of target | 12 | 20 | 54 | 60 |
| Populations above target by more than half a cell | 4 | 10 | 20 | 20 |
| New N-dominant with noise switched off | 6 | 6 | 150 | 150 |

At system size 300 the mean recovery ratio (0.71) is higher than the ratio of
the mean fractions (12.6% against 22.9%, or 0.55), because populations with
few removed cells have small targets and weigh equally in the mean.

![N-dominant fraction of living cells in each branch, and conversions by number of removed neighbours](images/noise-ring-removal.png)

The coactive curve in the figure includes populations with a partial match;
the coactive numbers below use only the fully matched subset.

### Where the conversions occur (time 300)

| Removed immediate neighbours | Cells (size 300) | Newly N-dominant after removal | Same cells untouched | Cells (size 100) | Newly N-dominant after removal | Same cells untouched |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 631 | 82 (13.0%) | 68 (10.8%) | 42 | 22 (52%) | 29 (69%) |
| 1 | 468 | 51 (10.9%) | 0 | 394 | 175 (44%) | 19 (4.8%) |
| 2 | 61 | 12 (19.7%) | 0 | 368 | 191 (52%) | 0 |

By ring distance at system size 300: distance 1, 63 of 529 against 0
untouched; distance 2, 35 of 291 against 22; distance 3 or more, 47 of 340
against 46. The excess over the untouched branch is 63, 13 and 1 cells.

Before removal, N-dominant cells avoid each other: 49 adjacent pairs against
76 expected under random placement at system size 300, and 167 against 329 at
100.

## Registered decisions

1. **Recruitment: met at both sizes.** The paired excess is about 10 standard
   errors at system size 300 and 47 at 100.
2. **Restoration: partial at 300, restored at 100.** The mean recovery ratio at
   time 300 is 0.71 and 1.03. At system size 300 it rose from 0.44 to 0.71
   between times 200 and 300 and had not levelled off, so the horizon limits
   that reading. At 100 recovery is complete by about time 125.
3. **Locality: not met as registered.** The criterion compared the fraction
   newly N-dominant among survivors with a removed neighbour against those
   without. The difference is −0.005 ± 0.020 at system size 300 (93
   populations) and −0.055 ± 0.093 at 100 (33 populations). The criterion was
   poorly chosen: it ignores that cells far from any gap convert anyway in
   this slowly drifting ring.
4. **Noise dependence.** With noise off, 6 survivors convert at system size 300
   and 150 at 100. Of the 150, 136 had both neighbours removed.
5. **Coactive removal.** Original N-dominant cells revert: 25 of 328 at system
   size 300 and 79 of 272 at 100 are no longer N-dominant at time 300, against
   5 and 5 of the same cells untouched. The N-dominant fraction of living
   cells stays raised (31.7% against 26.6%, and 52.8% against 47.2%).

## Post hoc analyses (not registered)

- **Excess conversion is local.** Subtracting the untouched branch cell by
  cell, the excess fraction is 0.118 ± 0.014 for survivors with a removed
  neighbour and 0.024 ± 0.008 for those without at system size 300 (difference
  0.094 ± 0.018). At 100 it is 0.433 ± 0.017 against −0.177 ± 0.077. Removal
  lifts the suppression next to the gap; it does not make those cells convert
  faster than undisturbed cells elsewhere.
- **Reversion follows new N-dominant contacts.** In the coactive-removal
  branch, of N-dominant cells that gained an N-dominant neighbour when the
  ring closed, 21 of 95 revert at system size 300 and 75 of 207 at 100 (0 and
  1 of the same cells untouched). Of those that gained none, 4 of 233 and 4 of
  65 revert, the same as untouched (5 and 4).

## Against the forecast

- Recovery at system size 300: forecast 0.8 or more, observed 0.71. Wrong at
  this horizon.
- Recovery at 100, fewer adjacent pairs than random, and some conversion with
  noise off: as forecast.
- Conversions concentrated next to removed cells: wrong as stated, right for
  the excess.
- I did not forecast reversion of N-dominant cells.

## What this changes

The shared-pool studies suggested that committed cells never revert and that
compensation runs only through uncommitted cells. On the ring that does not
hold: an N-dominant cell holds its neighbours out of the N-dominant band, and
two N-dominant cells forced together are unstable. The ring behaves as a
short-range lateral-inhibition pattern with noise-driven repair. Composition
is restored at system size 100 and is still recovering at 300.

## Limits

- The system size has no calibration; every rate depends on it.
- The ring is one-dimensional with two neighbours per cell; it is not an
  embryo contact network.
- The closing rule is a modelling choice. Leaving an empty gap would give
  different contacts.
- The coactive control removes the lowest-index cells; its positions are not
  matched to the N-dominant cells. At system size 100 only 40 populations have
  a full match.
- The reversion and local-excess findings are post hoc and need a registered
  test before they are relied on.
- The independent check is a plain-loop recount of 44 totals (all match), not
  a full audit.

## Saved evidence

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noise-ring-removal-v1`
(`registration.json`, `fine.npz`, `coarse.npz`, `result.json`, `source/`).
Gates: fine/coarse fraction gap 0.0041 (limit 0.03); preparation gap 0.
Coarse-step recovery ratios 0.71 and 1.02. Result SHA-256:
`615febcd72da87556616954e9541f8b57d20147535f15487758614db49ebb3ee`.
Six unit tests in `tests/test_noise_ring_removal.py`. No follow-up launched;
nothing committed.

## Later note (12 November, after `noise-ring-addition-v1`)

The registered insertion test did not support reversion from a single
N-dominant contact. Reanalysis of this run's data shows the reverting cells
had N-dominant cells on both sides after closing (25 of 44 and 76 of 124)
against 0 of 112 and 3 of 124 with one. See the
[insertion assessment](noise_ring_addition_assessment.md).
