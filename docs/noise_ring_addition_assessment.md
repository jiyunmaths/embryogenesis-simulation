# A pair of N-dominant neighbours is stable on the ring; reversion needs N-dominant cells on both sides

12 November 2026. Protocol: `noise-ring-addition-v1`. Written by Claude
(Fable 5.2) at the user's request. [Method](noise_ring_addition.md),
[protocol](noise_ring_addition_protocol.json).

**The registered test does not support reversion on contact. An N-dominant cell
inserted beside an isolated N-dominant host stays N-dominant, and so does the
host: no pair loses a member in 93 populations at system size 300, and 2 of 95
do at system size 100, the same as when the cell is inserted away from
N-dominant cells. My forecast (35 to 70% of pairs losing a member) was wrong.
Reanalysing the ring removal data shows why: the cells that reverted there were
flanked by N-dominant cells on both sides.** One numerical gate failed (site
choice differs between the two step sizes in four populations); the primary
result is identical at both step sizes. The noise scale is uncalibrated.

## What was run

The 96 ring populations of `noise-formation-v1` at system sizes 300 and 100
were regenerated to time 100 (bitwise equal to the saved parent states). One
cell was inserted per population in four ways, with an untouched branch, and
all were followed to time 300 at two paired step sizes. One run, 405 seconds
on one CPU thread. No insertion run preceded registration. Eligible
populations: 93 and 95.

## Results at time 300

| Readout | Size 300 | Size 100 |
|---|---:|---:|
| Pairs losing a member, N-dominant inserted beside host | 0 of 93 | 2 of 95 |
| Pairs losing a member, N-dominant inserted apart | 0 of 93 | 2 of 95 |
| Members lost, beside minus apart (paired) | 0.00 ± 0.00 | 0.00 ± 0.015 |
| Host not N-dominant, untouched | 0 | 0 |
| Host not N-dominant, coactive inserted beside | 0 | 1 |
| Inserted coactive cell now N-dominant, beside host | 0 of 93 | 9 of 95 |
| Inserted coactive cell now N-dominant, apart | 9 of 93 | 68 of 95 |

Flanking host cells (two per population; none was N-dominant at time 100):

| Flank cells | Size 300: new G-dominant (untouched) | Size 300: new N-dominant (untouched) | Size 100: new G-dominant (untouched) | Size 100: new N-dominant (untouched) |
|---|---:|---:|---:|---:|
| Outer neighbours of the N-dominant pair | 8 (2) of 186 | 0 (0) | 73 (25) of 190 | 1 (3) |
| Neighbours of the N-dominant cell inserted apart | 2 (0) of 186 | 1 (9) | 51 (6) of 190 | 5 (15) |
| Neighbours of the coactive cell inserted apart | 0 (0) of 186 | 13 (9) | 33 (6) of 190 | 11 (15) |

Change in the hosts' N-dominant count per population against untouched:
−0.00 ± 0.02 and −0.05 ± 0.02 (N beside), −0.10 ± 0.03 and −0.13 ± 0.03
(N apart), +0.10 ± 0.03 and +0.26 ± 0.05 (coactive beside), +0.05 ± 0.03 and
−0.04 ± 0.03 (coactive apart), at system sizes 300 and 100.

![Fraction of hosts and inserted cells that are N-dominant over time](images/noise-ring-addition.png)

## Registered decisions

1. **Reversion on contact: not supported.** The paired difference in members
   lost is zero at both sizes. Members of a pair settle slightly lower (N about
   1.82 against 1.84) in higher ligand (0.094 against 0.084) and stay in band.
2. **Graph control: clean.** Inserting a coactive cell beside the host leaves
   the host N-dominant (0 and 1 lost).
3. **Compensation: small, and through neighbours.** An inserted N-dominant
   cell is not trimmed. Its neighbours stop becoming N-dominant and, at system
   size 100, turn G-dominant (73 against 25, and 51 against 6). Hosts'
   N-dominant counts fall by about 0.1 cell where the cell is inserted apart,
   so the population ends with close to one extra N-dominant cell.

## Numerical gates

- Finite values, preparation match (gap 0) and step-size agreement of the
  primary readout (gap 0.0001, limit 0.05): pass.
- **Identical site choice at both step sizes: fail.** Nine site entries differ,
  in two populations at each system size, and one population is eligible at
  the fine step only. Marginal cells fall in different bands at the two step
  sizes. I set the limit at zero and it was not met. The primary readout is
  0.00 at both step sizes, so the conclusion does not depend on it, but the
  run is not numerically qualified as registered.

## Post hoc reanalysis of the ring removal data (not registered)

In the coactive-removal branch of `noise-ring-removal-v1`, original N-dominant
cells sorted by their N-dominant neighbours after the ring closed:

| N-dominant neighbours after closing | Size 300: reverted | Size 100: reverted |
|---:|---:|---:|
| 0 | 0 of 172 | 0 of 24 |
| 1 | 0 of 112 | 3 of 124 |
| 2 | 25 of 44 | 76 of 124 |

Every reversion at system size 300, and 76 of 79 at 100, is a cell with
N-dominant cells on both sides. One N-dominant neighbour is harmless. The
earlier statement that cells reverted when they "gained an N-dominant
neighbour" was too coarse. This insertion run only ever gave a cell one
N-dominant neighbour, so it could not produce the effect.

## What this changes

- A pair of adjacent N-dominant cells is stable at these noise levels. A cell
  flanked by two N-dominant cells is not (post hoc; about 57 to 61% revert).
- On the ring, an added N-dominant cell is absorbed, as in the shared pool:
  it is not removed, and neighbours shift toward G-dominant instead.
- "Committed cells do not revert" now reads: not from one N-dominant
  neighbour or from added cells; they can when enclosed by N-dominant cells.

## Limits

- The system size has no calibration.
- One inserted cell per population; larger doses and runs of three or more
  were not tested prospectively.
- At system size 100 the apart site usually has an N-dominant cell two steps
  away, so "apart" is weaker there.
- The inserted cell is an exact copy with fresh noise.
- The both-sides finding is post hoc for the second time; it needs its own
  registered test.
- The independent check is a plain-loop recount of 52 values (all match), not
  a full audit.

## Saved evidence

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noise-ring-addition-v1`
(`registration.json`, `fine.npz`, `coarse.npz`, `result.json`, `source/`).
Result SHA-256:
`7b242789eeaf863069eb7467d61e4316a916f5a7fa4763ed16f3196c22578e66`.
Five unit tests in `tests/test_noise_ring_addition.py`. No follow-up
launched; nothing committed.
