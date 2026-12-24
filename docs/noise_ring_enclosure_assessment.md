# An N-dominant cell enclosed by N-dominant cells reverts; with one such neighbour it does not

**Numerical follow-up:** the [common-start timestep/boundary check](noise_enclosure_numerics_assessment.md)
passes on a fixed 24-preparation subset. This supports the enclosure response
conditionally and does not refine the initial noise-driven formation or replace
the full-cohort rates below.

12 November 2026. Protocol: `noise-ring-enclosure-v1`. Written by Claude
(Fable 5.2) at the user's request. [Method](noise_ring_enclosure.md),
[protocol](noise_ring_enclosure_protocol.json).

**The registered test supports reversion when enclosed. With an N-dominant
copy inserted on each side, the host leaves the N-dominant band in 56 of 93
populations at system size 300 and 88 of 95 at system size 100 by time 300.
With the same two copies placed so that the host has only one N-dominant
neighbour, no host is lost. The lost member is the middle cell in every case
at system size 300.** All numerical gates pass. The noise scale is
uncalibrated, so this is a model-level result.

## What was run

The 96 ring populations of `noise-formation-v1` at system sizes 300 and 100
were regenerated to time 100 (bitwise equal to the saved parent states). Two
cells were inserted per population in three ways, with an untouched branch,
and all were followed to time 300 at two paired step sizes. Sites were chosen
once from the fine-step bands. One run, 347 seconds on one CPU thread. No
enclosure run preceded registration. Eligible populations: 93 and 95.

## Results

| Readout | Size 300, time 200 | Size 300, time 300 | Size 100, time 200 | Size 100, time 300 |
|---|---:|---:|---:|---:|
| Host not N-dominant, enclosed | 32 of 93 | 56 of 93 | 74 of 95 | 88 of 95 |
| Host not N-dominant, one side | 0 | 0 | 0 | 0 |
| Host not N-dominant, coactive both sides | 0 | 0 | 0 | 0 |
| Host not N-dominant, untouched | 0 | 0 | 0 | 0 |
| Paired difference, enclosed minus one side | 0.34 ± 0.05 | 0.60 ± 0.05 | 0.78 ± 0.04 | 0.93 ± 0.03 |
| Enclosed runs with all three N-dominant | 61 | 37 | 17 | 1 |
| Enclosed runs that lost an end cell | 0 | 0 | 4 | 6 |

Band of the lost hosts at time 300: 48 coactive, 1 G-dominant and 7 other at
system size 300; 71 coactive, 10 G-dominant and 7 other at 100. No run of
three lost two members.

![Fraction of hosts that are N-dominant in each branch, and members of the enclosed run](images/noise-ring-enclosure.png)

The loss is gradual. The fraction of enclosed hosts still N-dominant is 100%
at time 120, 85% at 150, 65% at 200 and 40% at 300 at system size 300, and
88%, 51%, 19% and 6% at the same times at system size 100. At system size 300
it had not levelled off.

## Registered decisions

1. **Reversion when enclosed: supported at both sizes.** The paired difference
   at time 300 is about 12 standard errors at system size 300 and 34 at 100.
2. **Which member: the middle one.** All 56 losses at system size 300 and 88
   of 94 at system size 100 are the middle cell. Six end cells are lost at
   100.
3. **Graph control: clean.** With coactive cells on both sides no host is
   lost, so two new neighbours alone do not cause reversion.

## Against the forecast

I forecast 40 to 60% of enclosed hosts lost at both sizes. System size 300
gives 60%, at the top of the range and still rising. System size 100 gives
93%, above the range. End cells staying N-dominant and the one-side host
surviving are as forecast.

## Other observations (registered readouts, descriptive)

- **Compensation by the population.** Hosts' N-dominant count falls by 0.58 ±
  0.05 and 0.91 ± 0.03 per population in the enclosed branch, against 0.11 ±
  0.03 and 0.16 ± 0.04 with one side. Two N-dominant cells were added, so the
  enclosed population ends about 1.4 and 1.1 cells above untouched; the
  one-side population ends about 1.9 and 1.8 above.
- **Neighbours of a pair turn G-dominant.** In the one-side branch the host's
  two original neighbours become G-dominant in 21 of 186 and 101 of 190 cases
  (untouched 2 and 25).
- **Coactive cells beside the host are held coactive.** 186 of 186 at system
  size 300 and 166 of 190 at 100 stay coactive; the host's outer neighbours,
  now one step further from it, become N-dominant more often (8 and 45
  against 0 and 3 untouched).

## What the ring studies now show

1. Removed N-dominant cells are replaced, and the excess conversions sit next
   to the gaps (removal study; the locality criterion was not met as
   written).
2. One N-dominant neighbour does not destabilise an N-dominant cell
   (insertion study, registered).
3. Two N-dominant neighbours do (this study, registered). A run of three
   loses its middle cell and becomes N, coactive, N.

So on the ring the pattern corrects in both directions through short-range
ligand exchange, and committed N-dominant cells can revert. In the shared pool
they did not revert in any test.

## Limits

- The system size has no calibration; the reversion rate depends strongly on
  it (60% against 93% by time 300).
- At system size 300 the loss had not levelled off by time 300.
- Inserted cells are exact copies of the host with fresh noise; the three
  cells start identical.
- A ring has two neighbours per cell. In an embryo a cell has more, so
  "enclosed" has no direct counterpart; the fraction of N-dominant neighbours
  may be the relevant quantity, and that is untested.
- Nineteen cell-band assignments at time 100 differ between the two step
  sizes; sites were fixed from the fine step, as registered.
- The independent check is a plain-loop recount of 40 values (all match), not
  a full audit.

## Saved evidence

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noise-ring-enclosure-v1`
(`registration.json`, `fine.npz`, `coarse.npz`, `result.json`, `source/`).
Gates: host-loss fraction gap between step sizes 0.022 (limit 0.05);
preparation gap 0. Coarse step: 55 of 93 and 87 of 95 enclosed hosts lost; 2
and 2 one-side hosts lost. Result SHA-256:
`dc56187cb231380fd5e974246aa97b5628e11d32de2b5ea9878862b72c6af0dd`.
Four unit tests in `tests/test_noise_ring_enclosure.py`. No follow-up
launched; nothing committed.
