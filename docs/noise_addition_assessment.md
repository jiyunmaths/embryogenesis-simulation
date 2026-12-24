# Added N-dominant cells are not trimmed; host cells turn G-dominant instead

12 November 2026. Protocol: `noise-addition-v1`. Written by Claude (Fable 5.2)
at the user's request. [Method](noise_addition.md),
[protocol](noise_addition_protocol.json).

**When N-dominant cells are added to a noise-formed shared-pool population, no
N-dominant cell reverts, host cells stop becoming N-dominant, and coactive host
cells turn G-dominant in numbers that grow with the dose. Adding coactive cells
does the opposite: more cells become N-dominant.** All registered gates pass.
The noise scale is uncalibrated, so this is a model-level result.

## What was run

The 96 shared-pool populations of `noise-formation-v1` at system sizes 1,000,
300 and 100 were regenerated to time 100 (bitwise equal to the parent states)
and forked into five branches with identical host noise, then followed to 300
at two paired step sizes. One run, 738 seconds on one CPU thread. No addition
run preceded registration. Eligible populations (at least one N-dominant and
one coactive cell at time 100): 93, 94 and 65.

## Host response at time 300

Totals over eligible populations; 16 host cells each.

| System size | Branch | Hosts newly N-dominant | Hosts newly G-dominant | Whole population N / G / coactive |
|---:|---|---:|---:|---|
| 1,000 | Untouched | 5 | 0 | 15% / 0% / 85% |
| 1,000 | +4 N-dominant | 0 | 14 | 32% / 1% / 68% |
| 1,000 | +8 N-dominant | 0 | 217 | 43% / 10% / 47% |
| 1,000 | +4 coactive | 10 | 0 | 12% / 0% / 88% |
| 1,000 | +8 coactive | 15 | 0 | 11% / 0% / 89% |
| 300 | Untouched | 21 | 21 | 31% / 4% / 66% |
| 300 | +4 N-dominant | 0 | 394 | 44% / 23% / 34% |
| 300 | +8 N-dominant | 0 | 969 | 53% / 44% / 3% |
| 300 | +4 coactive | 50 | 5 | 27% / 2% / 71% |
| 300 | +8 coactive | 78 | 5 | 25% / 2% / 73% |
| 100 | Untouched | 45 | 165 | 45% / 45% / 8% |
| 100 | +4 N-dominant | 3 | 293 | 53% / 47% / 0% |
| 100 | +8 N-dominant | 3 | 296 | 61% / 39% / 0% |
| 100 | +4 coactive | 86 | 145 | 45% / 44% / 10% |
| 100 | +8 coactive | 97 | 126 | 44% / 40% / 15% |

![Whole-population composition at time 300 in each branch](images/noise-addition.png)

## Registered decisions

1. **Trimming: none.** No original N-dominant host cell left its band (0 of 219,
   442 and 425). Of 3,024 added N-dominant cells, one changed band.
2. **Recruitment: suppressed at every level.** Host cells newly N-dominant fall
   to 0, 0 and 3. The paired difference from untouched is −0.05 ± 0.02,
   −0.22 ± 0.05 and −0.65 ± 0.09 cells per population. At 1,000 this only just
   exceeds two standard errors, because there is little recruitment to suppress.
3. **G-ward response specific to N-dominant addition: met in five of six
   conditions.** Against coactive addition at the same dose, hosts newly
   G-dominant per population are +0.15 ± 0.11 (1,000, dose 4; not met),
   +2.33 ± 0.41 (1,000, dose 8), +4.14 ± 0.36 and +10.26 ± 0.20 (300), and
   +2.28 ± 0.19 and +2.62 ± 0.24 (100, where few coactive hosts remain).

**Forecast check.** No reversion and suppressed recruitment held. I forecast
little or no G-ward response at system size 1,000 or at dose 4. That was wrong
for dose 8 at 1,000 and for dose 4 at 300: the response is stronger than I
expected.

## What this adds

- **Compensation runs through the uncommitted cells, in both directions.**
  Too few N-dominant cells: coactive cells become N-dominant (removal study).
  Too many: coactive cells become G-dominant and none becomes N-dominant.
  Committed cells of either kind do not revert.
- **The response is graded by dose and noise.** At system size 300, eight added
  N-dominant cells convert almost every coactive host, leaving 53% N-dominant,
  44% G-dominant and 3% coactive.
- **Dilution is partly corrected.** Adding coactive cells lowers the N-dominant
  fraction, and extra cells then convert (78 hosts against 21 at 300), though
  the fraction at time 300 is still below the untouched value (25% against 31%).

From memory and not checked against a source: chimera experiments that add
embryonic stem cells report host cells shifting toward primitive endoderm. The
direction here is the same. That is a qualitative resemblance, not a
comparison with data.

## Limits

- The system size is uncalibrated and the size of every effect depends on it.
- Shared pool only. The local ring, where ligand acts on neighbours, is untested
  for removal and addition.
- Added cells are exact copies of existing cells with fresh noise, a declared
  intervention rather than a model of a chimera.
- At system size 100 only 65 populations were eligible and few coactive hosts
  remained, so that level is close to a ceiling.
- One stochastic solver at two step sizes (largest band-fraction difference
  0.012 against a limit of 0.03). My independent recount reproduces the host
  totals in all 15 conditions; there is no separate audit.
- Bands are model activity regions, not measured lineages.

## Next decision

The three noise studies give a consistent model-level picture in the shared
pool. Two gaps limit what can be claimed, and neither is launched:

1. **Local transport.** Repeat removal and addition on the ring, where the
   formation run showed weaker and slower state selection.
2. **System-size calibration.** Needs the observation map between model
   activity and measured fluorescence.

## Saved evidence

`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noise-addition-v1`:
`registration.json`, `fine.npz`, `coarse.npz`, `result.json`, `source/`,
`noise-addition.png`. Tests: `tests/test_noise_addition.py` (3 pass).
