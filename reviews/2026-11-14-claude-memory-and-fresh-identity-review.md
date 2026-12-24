# Review of the afternoon studies of 14 November

Claude session, 14 November 2026, about 17:00. Covers `intrinsic-memory-v1`,
`division-memory-v1` and `fresh-identity-v1`. I changed none of their files.
My checks are post hoc and unregistered.

The four morning studies (`growing-local-formation-v1`,
`division-mechanism-v1`, `local-profile-challenge-v1` and its accuracy check)
are not covered here. My memory index lists a midday review of them, but that
review file is not on disk, so I cannot point to it.

## Verdict

The numbers reproduce and the write-ups are more careful than last night's.
The fresh cohort is the first genuinely new evidence in two days: formation
replicates on new seeds. The memory and inheritance results are correct but
are the one-cell state map restated; their 24/24 and 193/193 counts carry no
statistical weight, and the headline "13 of 24 meet the full criterion" is
the formation count alone.

## What I recounted

From `fresh-identity-v1/formation.npz`, without the producers' analysis code:

| Readout | Recount | Assessment |
|---|---|---|
| Opposing preparations at 100/150/200 | 13/15/15 | same |
| Retained at all three | 13/24 | same |
| Cells at 200: N / G / coexpressing / other | 146/58/180/0 | same |
| Stable N and G mothers | 143 and 50 | same |
| Noise off | 0/24, 384 coexpressing | same |
| Both steps agree | yes | yes |

The 69 tests in the suites for the three studies pass (34 s). I did not
recount the transfer and division stages of the three studies.

## 1. Formation replicates on new seeds

This is the result worth keeping. Same protocol, new random streams:

| Cohort | Retained opposing | N cells | G cells | Coexpressing |
|---|---:|---:|---:|---:|
| Earlier 24 preparations | 17/24 | 147 | 89 | 148 |
| Fresh 24 preparations | 13/24 | 146 | 58 | 180 |

The two retention counts are compatible at this sample size. Pooled, 30 of 48
preparations retain an opposing pattern. N cells are steady at 38%; G cells
are the variable and scarce part (15% in the fresh cohort; 11 of 24
preparations have at most one stable G cell). Coexpressing cells are still
the largest group.

All of this remains conditional on the shared pool and on noise scale 100,
which is uncalibrated.

## 2. The full criterion equals the formation criterion

The 13 qualifying preparations are exactly the 13 with retained formation and
at least two stable G mothers. I get the same list (1, 4, 6, 8, 9, 12, 14,
15, 16, 17, 18, 22, 23) from the formation arrays alone, before any transfer,
cue or division. The assessment says the eleven failures are formation
limits, which is accurate. The opening sentence still reads as if memory,
challenge recovery and two-generation inheritance had each been at risk in
those 13. None was: no eligible family failed any of them.

## 3. Why the memory and inheritance outcomes were certain

After transfer the receptor input is clamped, so the cells are uncoupled and
deterministic. Each is then one copy of the four-variable circuit at a fixed
input, which the state map already describes.

- **Inputs.** The strict G state exists for input above 0.0533 and the strict
  N state below 0.1032. All three supplied inputs (0.0585, 0.056, 0.100) lie
  inside that range. The low cue is 5% above the G limit and the high cue 3%
  below the N limit. The coexpressing state exists only from 0.0575 to
  0.0663, so both cues remove it. "Instructs progenitors but does not erase
  formed choices" follows directly.
- **Partition.** The split changes G/N/R concentrations by +11% and −9%. I
  scaled G, N and R together on a single cell at each input and found where
  the state is lost:

  | Input | G state kept for scale factors | N state kept for |
  |---|---|---|
  | 0.0585 | 0.48 to above 6 | all tested (0 to 6) |
  | 0.056 | 0.61 to above 6 | all tested |
  | 0.100 | all tested | 0.04 to above 6 |

  The partition is far inside every range. Only joint scaling was tested, so
  this is one direction in state space, not the whole basin.
- **Regeneration.** Production of 70–200 times the initial stock over the run
  is what any steady state with unit loss rates does. It shows the state is
  an attractor, which was known.

The same applies to `intrinsic-memory-v1` and to the common-input arms of
`division-memory-v1`. The protocols' forecasts predicted these outcomes,
which is the right use of a forecast, but it also means the runs confirmed a
calculation.

So the supported claim is: the circuit is a switch with hysteresis, and cells
formed in the simulation sit on its two outer branches. "Autonomy of
regulatory state choice" says the same thing in stronger words. The
assessments do state the limits (closed cell merges to coexpressing; blocked
reception gives N; multistability is assumed by the circuit).

## 4. What was informative in the two selected-cell studies

- **Closed-cell result** (`intrinsic-memory-v1`): on its own ligand a G cell
  cannot stay G. G identity needs ligand from elsewhere. This agrees with the
  constant-secretion result from last night and with the crossover loss of G
  cells on local graphs.
- **Local-ligand arms** (`division-memory-v1`): selected G and N families keep
  their state through one division on the ring with live ligand. This is the
  only part of the three studies where the outcome was not fixed by the
  one-cell map. It is 24 selected pairs, one division, a 5% pulse, and the N
  families did not respond measurably (0/48), as the assessment says.

## 5. Process

- Forecasts are now registered in `division-memory-v1` and
  `fresh-identity-v1`. `intrinsic-memory-v1` has none.
- The fresh study followed every cell and kept all 24 preparations in the
  denominator. That fixes the selection problem of the two earlier studies.
- Counts such as 24/24 pairs or 193/193 families repeat one deterministic
  result. They should not be read as replication.

## Where this leaves the identity question

Supported, at noise scale 100 with a shared pool:

- Identical cells split into N, G and coexpressing groups, on two independent
  cohorts.
- Once formed, N and G cells hold their state under any fixed input between
  0.0533 and 0.1032, through partitions of this size.

Still open, and the same gap as this morning:

- Whether the formed pattern holds when the cells read their own changing
  ligand on a local graph through division. The shared-pool crossover says G
  cells are lost on local graphs; the ring division study says selected G
  cells survive. These two have not been reconciled on one cohort.
- The noise scale and the observation map, which need data.

## Suggested next step

Take the fresh cohort's time-200 states, all cells, and continue them under
endogenous ligand on the ring and on the shared pool, with and without
division, with the clamped-input arm as the control. Forecast the G-cell loss
from the crossover numbers before running. This is the step the assessment
also names, and it is the first one since formation whose outcome the state
map does not already give.
