# Moving-mechanics interim review — 27 October 2026, 17:00 EDT

The job is running normally. **13/24 full paths and 6/12 full-window timestep
pairs are complete.** All 24 CPU/original-GPU start comparisons and all twelve
six-unit timestep comparisons passed before the longer stage began. This is
three existing independent histories, with conditions and timesteps nested
within each history.

History 1101 has finished all four conditions at both timesteps. History 1102
has finished passive and adhesion conditions at both timesteps, plus polarity
at the coarser timestep. Its refined polarity path is at elapsed 36/60. Its
combined condition and all of history 1103 have completed the six-unit screen
but have not begun their longer continuations. Approximately **60.3% of the
planned scientific integration steps** have been completed.

## Provisional scientific findings

The completed history 1101 comparisons do not pass the registered sorting or
additional-shape screens. Adhesion changes the strengths of contacts, but
neighbors remain chemically contrasting and no durable contacts are gained
or lost at the simulated contact cutoff.

| History 1101 condition | Final fixed-score Moran's I | Final axis ratio | Axis-ratio excess over passive |
| --- | ---: | ---: | ---: |
| Passive | -0.5173 | 1.4336 | 0 |
| Adhesion | -0.4138 | 1.4375 | 0.0039 |
| Polarity | -0.5209 | 1.4365 | 0.0029 |
| Combined | -0.4147 | 1.4399 | 0.0062 |

These are refined-clock results at elapsed 60 (physical time 318), starting
from the same mature physical-time-258 state without resetting chemistry.
Fixed-score I follows the initial chemical scores attached to the same cell
IDs. Negative values indicate contrasting neighbors, whereas the registered
sorting screen requires positive values and durable contact rearrangement.
In history 1101, topology-based I remains negative at all three diagnostic
cutoffs. The combined condition's late axis-ratio excess is only
0.0052–0.0062, below the required 0.05. Its pre-existing elongation therefore
does not establish induced shape symmetry breaking.

History 1102 provides a second completed adhesion comparison: final I is
-0.3899 versus -0.4897 in passive, again with no durable gained or lost
contacts. Its final axis-ratio excess is 0.0071, also below 0.05. Its other
long comparisons remain incomplete, and history 1103 has only short-window
results. No three-history conclusion is yet available.

Chemical heterogeneity remains substantial in the completed refined paths:
SD(log activator) is 1.63–1.73 at the endpoint. For history 1101, total
conductance falls 5.1% in passive, 6.6% with adhesion, 14.8% with polarity and
15.6% in the combination. Together, the observations suggest contact
reweighting and chemical adjustment within the existing neighbor network,
without demonstrated sorting at these settings over this window. This does
not rule out sorting under different conditions or longer times.

## Numerical assessment

All completed full-window pairs pass. Their maximum chemical-log discrepancy
is 5.39e-6 (limit 0.01), and maximum relative transport discrepancy is 6.27e-6
(limit 0.01). There are no sampled contact-support mismatches between paired
timesteps. Completed endpoints passed the eight-step exact restart probes.

Across currently available records, maximum relative cell-volume error is
1.058%, minimum resolved radius is 8.51 voxels, phase clipping is zero,
boundary occupancy is at most 1.62e-9, and transport conservation residual
is at most 8.88e-16. Saved cells remain connected and lineage is unchanged.

A separate read-only NumPy calculation reproduced the saved weighted and
unweighted Moran scores, position moments, axis ratios, chemical spread,
conductance totals and conservation residuals from the observation arrays.
Largest discrepancy is 8.88e-16. Completed history-file hashes and durable
contact counts agree with the runner's reports. This interim check does not
replace final checkpoint review or establish spatial convergence.

## Remaining time

Completed elapsed-6-to-60 segments take a median **19.0 minutes** at
dt=0.001875 and **36.9 minutes** at dt=0.0009375. At the snapshot, the active
path has approximately 17 minutes left, followed by five paths at each
timestep. Including five minutes for restores, comparisons and reporting
gives **about five hours remaining**, with central completion around
**22:00 EDT on 27 October**. A practical conditional range is **21:45–22:30**,
assuming similar machine load and no failed gates. Human final assessment
will follow completion.

Evidence: [timestamped snapshot](2026-10-27-moving-mechanics-interim-170000.json),
[registered protocol](../moving_mechanics.md), and
[read-only calculation](../../archive/study-reviews/2026-10-27-moving-mechanics/interim.py).
The running experiment and its registered thresholds were not modified.
