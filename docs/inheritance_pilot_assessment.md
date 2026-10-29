# Completed 16-to-32 chemical inheritance pilot

**Chemical heterogeneity survives one further generation, but maternal high/low
roles are only partly retained.** This is a bounded result in one existing
history (1101), with feedback off and the original zero-basal kinetics. It is
not biological lineage identity, autonomous commitment, or a population rate.

[Registered protocol](inheritance_pilot.md),
[assessment record](inheritance_pilot_assessment.json),
[separate saved-data audit](../archive/study-reviews/2026-10-28-inheritance-pilot/review.json).

The six trajectories finished on **28 October 2026 at 16:47:47 EDT**, after
6 h 13 min 31 s of coordinator execution. No simulation time remains. The
saved-data audit passed in 62 s. No follow-up simulation was launched.

## Design and outcomes

All paths start from the same accepted feedback-off t258 state. Three
conditions use two timesteps, 0.001875 and 0.0009375, through t318. The dividing
paths complete all sixteen progressive cleavages by elapsed 3.452, leaving
more than 56 units after the last division. Late scores average elapsed 48–60.
These are six numerical trajectories within **one existing history**, with
zero newly sampled histories. The imposed staggered schedule is an intervention.

The score is log activator minus its contemporaneous across-cell mean. A late
score above 0.1 is high, below −0.1 is low, and otherwise unresolved. Retention
compares that role with the source mother; comparison with the mother's role
immediately before division gives the same primary retention fraction.

| Condition | Retain source/mother role | Switch role | Unresolved | Mean late SD(log activator), refined clock |
| --- | ---: | ---: | ---: | ---: |
| No division | 16/16 | 0 | 0 | 1.62876 |
| Division, zero partition noise | 20/32 | 11 | 1 | 1.38515 |
| Division, standard partition noise | 20/32 | 11 | 1 | 1.38515 |
| Frozen postdivision geometry, either noise condition | 19/32 | 11 | 2 | 1.33054 |

Both integration clocks agree on every late role at each registered threshold.
For each moving division condition, six mothers have both daughters retaining
their role, eight have one retaining it, and two have neither. The six fully
retained families are low-state mothers. Among descendants of high mothers,
6/16 remain high and 10/16 become low. Among descendants of low mothers,
14/16 remain low, one becomes high and one is unresolved.

The continuous score distribution matters: retention is 20/32 at deadbands 0.05
and0.1, but 15/32 at 0.2, where nine daughters are unresolved. The main conclusion
is partial, threshold-dependent role retention alongside persistent contrast;
62.5% is not an intrinsic biological inheritance probability.

## Partition noise and subsequent context

The noise intervention was applied: standard-noise event draws are nonzero,
whereas zero-noise draws vanish. Geometry and contact operators match exactly
between these two conditions at each clock. Chemical paths differ transiently
by up to 0.01385 in log concentration, around elapsed 16.8, then approach the same
endpoint to about 5.1e-15 in log concentration. The same late classifications
therefore do not mean that the perturbation was absent or had no transient effect.

Freezing the actual 32-cell geometry at elapsed 12 and evolving all chemical
compartments gives 19/32 retained roles. Five daughter classifications differ
between frozen and moving geometry: two resolved high/low changes and three
changes involving an unresolved classification. Both settings show substantial
reorganization. This control isolates subsequent remodeling; it does not isolate
geometry changes during cleavage or the chemical evolution before elapsed 12.

Sibling mean squared score difference is 4.299, compared with 4.405 for unrelated
cells matched on volume and transport strength. This small descriptive difference
does not establish strong sibling similarity. The whole-family permutation tail
is 0.0218 at the primary threshold, conditional on this network and labeling;
neither cells nor these permutations supply additional independent histories.

## Numerical assessment and scope

All six short segments and six full windows pass; all three short and three
full-window timestep comparisons pass. Initial/live-furrow/postdivision
CPU/original-GPU comparisons and exact eight-step restart checks pass at both
clocks in the zero-noise condition. Those recorded reference checks were verified
by the saved-data audit, not rerun by it.

- Maximum paired chemical-log error: 0.003774, below 0.01.
- Maximum relative operator error: 0.002092, below 0.01; paired relative volume
  error 4.17e-5, below 0.005. No unmatched observation or cell correspondence.
- Maximum abscission-time difference: 0.001875, below 0.05.
- Maximum volume error 1.843%, minimum equivalent radius 6.731 grid intervals,
  no clipping; all daughter fields connected.
- Maximum event chemical-amount jump 2.22e-16; maximum measured occupancy-volume
  jump 1.20e-10. Boundary occupancy remains below 2.09e-8.
- Separate audit checks all pinned inputs/code and result checkpoint hashes,
  reconstructs volumes, centers, transport and connectivity from all twelve
  short/final phase fields, recomputes paired errors and late role counts,
  verifies ancestry and event amounts, and confirms frozen trajectories with
  BDF (maximum log disagreement 1.90e-7, below 1e-5).

This supports the scoped feedback-off 16-to-32 adapter on the tested source,
grid, clocks, schedule and horizon. It does not qualify 64 cells, mechanical
feedback during division, another kinetic law, spatial convergence, a fresh
developmental cohort or ongoing division while the initial pattern forms.
The simulator's original completion summary remains unchanged; this assessment
records the subsequent saved-data review.
