# Cavity volume at sustained exposure of original inner lineages

Use the 1401 and 1402 faster-clock control checkpoints saved at the first
64-cell frame, time 16.625. Each history uses the same complete state for all
arms and both mechanical steps, 0.125 and 0.0625. The finer step refines the
continuation from that checkpoint. Earlier development comes from the coarse
archive. Keep the pinned equations, the BDF chemistry tolerances, the division
schedule and the physical strength of relaxation. Follow through time 25.625,
at least one model unit after the first 128-cell sample at each step.

The three arms are full filling, a hold from the starting volume near 199 pL,
and a hold at 350 pL. The 350 pL arm shares a saved segment of the full-filling
trajectory until time 22, while still below the cap. Limit positive net
membrane influx during the last filling step to the volume that remains to the
cap. Then balance net membrane flux using the existing zero-capacity rule.
Advance pressure, ligand, cell movement and division in all arms. Check
dominant cavity identity and volume, free water and the total water budget
before and during the hold. Each achieved plateau must stay within 0.05 pL of
its target. Record exterior cavity openings independently of the water check.
An identical full-filling repeat at each step measures run-to-run variation.

Original inner families descend from the cells strictly inside at the first
saved 32-cell stage. The primary event is the first new episode in one
descendant with at least 1 µm² of exterior face area at every saved observation
for at least one model time unit. A daughter may start its own episode at
division. Score episodes at the checkpoint separately. Report onset as the
volume bracket between the previous observation and the first exposed
observation. Report the later confirmation separately. A lineage whose
descendants never have a qualifying episode is censored at the last possible
onset with a full unit of follow-up. Repeat at the native contact cutoff and
at 10 µm². These area and duration cutoffs are operational definitions.

Record each cell's exterior area in square micrometres at each saved frame and
immediately after each cleavage refit. Also record strictly inside and model
ICM counts, the largest connected inside group, cavity pressure, and the
median cell-volume-to-exterior-area ratio of exterior cells. The last
quantity is a thickness proxy. Compare results at matched cell counts and
cavity volumes where available. If the first exposure is already present at
the checkpoint, or both clocks disagree on its volume, report that uncertainty.
History is the independent unit. A hold can show sustained exposure at fixed
volume, even when the full-filling onset is measured at a different volume.
