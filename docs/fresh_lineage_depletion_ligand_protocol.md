# Replay the one-cell ligand signal after a two-cell depletion

Use the three G-high depletion cases in which removing two cells recruited
an intermediate mother and removing one did not. Use each original removal
time and the same first and second removed cells. Recreate the native
one- and two-cell removal trajectories and check them against the saved
family scores at each chemistry step.

From removal through t = 31.5, prescribe the signal sensed by the recruited
mother and then by each of her daughters from the same address in the
one-cell removal. Sample the donor concentration at the start and midpoint
of each chemistry substep on the event-aligned geometry. Use the original
division transfer to pass the perturbed maternal marker amounts to the
daughters, and switch to their separate donor traces at birth.

Retain the two-cell removal graph in the recipient branches. The replay
changes the signal read by the target marker equations. Native ligand
amounts, production, uptake and exchange still evolve throughout the
recipient tissue. The target can therefore still influence its neighbors.
Volumes and division events follow the recorded trajectories. Include a
self-replay with the two-cell signal and require it to reproduce native
two-cell ligand values and survivor labels. Check ligand budgets and
agreement at chemistry steps 0.001875 and 0.0009375.

Score the mother's profile immediately before division and both daughters'
profiles at birth and t = 31.5. A loss of persistent G-high daughters with
the one-cell signal tests whether the two-cell ligand trajectory is needed
for recruitment in these families. This test changes the whole signal
trajectory, leaving the timing of the effective part of the signal open.
