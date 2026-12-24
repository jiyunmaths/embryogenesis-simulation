# Reconstruct matched feedback-off shape at the endpoint

Restart the feedback-off branches for histories 1301–1303 from their
saved t = 21.0 phase-field checkpoints. Use the original GPU for each
history and the original solver, grid, mechanics timestep and chemistry.
Continue to t = 23.85. Compare cell addresses, volumes, conductances and
all three cue preparations with the archived control at every 0.075-unit
observation. The active live-removal campaign has priority on both GPUs.

At each observation, record the capped diffuse-union shape tensor, axis
ratio, long axis and asphericity using the effective phase, including
phase carry. Record individual-cell axis ratios and asphericity at
t = 21.0 and t = 23.85. Use the same shape definitions as the recovered
feedback checkpoints. Compare the nine paired tissue endpoints and
same-address cell shapes. Report feedback minus control, with cell
changes summarized separately for N-high and G-high profiles. Report
axis angles only for unambiguous principal axes under the existing
shape-tensor criterion.

The replay recovers the control trajectory over the final 2.85 time
units and gives a paired endpoint comparison at the tested tension gain.
The nine feedback branches retain phase fields at the endpoint and at
the shared t = 16.2 entry. Their intermediate shape trajectories remain
unavailable. Treat three histories as the independent units and describe
effects on the tested mechanical grid and timestep.
