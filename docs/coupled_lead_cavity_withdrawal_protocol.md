# Cavity deflation with and without ligand withdrawal

Use histories 1501 and 1502 with the frozen coupled lead at steps 0.0625 and 0.03125. Use untreated dynamics from the zygote. For each history and step, capture the complete state immediately before the interval starting at t = 17. Follow the cohort fixed at that checkpoint through t = 20. A root qualifies if it is ICM-class, strictly inside, unresolved, and has more than 10 µm² of cavity-facing area. Keep its descendants in the readout even if their positions change. Compare timesteps on the intersection of qualifying root addresses within each history.

## Arms and order

1. Run the uninterrupted control through t = 20 and run two independent untreated continuations from the same t = 17 checkpoint on the same backend. Check the existing strict restart criteria and report the differences between the three untreated trajectories. An earlier control may be reused only with matching configuration, time, device and verified contents.
2. After the untreated panels, cap the same cavity at 150 pL through t = 20 in two branches. In the first, withdraw water and the corresponding fraction of the luminal ligand amount. In the second, withdraw water and leave luminal ligand amount unchanged during each withdrawal. Native secretion, uptake, transport, pressure and pumping continue in both. Keep the position and marker rules unchanged.

Record the volume and ligand amount before and after each withdrawal. Retaining ligand in a smaller volume changes concentration and can change flux. This test asks whether a smaller cavity changes markers without *direct* ligand withdrawal. Both branches can still alter endogenous signaling, geometry and the position of cells. No prescribed ligand replay is applied in this comparison.

## Readouts and gates

The primary measurements are continuous normalized NANOG and GATA6 at t = 20, averaged over descendants within each starting root, then equally over roots. Report the time-averaged contrasts over t = 17–20, the paired differences at each address, and marker categories as secondary readouts. Report the original strict sham check separately from the empirical difference between untreated repeats. Require numerical, containment, budget, matched-volume and address checks. Compare each perturbation with the range of untreated differences and check its direction on common roots at both timesteps. Treat a strict-sham failure as a failure of the registered exact-restart check. Any remaining effect comparison in that panel is exploratory. The two histories test repeatability in this preparation.
