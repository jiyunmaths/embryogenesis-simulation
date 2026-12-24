# Hold each daughter's t = 36 ligand and volume

Use all 64 daughters from the 45.6% partial-sham experiment.
Start each from its own t = 36 NANOG and GATA6 state. Hold
its sensed ligand at 0.456 times the corresponding t = 36 sham
concentration, and hold its volume at the recorded t = 36 value.
Fixed volume gives zero dilution, so the concentration equations
are independent of the numerical value of that volume.

Use both mechanical clocks and both archived chemistry steps.
Compare starts from the original coupled calculation and the reduced
replay. Use DOP853 and BDF through t = 236. Solve the fixed-input
equilibrium equation and determine local stability with the marker
Jacobian. Require the integrated endpoint to match a stable
equilibrium with absolute concentration and rate errors below
10⁻⁸. Score G-high with the original marker bands. Check both
trajectories on a 0.05-unit grid for transient exits. Report the
first sampled time after which the distance to equilibrium and
both rates stay within the settling tolerance.

The terminal-hold intervention tests whether the observed daughter
states can settle with their own late ligand held constant.
The 64 daughters are nested within one simulated tissue.
