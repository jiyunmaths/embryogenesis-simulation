# Does the initial pocket-size distribution account for the delay in 1303?

Use the seven fixed 64-cell networks of the preceding conductance ladder, including the zero-cue branch of 1307. Use the same sealed network, uniform tension, native contact/port conductances times the indicated multiplier, original pump law, initial total water per history, and deadlines 36 and 360 in model units. Compare each history against its own archived area-seeded result. Treat histories as the units of comparison.

## Initial conditions

Construct one reference distribution from **inputs alone**, weighting each history equally. Work in initial pocket volume divided by the original mean pocket volume. Average the ordered original largest and second-largest volumes across histories separately. Average the quantile functions of the remaining pockets on a fractional-rank grid. Sample that curve at each network's pocket count. Match the two leading pockets, the full range, mean (one), and population variance (mean of the seven native variances). For the latter two constraints apply a smooth, monotone adjustment to the interior of the quantile curve that vanishes at both ends. Check positivity, order, water, and the two moments before simulation. Record actual quantile discrepancies, because tissues have different pocket counts.

Assign increasing matched volumes to the original increasing area ranks. Preserve native contacts, their positions and their effective hydraulic matrix. This design tests a marginal size-distribution explanation while retaining where the largest pockets sit. A residual difference could reflect the network or the placement of size ranks on it.

## Conductance and scoring

Use the original grid 0.100× to 1.000× in steps of 0.025×. Test all settings below each reported first pass. Higher settings may be skipped once a passing value is known. Also test 1.000× to time 360 in every history as a common timing comparison. Use the same-pocket 80% share sustained on three consecutive 0.2-unit samples, with at least half the initial water retained at each. All three samples must be observed by the deadline. Count histories with lower, equal or higher sampled minima than 1303 separately at both times. A minimum is unique to the grid and deadline.

Use coarse and fine BDF for the scored grid. Require positive finite volumes, relative water-budget residual below 1e-7, matching dominance decisions and absolute endpoint-share differences below 0.005. Check the first passing setting and its immediate lower neighbor by a separate LSODA integration to the actual deadline. For a no-pass history check the highest endpoint share. Use LSODA and extra-fine BDF to adjudicate discrepancies. Flag an inconclusive minimum if any lower unresolved result could pass. Reproduce the original area-seeded 1.000× control in each reconstructed network against the saved trajectories. Record any exceptions.
