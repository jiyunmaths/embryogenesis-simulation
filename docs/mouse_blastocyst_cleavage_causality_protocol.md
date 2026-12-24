# Does wet cleavage expose the original inner cells?

Use the two qualified checkpoints at time 9.5 from the [common-state cleavage replay](mouse_blastocyst_cleavage_replay_assessment.md). Replay both histories through time 11 at 0.0625 and 0.03125. Keep full pumping, the ligand solver, interface forces and relaxation rate fixed. Qualify each native replay against the existing saved trajectory for that history and timestep before interpreting interventions.

Compare three arms at each clock.

1. **Native cleavage.** Perform the cuts at 9.5 and 10.5 with the current split and constrained geometry fit.
2. **Delayed cleavage.** Allow full cavity growth and mechanics to continue while delaying the two cuts to 9.75 and 10.75. The shared state and first delay give a pump-on comparison before any division. Later comparisons include the different timing of earlier cuts.
3. **Daughters start near the mother’s original generator.** Keep the native cleavage direction, daughter volumes, and chemical partition. Place each daughter one eighth of the native half-separation away from the old maternal generator. Warm-start the volume fit by giving the daughters the mother's original power distance at her volume centroid. Other generators and cavity volume stay fixed during the split. The existing constrained fit and mechanics then evolve the arrangement, including the standard geometry-dependent polarity inheritance rule.

The immediate readout is after the cleavage refit and before hydraulic growth or force relaxation in that interval. Compare the first cut with its own pre-cut state and with the pump-on delayed control through time 9.75, before the delayed cut at that boundary. Follow the original dry 32-cell inner cohort and the cohort covered at the checkpoint. Report per-family exposure, including undivided cells. Distinguish exposure at birth, exposure on the shared timeline, and recovery by time 11.

For each refit collapse daughter contacts onto each mother, drop the new sister interface, and measure the change in total absolute contact area relative to the pre-cut total. Count gains and losses of interfaces above the existing geometric area cutoff. Include the stable cavity compartment in the contact calculation. Record cavity repositioning, volume and chemical checks, and sampled exterior contact. The local arm tests how the model initializes daughters at the cut. It represents cleavage as an instantaneous partition followed by the same coupled mechanics as the native model.
