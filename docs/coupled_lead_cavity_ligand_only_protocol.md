# Replay deflation ligand loss during normal cavity growth

Test whether direct loss of luminal ligand reproduces the marker response to deflation. Use the four qualified numerical panels from `coupled-lead-cavity-withdrawal-v1`, histories 1501 and 1502 at steps 0.0625 and 0.03125. Reuse each full t = 17 checkpoint, untreated trajectories, proportional-withdrawal trajectory and fixed cohort. Use the same GPU, model parameters and primary endpoint t = 20. The parent panels failed the strict restart check. Retain that result in all comparisons.

## Ligand-only intervention

From the matched proportional deflation, replay the **absolute ligand amount** removed at each saved hydraulic event. Apply it to the persistent cavity at the same simulation time and in the same phase, including the initial withdrawal. Keep native pumping, volume evolution, mechanics, ligand exchange and cell response. Use no volume cap and remove no water. Save the requested and applied amounts and the cavity inventory before and after each event. Fail the schedule match if an event cannot remove its full amount from the available inventory. Do not alter the amount or move the event to another time.

## Comparisons

Verify that the uninterrupted control, the two archived shams, proportional deflation and ligand-only replay share the same starting state, tissues and lineage addresses at the fork. Use the parent budget and containment checks, verify no water was withdrawn, and compare the native volume trace with the untreated range. Report any divergence from untreated volume. Use the original numerical tolerance for an exact volume match. Save continuous normalized NANOG and GATA6 at t = 20 and time averages over t = 17–20, with equal weight for each eligible starting root. Use the same descendants in every arm and compare timesteps on the shared roots. Report endpoint label changes separately.

Compare both treatments with the mean of the two shams. For each marker report whether the direction agrees, whether it exceeds the observed untreated repeat variability, and how far the ligand-only response is from the response to proportional deflation. A difference within the untreated spread is a descriptive match at that resolution. Agreement at one step or in one history does not establish reproducibility across steps and histories. The test measures the sufficiency of the imposed ligand loss during normal filling in the simulator.
