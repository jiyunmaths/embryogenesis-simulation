# Test whether neighbors redirect developing cell profiles

Replay the archived moving geometries of fresh histories 1301–1303.
Keep the marker and ligand kinetics, volumes, cleavage events,
and conservative daughter transfers fixed. Start each history
from its original single-cell state with five cue conditions.
Use zero cue, the original two weak localized inputs, and two
opposite first-cleavage N transfers of 0.0001 of the mean daughter
N amount. The larger transfers test whether neighbors can break
up a strongly cue-aligned lineage map.

At t = 16.2, before the two profiles have formed, start three
matched full-tissue branches. Continue native contact exchange,
remove exchange, or spread the same total conductance equally
across all pairs. Keep endogenous ligand production, uptake and
decay in every branch. At t = 24, score the N-high, G-high and
intermediate counts in each first-cleavage lineage. Call a lineage
mixed when it contains both resolved profiles. Report direct
N-high/G-high reversals by cell address.

Separately replay the incoming neighbor signal into each cell
from t = 16.2 through t = 24. Compare the cell's own native
contact-weighted mean of neighbor ligand with the corresponding
mean from the address that differs only in its first lineage bit.
Keep the recipient's own initial state, volume, production,
uptake and total conductance. Advance its own ligand dynamically.
The neighbor traces come from the intact evolving tissue. The
target's replay does not change those source traces. These
replays test whether different incoming ligand histories are
sufficient to redirect the same cell. The full-tissue branches
separately test whether endogenous exchange affects the mosaic.

Use the two existing chemistry timesteps. Require native marker
classes to reproduce the original cue controls at t = 24,
the self-replay to reproduce the native labels, and conservative
ligand budgets in the full-tissue branches. Report any lineage
outcomes sensitive to timestep. The three histories are the
independent units.
