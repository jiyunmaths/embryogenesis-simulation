# Predicting replenishment in intact mixed lineages

Use histories 1301–1303 in both directions of the intact 3e-5 cue.
For each founder and each depletion profile, select the first saved
0.075-unit observation at the 32-cell stage through t = 24 with two
eligible targets, at least one cell of the opposite profile and at least
one intermediate mother in that founder. Require the founder's labels
to agree at both chemistry steps. Choose the pair of targets with the
smallest summed absolute log ratios of volume and total conductance,
breaking ties by address. Save all selections before opening depletion
outcomes. Record ineligible cases as such.

Remove both targets, their ligand, their transport edges and any future
descendants. Use the same recorded moving volumes and division maps for
surviving cells. Keep their ligand production, exchange and uptake active.
Use a fully intact age-matched sham in the same cue direction.

Record each intermediate mother's signed mean concentration change over
the first 0.30 model time units after removal, comparing the same mother
in depletion and sham at solver midpoints. Use depletion minus sham for
G-high loss and sham minus depletion for N-high loss. This sets the
direction of the score before observing the outcomes. Compare against
the starting marker balance, log(GATA6/NANOG) for G-high loss and its
negative for N-high loss.

Call a mother recruited if both daughters have the depleted profile at
birth and at all checked steps through t = 31.5, and at least one doesn't
have that profile at the sham endpoint. Analyze every intermediate
mother, and separately those whose sham endpoint lacks at least one
target-profile daughter. Report rank discrimination overall, within
depletion direction, and within the same history/cue/lineage/intervention
when both a responder and a nonresponder are available. Use midranks for
ties and report unavailable comparisons if a class is absent. No
threshold fitting. Compare headcount and proportion with the deletion-
only projection of the sham. Repeat at steps 0.001875 and 0.0009375.
