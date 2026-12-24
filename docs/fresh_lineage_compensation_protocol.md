# Deplete an early profile before all cells have resolved

Use the three histories and both strong cue directions that
[reconnected at t = 3.99375](fresh_lineage_reconnection_timing_assessment.md).
For each first-cleavage lineage choose the first saved 32-cell
observation at or before t = 24 with at least one N-high, one
G-high and one intermediate cell. Choose on the fine chemistry
clock, then use the same time and addresses on both clocks.
Among possible N-high/G-high candidate pairs, pick the pair with
the smallest sum of absolute log differences in current volume
and total conductance. Break ties by lineage address.

Remove one N-high or one G-high cell in separate runs. The
unperturbed replay serves as the sham for both. Remove the
chosen cell's chemical amounts, ligand capacity and incident
edges. Remove its daughters from later epochs and retain the
recorded volumes, division times and contact conductances for
the surviving cells. All surviving cells use full endogenous
ligand dynamics. This is a depletion on recorded mechanics.

At t = 31.5, compare each target lineage with the same lineage
in the sham. Also calculate a deletion-only prediction by omitting
the removed mother's two descendants from the sham, using
identical surviving lineage addresses. Use all surviving cells
as the denominator. Score the extra target-profile daughters
relative to this prediction and those arising from mothers that
were intermediate at depletion. Check profiles at birth and
follow them to t = 31.5. A proportion gap is reduced if the
endpoint moves closer to the sham than the deletion-only
prediction. Count restoration within the resolution of one
surviving daughter separately and require net replenishment
for that designation.

Use both chemistry steps to compare eligibility, matched
outcomes, and ligand budgets. Report the number of tested
lineage contexts, independent histories and coverage in each
depletion direction.
