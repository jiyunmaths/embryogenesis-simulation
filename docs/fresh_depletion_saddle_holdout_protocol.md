# Held-out prediction of which intermediate mothers replenish

Use archived independent moving histories 1202 and 1203, which were
outside the depletion studies in histories 1301–1303. Use their fine
mechanical trajectories and the same reciprocal intact 3e-5 first-
cleavage NANOG transfers. Their 32-to-64 division wave starts earlier,
so use the last 0.075-unit observation that leaves the full 0.30-unit
ligand observation window before the first division as the intervention
deadline. Assess through t = 26.5. Use the same earliest eligible
snapshot, two-cell pair selection, matched sham, mother eligibility,
inheritance criterion and both chemistry steps as the intact depletion
study. Retain all eligible intermediate mothers in the comparison.

Before running depletion, evaluate each candidate's local NANOG, GATA6
and ligand at the selection snapshot. Freeze its ligand and volume in
the two-variable marker equations. If two attractors and a saddle exist,
trace the saddle's stable manifold by integrating backward along both
directions of the stable eigenvector. Use signed geometric distance in
log NANOG and log GATA6, positive toward the requested profile's basin.
Use an independent frozen-input fate integration to verify the side of
the boundary. Mark cases without a saddle as unavailable for this score.
Save and hash the scores before executing depletion branches.

Compare with the starting marker balance and signed mean early ligand
change as specified in the earlier intact depletion protocol. The
primary measure is the fraction of responder–nonresponder pairs ranked
correctly within a depletion. Also report pooled ranking, coverage, and
the two baseline scores on all eligible candidates and the shared subset
with saddle scores. Do not filter candidates using their sham outcomes.
The sham contributes to the response label only, so a mother whose
daughters would already have the target profile is scored as a
nonrecruiter. Use no fitted thresholds. With two independent histories,
report comparisons descriptively and preserve cases with zero responders.
