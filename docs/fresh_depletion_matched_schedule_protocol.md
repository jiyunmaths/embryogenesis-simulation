# Fresh holdout with the original division schedule

Generate three fresh zygote histories, 1304, 1305 and 1306, with the
same solver, grid, timestep, and first 31 division rules as histories
1301–1303. Use the original 32-to-64 schedule, with division starts from
t = 24.15 spaced by 0.10 and the original lineage-to-slot assignment.
Run to t = 31.5. Each history uses its own seed for the initial
cleavage planes and timing. Do not change the tension-feedback runs.
Launch fresh geometry only when a GPU has no active compute process.

Replay both intact 3e-5 transfers from first cleavage on each new
geometry, using the same marker equations, ligand kinetics, transport,
and chemistry steps. For each cue direction, founder and depleted
profile, use the original pair selection at the first eligible
0.075-unit observation through t = 24. Score every eligible intermediate
mother. The strict endpoint is two daughters in the depleted profile
at birth, retaining it through t = 31.5, with at least one sham daughter
of a different endpoint profile. Use the matched undepleted branch to
score that outcome, without using its outcomes to select candidates.

Retain the three predictor definitions from the first holdout. Use the
signed distance to the frozen-ligand separatrix in log marker space, the
starting NANOG/GATA6 balance, and the signed mean ligand change during
the first 0.30 time units. Save and hash the baseline predictions before
running any depletion outcomes. Compare rank scores on the same set of
candidates with defined scores, primarily within each depletion, and
report the pooled comparison and coverage. Preserve zero-response cases.
Report agreement across the two chemistry steps and treat the three
zygote histories as independent units.
