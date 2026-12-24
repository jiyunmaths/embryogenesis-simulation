# Late MEK inhibition replication across developmental histories

The first [prediction contest](late_meki_contest_protocol.md) used one live 3D history. This replication tests whether its comparison with the duration baseline and core circuit holds across developmental histories. The Saiz outcomes were opened after the original prediction lock. The same 21 embryos are used here to measure sensitivity to the simulation history.

## Frozen runs

Run histories 1502–1505 from individual zygotes using the original full-model source hashes, parameters, timestep 0.0625, division schedule, geometry and marker scoring rules. Each history provides one untreated continuation and two MEK inhibition branches. Share each untreated prefix up to the branch time. R4 begins at 104 cells at t = 21.5 and ends at t = 34. R6 begins at 128 cells at t = 24.5 and ends at t = 33.875. Treat the full-model NANOG-high fraction among geometrically inner cells as the predicted EPI fraction. Retain unresolved cells in the denominator. Use the existing endpoint, division and conservation gates for every branch and retain all failures in the record.

## Comparison

Freeze each trajectory's endpoint prediction before scoring. Give all five full-model histories equal weight within each stage and arm. Report the four new histories as a separate aggregate and score each history to show between-history variation. Retain the original baseline and core forecasts and use the same observed litter fractions and duplicate-cell sensitivity. R4 remains primary. Compare mean absolute error across the four arm fractions and across the two treated-minus-control effects separately. Keep the original 5 percentage-point improvement margin for mean effect error and 10-point accuracy margin for each arm and effect. The two scoring questions are whether the five-history full model still has lower arm error than both comparators and whether the original core circuit still has lower effect error than the five-history full model. The replication changes the number of simulated histories and leaves the experimental cohort fixed.
