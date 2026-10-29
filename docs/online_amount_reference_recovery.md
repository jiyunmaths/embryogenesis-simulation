# Amount-reference execution recovery

The first attempt stopped before integrating the refined-clock cases. Its
independently reconstructed division map computed both daughter fractions by
division. At refined-clock event 8 (parent 23), measured volumes
0.06780849005027142 and 0.06870134381919178 gave the second fraction
0.5032702910245066. The saved conservative map instead computes the first
fraction, 0.49672970897549357, then assigns its complement,
0.5032702910245064. The difference, 2.220446049250313e-16, exceeded the input
consistency guard of 2e-16. This is an execution-level reconstruction mismatch,
not a failed solver or scientific acceptance gate.

The recovery calculates the first measured daughter fraction and then its
complement. Reconstructed maps must now match the saved maps **exactly**;
the consistency check is strengthened rather than relaxed. Equations, geometry,
initial conditions, model parameters, tolerances, horizon and all scientific
acceptance criteria in the [registered protocol](online_amount_reference.md)
remain unchanged. A regression test uses the actual failing volumes.

Preserve the entire first attempt, including four completed fine-clock cases,
all four refined-clock failure records and the coordinator failure. Rerun all
eight cases using the corrected independent reconstruction in the separate
`online-regulation/amount-reference-recovery` data4 directory. Pin the first
attempt, original and corrected sources, both protocols and regression test.
No GPU or further scientific experiment is launched. This repairs execution;
the two prior completed reference-method failures remain failed.
