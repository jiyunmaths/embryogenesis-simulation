# Common ligand input: completed assessment

**Contrasting intracellular starting states remain distinct under the same
extracellular input, while the input history changes their expression levels.**
This separates two contributions over the registered twelve-unit window in
one reused developmental history, 1101. It does not establish ligand-independent
identity, commitment or asymptotically stable attractors.

Sources: [registered design](common_ligand.md),
[sampling recovery](common_ligand_sampling_recovery.md),
[full measurements](common_ligand_assessment.json),
[separate saved-array audit](common_ligand_review.json),
[audit code](../archive/study-reviews/2026-10-29-common-ligand/review.py).

## What was held equal

Every imposed ligand trace drove the same two initial intracellular states:

- N-high start: N=8.627991514, G=0.065437274.
- G-high start: N=0.013866284, G=4.656145187.

These pairs were fixed before running, from the selected daughters in the
feedback-off refined-clock snapshot. The sixteen input traces cover mother and
daughter environments, feedback-off and combined-feedback branches, reciprocal
recipient families 30 and 23, and both existing source clocks. Each input also
drives its own original starting state as a self-replay control. Cell secretion
cannot alter the imposed ligand input in this intervention.

## Findings

**Initial-state dependence survives common input.** All eight paired-clock
context comparisons pass the registered effect rule for both endpoint and
final-unit mean separation. The endpoint difference
`log(N/G) from the N-high start − log(N/G) from the G-high start` is 10.335–10.974.
The resolution bound is 0.01 in each comparison. These are eight nested context
comparisons, not eight independent histories. Strong continuous separation also
remains when the N-high-start endpoint is classified as intermediate.

**The ligand history is sufficient to reproduce the primary mother/daughter
classification difference in the selected G-high recipient context.** With
the N-high initial state held identical, mother-derived inputs end below the
primary high-N cutoff (approximately 7.30), whereas daughter-derived inputs
remain above it:

| Source mechanics branch | Input history | Final N | Final G | Primary profile |
| --- | --- | ---: | ---: | --- |
| Feedback off | Mother | 7.071726 | 0.101205 | Intermediate |
| Feedback off | Daughter | 8.229407 | 0.073941 | N-high |
| Combined feedback | Mother | 7.215004 | 0.097469 | Intermediate |
| Combined feedback | Daughter | 8.341587 | 0.071527 | N-high |

These are the refined-source-clock, tighter-Radau, finest-PCHIP endpoints.
The mother endpoints are intermediate at the 0.15/0.85 and 0.2/0.8 thresholds
but N-high at 0.25/0.75. All daughter endpoints retain their starting profile at
all three thresholds. The common G-high start stays G-high under every input.
Each categorical statement agrees across solver, tolerance, input spacing,
reconstruction and source clock; the threshold dependence itself is explicit.

The ligand effect is **context dependent**, not a universal increase caused by
daughter inputs. All eight fixed-state daughter-minus-mother comparisons pass
the size/sign/uncertainty rule. Their endpoint changes in log(N/G) are:

| Source recipient context | Common initial state | Feedback off | Combined feedback |
| --- | --- | ---: | ---: |
| N-high family 30 | N-high | −0.252633 | −0.254256 |
| N-high family 30 | G-high | −0.686820 | −0.702442 |
| G-high family 23 | N-high | +0.465499 | +0.454558 |
| G-high family 23 | G-high | +0.086353 | +0.124739 |

The final-unit means have the same signs and also pass. Holding initial state
constant therefore isolates a contribution from the *saved input history*.
It does not identify why that history differed: the source traces were generated
by a coupled network, with differences in geometry, neighbors, cell number and
secretion. Nor does it prove division alone caused the mother/daughter effect.

![Common-input trajectories in the selected G-high recipient context](../archive/study-reviews/2026-10-29-common-ligand/common-ligand.png)

Top: imposed ligand histories. Bottom: identical N-high and G-high starting
pairs driven by each history. Colors distinguish mother/daughter inputs;
line styles distinguish starting states. Both mechanics branches are shown.
All reciprocal contexts, including family 30, enter the numerical assessment.
[Vector PDF](../archive/study-reviews/2026-10-29-common-ligand/common-ligand.pdf).

## Numerical acceptance and execution

The separate sampling recovery completed at **29 October 2026, 22:33:33 EDT**
in 33.8 seconds using eight one-thread CPU workers. No GPU simulation or new
history was added. There were 64 full-network source integrations, 384 PCHIP
intracellular integrations and 48 linear-input checks, totaling 496 numerical
integrations. Compact recovery output occupies about 7.9 MB on data4.

| Check | Maximum discrepancy | Required limit |
| --- | ---: | ---: |
| Original source observations, concentrations and budgets | Exact equality | Exact equality |
| Receiver solver/tolerance, maximum absolute log difference | 4.22e-8 | 1e-5 |
| Self-replay versus source N/G | 1.53e-4 | 0.001 |
| Input-spacing refinement | 1.31e-4 | 0.001 |
| Linear versus PCHIP reconstruction | 1.10e-4 | 0.001 |
| Common-state source-clock comparison | 3.62e-5 | 0.01 |
| Dense-output batching roundoff, scaled absolute difference | 2.18e-16 | 1e-13 |

All internal and sampled states remain positive. Twenty-one focused tests pass,
including equation/Jacobian comparisons, a time-varying independent solver
reference, actual spawned workers, source-mutation rejection and aggregate
effect/clock checks. The separate saved-array review verifies 67 pinned inputs
and code files plus 32 output hashes, reconstructs continuous effects and profile
labels, and checks regenerated source observations against the accepted arrays.
The audit does not add independent experimental replication.

The original attempt remains failed because dense interpolation changed a few
budget values at roundoff scale. The recovery only restores canonical query
batching; no equations, trajectories, scientific limits or duration were changed.
Both protocols, logs and error records are retained.

## Decision and limits

Close this bounded common-input control. The result supports **finite-window
intracellular state dependence under external signaling**, together with
environmental modulation of expression. The earlier pulse-response result
remains below its prespecified effect floor; the present positive state-separation
result answers a different, separately registered question.

There is still no test here of ligand-free autonomy, a complete developmental
trajectory under the regulatory equations, or replication across independent
histories. Do not treat an intermediate profile as a completed fate switch.
No longer memory run, stronger pulse, new mechanics run or broader parameter
grid was launched automatically. Fresh regulatory development and independent
histories remain open priorities.

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/common-ligand/sampling-recovery`.
