# Moving transfer–wait–challenge: assessment

**Distinct delayed chemical responses survive moving mechanics in all three tested histories.** Low and high target preparations retain different responses after a 24-unit moving adjustment period, in both recipient contexts and for both pulse signs. This supports history-dependent behavior in the coupled tissue. It does not establish that a target cell stores identity independently of its neighbors.

## Experiment and findings

At physical t330, transfer the low/high target chemical state into each low/high recipient context, preserving the original qualified GPU method and numerical corrections. Continue mechanics and all cells' chemistry to t354, then branch each moving endpoint into control and equal absolute negative/positive activator challenges through t378. The absolute dose remains the one registered in the frozen factorial assay; current volumes determine the concentration increment. Same-state transfers are exact shams. Transfer amounts are externally accounted, not conserved by exchanging whole cells.

There are 24 moving waits and 72 challenge/control continuations, across both timesteps: **96 paths nested in three existing histories**, not 96 independent replicates. The primary response is target chemical amount difference from its own unpulsed control, divided by absolute dose, including each trajectory's changing volume.

| History | Primary state contrast, range across contexts and signs | Largest primary context contrast | Largest primary interaction |
| --- | ---: | ---: | ---: |
| 1101 | 0.529741–0.532728 | 0.006912 | 0.006900 |
| 1102 | 0.529809–0.532729 | 0.007216 | 0.007211 |
| 1103 | 0.504056–0.507960 | 0.006087 | 0.006106 |

Values are time-weighted two-species waveform RMS contrasts over the first six units after challenge. State contrasts resolve in both contexts, both signs and both windows (0–6 primary, 0–24 secondary) in all histories. Context and interaction contrasts stay below the registered 0.01 threshold. Those unresolved contrasts are not proof of zero effects or equivalence.

The result agrees qualitatively with the delayed frozen-geometry assay: continued motion during the wait and challenge does not erase the behavioral difference in these preparations. Transport does change: the refined runs' Laplacians change by approximately 3.07–3.64% in relative Frobenius norm during the moving wait. This is a measure of operator change, not a conductance-decline percentage or a claim of large shape reorganization.

## What this establishes—and what it does not

The contrast is more than an immediate response to transplantation: it is elicited again after a fixed wait under evolving mechanics. All cells share the same reaction law; no identity labels were assigned. The measurements support retained chemical behavior conditioned on developmental and intervention history.

However, different target states can alter their neighbors and mechanical surroundings during the wait. The contexts were matched at the start, not held identical at the time of challenge. The experiment therefore cannot locate memory exclusively inside the target or demonstrate lineage commitment. It does not test later cell divisions, new developmental histories, arbitrary perturbations or longer delays. The waiting period does not prove equilibration. This is a targeted follow-up informed by prior frozen results, not an independent cohort discovery.

## Numerical review

All 96 paths, 48 timestep pairs and 60 nested response contrasts pass the independent audit. Maximum chemical timestep log discrepancy is 2.314e-06; maximum dose-normalized waveform timestep discrepancy is 2.523e-05 (limit 0.01). Maximum BDF frozen-reference log discrepancy is 1.202e-10, and maximum dose-normalized BDF waveform discrepancy is 9.503e-08 (limits 1e-5). Maximum recorded physical volume error is 1.052%; no clipping occurs. The saved-data audit took 17 minutes, dominated by checkpoint verification. All 24 state-effect contrasts resolve; all 36 context/interaction contrasts are below threshold. These counts are nested within three histories.

The separate audit checks input/source/output hashes, registered transfers and challenge amounts, checkpoint ancestry, positive chemistry, conservative transport, recorded CPU-prefix and exact-restart checks, all 48 timestep pairs, and all 60 factorial comparisons. Independent BDF integrations check all 96 frozen references; pulse-minus-control waveforms are also checked after dose normalization. It verifies the recorded CPU/GPU prefix and replay checks; it does not rerun all moving simulations with an independent mechanics implementation.

Production took 120,355 seconds (33 h 26 min). Outputs remain at `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-delayed-response`.

See [registered design](moving_delayed_response.md), [machine-readable acceptance](moving_delayed_response_assessment.json), and [independent audit](../archive/study-reviews/2026-10-18-moving-delayed-response/review.json).

## Next priority

Match the **current** neighbor environment before challenging the target. For example, cross the retained target chemical states into a shared recipient geometry and neighbor configuration, with exact sham interventions and recorded species amounts, then assess response and retention over a fixed subsequent window. This separates dependence on the target state from dependence on the co-evolved surroundings. It should first be an inexpensive frozen-geometry screen, with evolving-neighbor and controlled-forcing arms distinguished explicitly. Re-establishment of neighbor differences during a wait must not be mistaken for target-only memory.

No next simulation is launched by this assessment. The original GPU backend remains the scientific backend; optimization qualification remains stopped. Manuscript and ledger claims are not automatically promoted by this local acceptance.
