# Intracellular self-activation helps establish two marker states, and the shared ligand shapes recovery

Forty of 48 fresh chemical preparations formed sustained NANOG- and GATA6-dominant groups with intact feedback. None did when each marker retained 75% of its usual positive self-activation response. Once the groups had formed, a 24-hour opposing signal could reverse the marker ranking. Whether the original cells returned depended on which marker they started with and which ligand environment they experienced after withdrawal. [Registered protocol](fresh_feedback_pulse_protocol.md)

![Number of preparations forming both groups and the two marker trajectories in each challenged group.](figures/fresh_feedback_pulse.png)

## Formation from the same starting cell

Each preparation began with 16 identical double-positive cells, equal ERK sensitivity and the same ligand concentration. Each cell produced ligand according to its NANOG activity. Gene-expression noise acted for the first 100 model time units. From 100 to 200 the circuit and its shared pool evolved without further noise. Each comparison reused the same random increments. Weakening a response reduced its sensitivity to changes away from the starting state while preserving its value at that state.

A preparation qualified when at least two specific cells of each class stayed in their respective bands at all 11 observations from 190 to 200. The dominant marker had to reach 80% of its reference maximum and the other marker had to stay at or below 10%. These bounds were identical across arms.

| Feedback retained | Qualifying preparations, fine / coarse timestep | Fine-step final cell counts, NANOG / GATA6 / double-positive |
|---|---:|---:|
| Intact | 40 / 40 of 48 | 275 / 148 / 345 |
| 75% marker self-activation | 0 / 0 of 48 | 173 / 0 / 595 |
| 50% marker self-activation | 0 / 0 of 48 | 0 / 0 / 768 |
| 50% NANOG-dependent ligand secretion | 34 / 33 of 48 | 312 / 131 / 325 |

The primary paired effect was **+83.3 percentage points** for intact versus 75% self-activation (95% preparation-bootstrap interval +72.9 to +93.8). Forty preparations formed both groups only under intact feedback, and eight formed them under neither condition. All 48 paired decisions agreed across timesteps. In the 75% arm some cells resolved toward NANOG, while none reached GATA6 dominance by the endpoint. Both strict bands were attainable in separate, favorably instructed controls at 75%. The looser 70%/20% rule also yielded zero co-forming preparations. At 50% self-activation the instructed controls missed the strict low-marker cutoff, which complicates interpretation of this stronger intervention.

Halving the cell-dependent part of secretion preserved formation in most preparations. Six qualified only with intact feedback on the fine clock and none only with weakened secretion. One secretion-arm preparation changed its formation decision at the coarser step. Weakening secretion changes the state dependence of ligand supply while preserving finite production and turnover.

Timing matters for the formation rate. Four intact preparations already met the sustained-window rule at time 100, while 40 met it at both 150 and 200. Among the 40 eventual successes the median first completed window ended at 106 model units, about 352 hours on the assumed clock. This is a long noise exposure and relaxation in a nondividing population. It does not establish a formation rate on an embryo's developmental timetable. [Preparation-level results and first qualifying times](../archive/study-reviews/2026-11-25-fresh-feedback-pulse/preparations.csv)

## What the same cells did after an opposing pulse

Every qualifying preparation continued in a sham and two tissue-wide pulse conditions. The untouched sham retained every tagged cell in both cohorts. During each 24-hour pulse, the circuit sensed an imposed low or high ligand while its actual shared pool continued to evolve. On withdrawal the cells resumed sensing their endogenous ligand. We tracked cells for another 480 hours. Settling required 25 consecutive hourly readings in the endpoint band and normalized intracellular drift below one part per million per model unit.

| Feedback and tagged origin | Response during the pulse | Outcome after withdrawal to endogenous ligand, fine step |
|---|---|---|
| Intact, 142 GATA6-origin cells in 40 preparations | All reached the NANOG band | All 142 returned to the GATA6 band for the final 25 readings. **85 in 17 preparations** also settled. The other 57 in 23 preparations were still drifting. |
| Intact, 235 NANOG-origin cells in 40 preparations | All left the NANOG band. None reached the strict GATA6 band. | All 235 were double-positive over the final 25 readings and still drifting. The pulse did not provide a fully switched group for testing NANOG recovery. |
| 50% secretion, 120 GATA6-origin cells in 34 preparations | All reached the NANOG band | All 120 settled NANOG-dominant. |
| 50% secretion, 232 NANOG-origin cells in 34 preparations | All left their band without reaching strict GATA6 dominance | All 232 returned to NANOG dominance and settled. |

The matched common-environment control changed the result again. With constant perceived ligand of 0.09375 after the same pulse, all 142 intact GATA6 origins settled NANOG-dominant and all 235 NANOG origins settled GATA6-dominant. Under common-input shams, all 377 kept their original states. The secretion-attenuated cohort gave the same final directions under this common input. Recovery in the intact native tissue therefore depended on the post-pulse environment. No preparation demonstrated settled recovery in both directions after verified opposite-band entry. Recovery in the self-activation arms could not be estimated because no preparations formed both groups. [Tagged-cell outcomes](../archive/study-reviews/2026-11-25-fresh-feedback-pulse/pulse_cells.csv)

## Numerical checks and scope

The noise-off copies remained homogeneous. The compiled deterministic step agreed with an independent array implementation to below 3 × 10⁻¹⁶ in absolute state units. Maximum shared-ligand budget error was below 5 × 10⁻¹⁵. The fine intact run recorded 449,458 lower-bound or ERK-bound projection events across the 48 preparations. The formation frequency agreed under step refinement, while individual stochastic trajectories differed. The coarser intact run had 141 GATA6 tags, of which 81 in 16 preparations met the settled-recovery rule. The two source clocks differed on three pulse-response classifications among 1,432 shared cell, environment and origin records. Independent DOP853 and RK45 pulse integrations on the first forming preparation in each eligible arm agreed on every tested strict-band classification, with maximum normalized state difference below 3.4 × 10⁻⁸. A second scorer verified 384 preparation records and 2,890 pulse records against saved trajectories. [Assessment](../archive/study-reviews/2026-11-25-fresh-feedback-pulse/assessment.json) · [Independent audit and terminal classes](../archive/study-reviews/2026-11-25-fresh-feedback-pulse/independent_audit.json)

These are fresh stochastic chemical preparations with fixed cells and an uncalibrated noise amplitude. The interventions change marker or secretion response functions and can also change subsequent stochastic amplitudes. The primary comparison supports a role for marker self-activation in producing both profiles under these conditions. The pulse comparison supports context-dependent recovery of a newly formed GATA6 state. Embryonic lineage identity, daughter inheritance and cell-autonomous recovery require other evidence.

[Registration](../archive/study-launches/2026-11-25-fresh-feedback-pulse/registration.json) · [Simulation](../benchmarks/stage_response/fresh_feedback_pulse.py) · [Scoring](../benchmarks/stage_response/fresh_feedback_pulse_score.py) · [Trajectory audit](../benchmarks/stage_response/fresh_feedback_pulse_audit.py) · [Full data manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-feedback-pulse-v1/run.json)
