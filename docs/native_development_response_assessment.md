# Native developmental chemistry predicts context-dependent response behavior

**Accepted within the registered scope.** All 72 path checks, 36 timestep comparisons and 24 response classifications pass the independent saved-data/BDF audit. All 72 registered paths completed in 72,183.7 seconds (20 h 3 min). Three existing independent histories, two selected cells per history, one mechanical branch; nested paths do not enlarge the cohort.

## What is new

The tested states are the actual activator/inhibitor values at t=258 from unmodified polarity-branch developmental/maintenance trajectories. Cells were selected by minimum/maximum activator at the earlier t=78 formation endpoint, with deterministic ID tie-breaking. Selected low/high IDs are 23/24 in history 1101, 26/21 in 1102 and 26/15 in 1103. They were not selected using response outcomes, equilibrated into constructed states, or conditioned by the recent withdrawal/waiting assays.

Each native state was tested in both selected recipient positions. Within a recipient position, the starting geometry, polarity and neighbor chemistry are identical; only the target state is copied before matched chemical dosing. Native-state shams preserve the original developmental chemistry; alternate-state copies remain deliberate interventions. Geometry and chemistry subsequently evolve together from t=258 to 282.

This links native developmental chemistry to measured behavior after formation. The selection is retrospective and deliberately uses extremes in already studied histories. It does not measure when behavioral differentiation first arose, its prevalence, a number of identities, or a polarity-specific cause.

## Registered state-response outcomes

| History | Early state-effect RMS in low recipient position | Early state-effect RMS in high recipient position |
| --- | ---: | ---: |
| 1101 | 0.5289–0.5295 | 0.4970–0.4971 |
| 1102 | 0.5254–0.5261 | 0.4953–0.4955 |
| 1103 | 0.5443–0.5453 | 0.4896–0.4898 |

Ranges span the two dose signs at the refined clock, over elapsed 0–6. All exceed the registered 0.01 threshold. All 24 history/recipient/sign/window classifications are resolved and agree across clocks, including the registered 0–24 window.

RMS measures the difference between donor-state response waveforms at the same recipient: each waveform is target chemical amount minus its own unpulsed control, divided by the absolute activator dose, averaged across the two species and the declared time window. These are dimensionless effect sizes, not probabilities, percentages or statistical significance tests.

![Native-state concentrations and positive-pulse response contrasts across the three histories.](../archive/study-reviews/2026-10-21-native-development-response/native-state-responses.png)

## States persist, while context changes their values

Exploratory unpulsed target activator endpoints at elapsed 24:

| History | Low recipient: low/high donor states | High recipient: low/high donor states |
| --- | ---: | ---: |
| 1101 | 0.02961 / 1.05521 | 0.0006936 / 1.32300 |
| 1102 | 0.03157 / 1.08145 | 0.0007317 / 1.32821 |
| 1103 | 0.03807 / 0.90167 | 0.0012474 / 1.31918 |

The states remain distinguishable through the observation window, but transplanted concentrations are not simply preserved. The same low donor state becomes much lower in the high recipient position; the high donor state also adjusts differently between positions. Thus the data support state-dependent behavior coupled to ongoing tissue influence, not fixed intrinsic chemical values.

## Exploratory context and late-time effects

Changing recipient position while holding donor state and absolute dose fixed changes the high-state early normalized response by RMS 0.187–0.188 in 1101, 0.189–0.190 in 1102 and 0.218–0.220 in 1103. All exceed the 0.01 floor and their paired-clock uncertainty criterion. These context effects are substantial relative to the approximately 0.49–0.55 state effects, and cannot be dismissed because the scalar state-effect magnitudes look similar across positions.

Low-state context effects are smaller: 0.0107–0.0137 in 1101 and 0.0112–0.0143 in 1102. In 1103 the positive-pulse effect is 0.0104, just above the floor, while the negative-pulse effect is 0.00914, below it. Both clocks agree on these classifications. Position changes a bundle of physical and chemical conditions; this does not identify one constituent of context as the cause.

The single-pulse response differences are concentrated early, but are not uniformly absent afterward. Over elapsed 6–24, state-effect RMS in low recipient positions is about 0.00375, 0.00914 and 0.0140 for histories 1101, 1102 and 1103 respectively. Only 1103 exceeds the 0.01 floor. In high positions all are about 0.0019–0.0020. An integrated late-window effect does not mean a nonzero difference at every late time or indefinite memory. These comparisons were computed after completion and remain exploratory.

## Numerical review

The review checks native source and wrapper payloads using SHA256 of every uncompressed array member, independently reconstructs t=78 selection and the dose rule, verifies all registered inputs/source/output hashes, and reconstructs target copies and corrections. It verifies unchanged non-target chemistry and physical preparation fields, neutral scale-one schedule metadata, clock changes, all 36 timestep pairs and all 24 outcome classifications. Two CPU workers independently integrate the 72 frozen chemical references using BDF, including dose-normalized waveform checks. This is separate from the simulation solver; CPU/GPU prefixes and exact replay are verified as recorded evidence, not full mechanical trajectories rerun by another solver.

The independent audit reproduces maximum normalized waveform clock discrepancy 6.70244e-05, below 0.01. Its maximum independent BDF normalized-wave discrepancy is 2.32125e-08, below 1e-5; maximum chemical timestep log error is 4.67583e-05. [Machine-readable acceptance](native_development_response_assessment.json) and [full audit](../archive/study-reviews/2026-10-21-native-development-response/review.json) preserve the metrics and evidence hashes. The untouched source checkpoints remain unchanged. The optimized numerical backend and lossless single-pass writer are the previously tested implementations.

## Interpretation and next step

The model's developmental trajectories produce chemical states that are behaviorally distinguishable under controlled tests. This is stronger than a concentration plot or an assay of artificially settled equilibria. It remains evidence of a context-dependent chemical phenotype, not autonomous identity, irreversible commitment, biological function or inheritance through division.

Priority 1's first endpoint assay is accepted; the remaining developmental link is to determine **when the behavioral distinction appears**. Use the same predetermined cell IDs and test archived earlier snapshots, preserving the dose/normalization logic and matched controls. Additional mechanical branches and new independent histories are needed before generalizing beyond this selected polarity-branch cohort. No follow-up simulation is launched by this review.
