# Retained states challenged in matched current surroundings

Accepted within the registered scope on 19 October 2026. All 24 paths, 12 timestep pairs and eight registered effect classifications pass the separate saved-data audit. Execution took 20,050.3 seconds (5 h 34 min); review took 157.3 seconds. [Machine-readable acceptance](current_context_response_assessment.json).

## Scientific result

Two existing independent histories (1101 and 1103), not 24 independent replicates. Both target chemical states were placed into exactly the same current low-state recipient geometry, polarity and neighbor chemistry, then immediately challenged with equal positive or negative activator amounts. Chemistry and mechanics subsequently co-evolved for 24 simulation units. Controls received no pulse. Both source clocks were used.

The registered dose-normalized target response differs between retained states in both histories, for both dose signs and both analysis windows:

| History | State-effect RMS, 0–6 | State-effect RMS, 0–24 | Resolution threshold |
| --- | ---: | ---: | ---: |
| 1101 | 0.5360–0.5371 | 0.2680–0.2686 | 0.01 |
| 1103 | 0.5009–0.5009 | 0.2505–0.2505 | 0.01 |

Ranges span the two pulse signs at the refined clock. RMS measures the high-minus-low difference between pulse-minus-control target amount responses, normalized by the absolute delivered activator amount and averaged across activator/inhibitor and the declared time window. These are dimensionless response differences, not percentages or counts of cell types.

Matching the starting surroundings does not erase the state-dependent response. This rules out different starting neighbor chemistry, shapes or polarity as the sole explanation of the measured difference in these preparations. It does not rule out dependence on the common surrounding tissue, or later feedback between the target and its surroundings.

The response difference is transient; the retained chemical-state difference is not erased during the observation window. Exploratory 6–24 response RMS is only 0.0020–0.0033, below the primary 0.01 effect-size floor. The 0–24 RMS is about half the 0–6 RMS because the same early response occupies a four-times-longer averaging window. It must not be interpreted as a sustained 24-unit response difference. Meanwhile, the unpulsed target activator endpoints are approximately 0.02496 versus 1.06556 in history 1101, and 0.0009985 versus 1.30919 in history 1103. The late-window and endpoint descriptions are exploratory, not new preregistered gates.

![Retained baseline states and transient dose-response differences](../archive/study-reviews/2026-10-19-current-context-response/response-and-retention.png)

## Numerical and storage checks

The independent review confirms all 24 path checks and 12 paired-timestep checks passed. Maximum normalized response waveform discrepancy between clocks is 0.00030545, below 0.01. All eight history/sign/window effect classifications agree across clocks. CPU-prefix and exact restart/replay checks are recorded for every path.

A separate saved-data audit verifies source/input/output hashes, reconstructed transfers and doses, non-target chemical preservation, unchanged nonchemical preparation fields, full observation grids, physical and conservative transport checks, timestep metrics and reconstructed classifications. Independent BDF integration checks the frozen references and normalized pulse-minus-control waveforms. This audits recorded CPU-prefix/replay results; it does not independently rerun the full mechanical trajectories.

The single-pass writer leaves the numerical backend unchanged. All twelve low-state sham paths have exactly equal saved histories and chemistry arrays to their corresponding previously reviewed optimized paths. Their summed runtime fell from 13,945.4 to 10,177.2 seconds (27.0% less time; 1.37× historical throughput). Because executions occurred at different times, this is a historical comparison rather than a controlled full-run speed benchmark. The separate matched checkpoint benchmark establishes the writer's lossless storage speedup.

## Scope and next test

This strengthens evidence for a persistent, state-dependent chemical phenotype under a shared initial environment. It does not establish autonomous identity, irreversible commitment, a biological lineage, or persistence through division. Only the low-state recipient environment and two selected existing histories were tested; the target was challenged immediately after transfer, and neighbors subsequently evolved freely.

Next priority: repeat the reciprocal preparation using the current **high-state recipient environment**. Both target states should again start with identical neighbor chemistry, geometry and polarity, with the same dose and clock controls. This tests whether the finding depends on choosing the low-state environment. Extend to history 1102 before making a cohort-wide claim. No new simulation is launched by this review.

Independent BDF maximum log discrepancy: 1.108e-10; dose-normalized waveform discrepancy: 2.045e-08 (limit 1e-5). Maximum paired-clock chemical log discrepancy: 1.150e-06. [Review evidence](../archive/study-reviews/2026-10-19-current-context-response/review.json).
