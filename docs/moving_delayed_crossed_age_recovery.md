# Moving delayed crossed-age study: reporting failure and partial review

The study stopped on 25 October at approximately **15:33 EDT**, after 64 of 144 planned paths: all 24 moving wait continuations and all 40 challenge paths for history1101. Histories1102 and1103 have their complete waits but no new challenge trajectories. The stop occurred in report assembly, after the history1101 waveform and classification checks had run. No path-level `failure.json` was recorded, and all 32 completed timestep pairs passed.

## Defect and bounded repair

The waiting-separation report in `moving_delayed_crossed_age_response.assess` searched for a five-field key `(history, environment_age, state_age, donor_state, timestep_level)` using a four-field comparison value that omitted `timestep_level`. The search therefore always raised `StopIteration`. This was a reporting implementation error, not evidence that a physical or numerical gate failed.

The registered source, protocol, numerical kernels, completed trajectories and original failure are retained. A separate [recovery adapter](../embryo/moving_delayed_crossed_age_recovery.py) adds the missing timestep field to that single lookup. Its regression test executes the complete assessment across both crossed-age contexts and both clocks: it reproduces the old exception and verifies eight response records and four waiting-separation records with the repair. The targeted suite passes 61 tests; the four recovery tests were also rerun after a test-only import cleanup.

Recovery is restricted to the exact reviewed stopped status: `StopIteration()`, 64 complete paths and the unchanged registered protocol. It requires the partial audit and pinned recovery sources, rejects any path-level numerical failure, then uses the original resume logic to verify and retain completed paths. It changes no dose, timestep, threshold, mechanics or chemistry. Original status/log snapshots are retained because operational status and logs will advance during recovery. Final acceptance still requires a complete three-history audit.

## What the completed data show

For **history1101 only**, the reconstructed six-unit response comparisons are:

| Donor states → recipient environment | Immediate moving response difference | After 24-unit moving wait | Matched frozen delayed reference |
| --- | --- | --- | --- |
| Late → early (t78 → t18) | 0.55460–0.55490 | **0.41839–0.41843, resolved** | 0.36742–0.36746, resolved |
| Early → late (t18 → t78) | Below threshold | **Unresolved** | Unresolved |

Ranges span the two pulse signs at the refined timestep. Both clocks agree on every classification, with threshold0.01. The maximum normalized response discrepancy between clocks is about2.10e-5, below the unchanged0.01 gate. Tiny unresolved residuals are not interpreted as precise physical differences. The doses remain the accepted frozen doses, and both immediate and delayed moving responses were calculated at those matched amounts.

This extends the late-state response distinction through a moving wait **in one completed history**. It is not yet a three-history response result. In all three histories, the unpulsed late→early target chemical states remain separated after waiting (refined target log-RMS1.66–1.81), with substantial differences in neighbor chemistry (1.07–1.23). Early→late unpulsed preparations nearly converge. These descriptive state measurements do not replace the pending pulse-response comparisons.

Because both neighbors and geometry can diverge during the wait, the interpretation remains **coupled-tissue history dependence**, not cell-intrinsic memory, autonomous identity or a polarity-specific cause. A larger scalar response difference under motion than on frozen geometry does not by itself identify a mechanism.

## Audit and continuation

The [partial audit](../archive/study-reviews/2026-10-25-moving-delayed-crossed-age-recovery/review.py) independently reconstructs completed saved-array conservation, geometry, time axes, timestep errors, pulse amounts, wait junctions and history1101 response classifications. It checks every completed checkpoint hash, reads prepared and endpoint chemistry, and integrates local frozen references and full frozen-wait counterfactuals with an independently implemented BDF equation. It does not rerun mechanics or perform the complete voxel-member audit still required at final acceptance.

The [partial audit passed](../archive/study-reviews/2026-10-25-moving-delayed-crossed-age-recovery/review.json): all64 completed paths,32 timestep pairs and eight history1101 response classifications were checked. It took14 minutes18 seconds, mostly verifying the retained checkpoint files. This is scoped partial validation, not complete three-history acceptance.

The recovery record pins the review, corrected reporting adapter, regression tests and archived failure evidence. The original64 paths are reused; only the remaining80 challenge paths are executed. Their measured predecessor timings imply approximately **5.7 hours of simulation**, with additional verification and checkpoint overhead; allow roughly **5.5–7 hours from relaunch**, excluding the final independent audit. The new process logs to `recovery-run.log`; the original failure log is retained.

Scientific results remain partial. The [registered design](moving_delayed_crossed_age_response.md) and all original numerical limits continue to apply. New data remain in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-delayed-crossed-age-response`.
