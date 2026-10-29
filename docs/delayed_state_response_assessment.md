# Delayed crossed-state response: assessment

**The chemical response difference survives a 24-unit wait in all three histories.** This supports retained, history-dependent behavior of the coupled tissue beyond the immediate transfer transient. It does not isolate autonomous cell memory: finite neighbors can acquire different states during the wait.

## Design and results

Reuse the accepted crossed assay's complete unpulsed relaxation trajectories. At elapsed 24 after transfer, challenge each full tissue state with control, −Q or +Q, using exactly the same common absolute dose as the immediate assay. Integrate a further 24 units on fixed geometry, with all neighbors evolving. There are 36 new trajectories nested in three existing histories. No new developmental histories or moving-mechanics trajectories were generated.

Primary 0–6 response contrasts are time-weighted two-species RMS differences in dose-normalized target chemical amounts. Ranges cover both signs and, for the state effect, both recipient contexts.

| History | State contrast within a common starting context | Context contrast at low starting state | Context contrast at high starting state | Interaction |
| --- | ---: | ---: | ---: | ---: |
| 1101 | 0.529730–0.532516 | 0.000278–0.000315 | 0.009934–0.009989 | 0.009912–0.009944 |
| 1102 | 0.529681–0.532565 | 0.000231–0.000258 | 0.008313–0.008353 | 0.008312–0.008335 |
| 1103 | 0.501542–0.505655 | 0.000256–0.000267 | 0.006370 | 0.006391 |

State effects resolve for both signs in both contexts in all three histories, over both windows. Context and interaction effects fall below the registered 0.01 resolution threshold in every history, over both windows. History 1101's high-state context effect (up to 0.009989) is particularly close to the cutoff: this is an unresolved effect under the chosen criterion, not evidence of zero influence or equivalence.

In the immediate assay, high-state context contrasts were about 0.032–0.034 in histories 1101/1102. After the wait they are about 0.0083–0.0100, whereas the state contrasts remain about 0.53. This is consistent with a transient contribution to the larger immediate context effects; the assay does not prove all transfer relaxation has ended. Absolute doses are unchanged, allowing the comparison without a dose redefinition.

Unpulsed low/high target states remain separated through elapsed 48 after transfer: two-species log-RMS separation is 2.77–2.81 in histories 1101/1102 and 5.35–5.41 in history 1103. Those separation measures change very little during the final 24 units, but constancy of a separation measure is not a full equilibrium/stability proof.

## Scope

The target starting state was varied within a common **initial** recipient context. By the challenge, the neighbors have co-evolved and may differ, even though geometry is fixed. Thus this demonstrates retained behavioral differences in a coupled finite tissue system. It does not establish that the target stores the difference independently of the network, or that new lineage identities have emerged.

The 24-unit delay was chosen as the existing accepted relaxation horizon after its state-persistence result was known. This is an outcome-informed follow-up; the new challenge responses were not known when its protocol was registered. Transfer remains an externally accounted concentration intervention, rather than a conservative whole-cell transplant. Histories, not the 60 nested contrast records, are independent units.

## Numerical review and storage

All 22 targeted tests pass. All 36 production trajectories pass DOP853/Radau checks. An independent BDF audit reintegrates all 12 original relaxation trajectories, then all 36 challenges from its own full relaxation endpoints. Maximum challenge full-path log discrepancy is 3.621e-10; maximum dose-normalized waveform discrepancy is 3.390e-7, below the registered 1e-5 limits. All 60 contrast classifications and continuous distances reproduce, including unresolved outcomes. The audit verifies inputs, output hashes, unchanged doses, continuation endpoints, conservative transport, positivity and unpulsed separation. Production took 3.44 seconds; the independent audit took 2.49 seconds. These runtimes exclude the already accepted relaxation calculations reused as inputs.

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/delayed-state-response`.

See [design](delayed_state_response.md), [acceptance record](delayed_state_response_assessment.json), and [audit](../archive/study-reviews/2026-10-17-delayed-state-response/review.json). Production solver files and old accepted evidence were unchanged.

## Next test

Repeat the crossed transfer, fixed waiting period and delayed challenge with mechanics co-evolving on the original qualified GPU backend. Use matched unpulsed controls, paired timesteps and exact restart checks. The waiting period must itself use moving mechanics; attaching motion only after a frozen wait would answer a different question. This tests whether the retained response survives remodeling after transfer. Isolating target-intrinsic storage will additionally require controlling or resetting the current neighbor context.

No moving experiment was launched by this assessment. Optimized-backend qualification remains stopped; no manuscript or ledger claims were promoted automatically.
