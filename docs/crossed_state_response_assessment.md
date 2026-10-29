# Crossed state/context response: frozen-stage assessment

**Starting target chemistry changes the response even within the same starting tissue context in all three histories.** Context also matters, particularly for the high starting state in histories 1101 and 1102. This is a factorial response result on frozen geometry with evolving finite neighbors, not a moving-transplant or autonomous-identity result.

## What was done

Cross low/high target activator–inhibitor concentrations with low/high recipient tissue contexts at time 330 in histories 1101–1103. Each context supplies fixed geometry, volumes and transport, plus the non-target initial chemistry. All cells' chemistry then evolves. Same-state transfers are exact shams; cross-state transfers change only the target concentration pair, with the externally added/removed species amounts recorded.

Each of the four preparations receives control, negative or positive activator stimulation. The common absolute dose is 10% of the smallest initial target activator amount across all four preparations within that history. This is a newly registered common-dose definition, rather than assuming the previous intact-preparation minimum remains valid after transfer. Thirty-six trajectories were solved by DOP853/Radau and independently repeated with BDF. Independent units remain three existing histories.

Responses are chemical amount differences from the corresponding transferred, unpulsed control, divided by the dose. The table gives primary 0–6 two-species waveform RMS contrasts, ranging over both signs and, for the state contrast, both contexts.

| History | State contrast within a common context | Context contrast at low state | Context contrast at high state | State–context interaction |
| --- | ---: | ---: | ---: | ---: |
| 1101 | 0.531–0.539 | 0.00165–0.00184 | 0.0336–0.0338 | 0.0346–0.0348 |
| 1102 | 0.531–0.539 | 0.00160–0.00179 | 0.0321–0.0324 | 0.0332–0.0333 |
| 1103 | 0.499–0.506 | 0.000562–0.000574 | 0.00983 | 0.00972–0.00973 |

The registered resolution threshold is 0.01; numerical uncertainty did not raise it. State contrasts resolve in both contexts, for both signs, in all three histories. Context effects at low state remain below threshold. Context effects at high state and interactions resolve in histories 1101 and 1102, but not 1103. The latter's primary high-state context effect is close to the threshold: report it continuously, rather than calling it absent. The 0–24 secondary window yields the same classifications. These are nested contrasts, not independent replicates or population-level statistical significance tests.

## Interpretation and limits

The original low/high response difference is not solely a comparison between different starting surroundings: changing only target chemistry within each common starting context changes behavior. The interaction shows that context sensitivity depends on the starting state. Norms of these different contrasts should not be interpreted as a variance decomposition or percentages of causation.

Unpulsed low/high target states remain separated at elapsed 24 in both contexts: target two-species log-RMS separation is approximately 2.77–2.81 in histories 1101/1102 and 5.35–5.41 in history 1103. This is finite-window persistence after the intervention, not an equilibrium or stability proof. Neighbors evolve differently after different target transfers, so the comparison holds their **initial** context fixed, not their subsequent forcing.

The pulse is delivered immediately after the transfer, and nonlinear reaction kinetics depend on initial concentrations. Early response differences therefore do not by themselves show memory, commitment or distinct lineage identities. Concentration transfer is an external chemical intervention, not a conservative whole-cell transplant; transferred mass is recorded. Geometry and neighbors are grouped into context here and have not been separated. No moving-mechanics transplant has yet been run.

## Numerical acceptance and provenance

Eighteen targeted tests pass. All 36 trajectories pass the production solver checks and independent BDF audit. Maximum BDF full-path log discrepancy is 1.022e-10; maximum dose-normalized waveform discrepancy is 8.164e-8, below the registered 1e-5 limits. The audit reconstructs source transfers, sham behavior, common doses, conservative transport, five factorial contrasts, and unpulsed state separation; all 60 history/sign/window/contrast records reproduce, including unresolved outcomes. Production took 10.53 seconds; the independent audit took 3.69 seconds.

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/crossed-state-response`.

See [registered design](crossed_state_response.md), [acceptance record](crossed_state_response_assessment.json), and [audit](../archive/study-reviews/2026-10-17-crossed-state-response/review.json). The prior accepted model and solver files were unchanged. No optimized GPU qualification was resumed.

## Next decision

Run a delayed equal-dose challenge after an explicitly fixed common-context relaxation period, with matched unpulsed controls, to distinguish immediate transfer response from retained behavioral differences. Keep finite evolving neighbors, record the relaxation trajectory and both initial and prechallenge states, and do not choose the delay based on favorable outcomes. Then repeat the crossed comparison under moving mechanics on the original qualified GPU backend. The delayed frozen screen is inexpensive and should precede the larger GPU study. Neither is launched by this assessment.
