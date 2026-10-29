# Chemical-state response differences survive a changing early environment

**Accepted within the registered six-unit, high-recipient scope.** All 72 new moving paths, 36 timestep comparisons and 54 response classifications pass the separate saved-data/checkpoint and independent BDF audit. The 26 targeted software tests also pass. The replication unit remains three existing developmental histories.

## What the experiment answers

The selected late chemical states still respond differently when placed in the early developmental environment and allowed to evolve with moving mechanics. Conversely, the selected early states do not acquire a resolved response distinction merely by being placed in the late environment. Both results hold in each of the three tested histories and for both pulse directions over elapsed 0–6.

The intervention copies only the target activator/inhibitor pair and its numerical corrections. Recipient geometry, polarity, transport and initial neighbor chemistry come from the chosen environmental age; all then evolve. The assay uses the high-recipient position, selected before these runs because the frozen screen showed its strongest environmental modulation there. Early/late mean model times t18/t78, not biological age in hours.

| Donor-state age | Environment age | Moving state-response RMS range | Histories with a resolved distinction for both signs |
| --- | --- | ---: | ---: |
| Early (t18) | Early (t18), reused | 0.001183–0.012707 | 1/3: history 1102 |
| Late (t78) | Early (t18), new | **0.542460–0.556206** | **3/3** |
| Early (t18) | Late (t78), new | **0.000135–0.001619** | **0/3** |
| Late (t78) | Late (t78), reused | 0.450354–0.457720 | 3/3 |

Ranges cover both pulse directions and all three histories at the refined timestep. RMS measures the difference between the two dose-normalized, control-subtracted target **amount-response waveforms**, including both chemicals and each trajectory's changing volume. It is dimensionless, not a percentage. The registered threshold is 0.01 here. There are six nested sign comparisons per row; **the replication unit remains three existing histories**.

The new late-state/early-environment effects span 0.55330–0.55621 in history 1101, 0.54717–0.55016 in history 1102, and 0.54246–0.54638 in history 1103. Early-state/late-environment effects remain below 0.00162. The result is not confined to one history or one pulse direction.

![Audited moving and frozen response distinctions in each history.](../archive/study-reviews/2026-10-24-moving-crossed-age-response/moving-crossed-age-responses.png)

## The surrounding tissue still matters

Holding the supplied late-state pair fixed while changing environment age changes the state-contrast waveform by RMS **0.40421–0.43773**. The age interaction also resolves in all three histories and both signs, at **0.40752–0.43701**. These compare signed waveforms; they are not differences between scalar RMS magnitudes and cannot be interpreted as percentages of causal contribution.

Compared with frozen geometry, the late-state distinction in the early environment changes by waveform RMS **0.01095–0.01820**, while remaining above the classification threshold. Thus the moving calculation supports the frozen screen's primary classifications without establishing that freezing geometry is quantitatively interchangeable with motion.

The bounded conclusion is that the supplied chemical state contributes to immediate response behavior in either tested environment, and the surrounding tissue modifies that behavior. The early environment is sufficient to express the tested late-state distinction; this does not make the environment irrelevant to its original formation or longer-term maintenance.

## Numerical review and efficiency

The study finished on **23 October 2026 at 23:43 America/New_York**, taking 18,208 seconds (5 h 3 min 28 s) of recorded coordinator time. It used the accepted optimized GPU backend. Seventy-two same-age moving prefixes were reused; only the two cross-age preparations required new mechanics. No new developmental histories were generated.

The separate review checks all source/output hashes, unchanged nonchemical preparation arrays, donor/recipient ages and cell correspondence, compensated transfer and pulse amounts, CPU/GPU prefix and exact-replay records, checkpoint endpoints, conservative transport, physical checks, all 36 timestep pairs and all 54 response classifications. It independently integrates BDF frozen references and reconstructs the response calculations without importing the production analysis functions. This is a saved-data and independent chemical-integration audit, not a second full mechanical rerun or an external human review.

Maximum normalized-response timestep discrepancy is **4.03813e-5**, below the 0.01 limit. The maximum new-path chemical log discrepancy between clocks is **1.65238e-5**, below 0.005. The independent BDF audit gives maximum normalized frozen-response discrepancy **1.12377e-7**, below 1e-5; maximum new-path frozen chemical log discrepancy is **1.60430e-10**. All 54 classifications agree across the two moving clocks, including the 12 primary cross-age comparisons. Every primary classification also agrees with the frozen prediction.

Maximum volume error is 0.011522, minimum resolved radius 8.511 grid units, maximum boundary occupancy 7.44e-10, and maximum conservative-transport residual 2.89e-15. All inherited physical limits pass. The separate audit took 930 seconds, largely reading and checking the large phase-field checkpoints.

The [machine-readable acceptance](moving_crossed_age_response_assessment.json) links the [full audit](../archive/study-reviews/2026-10-24-moving-crossed-age-response/review.json), source/output hashes and numerical maxima. The original execution status remains `completed_pending_review`; this separate acceptance record carries the review decision.

## What this does not establish, and the next decision

This is an immediate challenge after externally copying concentrations. Late states start much farther apart than the nearly uniform early states, and nonlinear kinetics already predicts concentration-dependent responses. The experiment does not establish a new memory mechanism, irreversible commitment, biological function, autonomous identity or a causal requirement for polarity. It also does not isolate geometry from neighbor chemistry, estimate prevalence across cells, or locate an exact developmental onset.

The immediate crossed-age question is now closed at this declared scope. For the identity question, the next discriminating test is a **delayed crossed-age challenge**: allow transferred states and their finite surroundings to adjust for a fixed, predeclared interval before applying the same kind of pulse. Start with a cheap frozen transfer–wait–challenge screen, verify dose safety after waiting, then choose a small moving confirmation if warranted. This tests whether the response distinction outlasts the immediate preparation rather than repeating it. Independent-history replication remains necessary for generality; a larger onset-time grid is not the next priority. No new simulation is launched by this assessment.
