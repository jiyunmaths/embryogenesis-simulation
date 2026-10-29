# Delayed crossed-age challenge on frozen geometry

Register the challenge before computing its responses. The accepted immediate [moving crossed-age test](moving_crossed_age_response_assessment.md) shows that late chemical states give distinct responses in an early environment. This follow-up asks whether that distinction remains after the transferred cells and finite neighbors have had time to adjust.

## Fixed design

Use histories **1101, 1102 and 1103**, the original t78 low/high donor IDs and the same high-recipient position. Cross donor-state age t18/t78 with environment age t18/t78; include all four combinations, not only the two transplants. Geometry, volumes and conservative transport remain fixed at the recipient's original environmental age. All 16 cells' chemical states evolve, with no clamped or infinite reservoir.

**Wait 24 model units, then challenge for six units**, observing every 0.15. Reuse the 24 accepted unpulsed frozen trajectories (one per history, age combination and donor state) from `crossed-age-response`. Their DOP853 and Radau solutions already cover the full wait. This interval is the existing audited horizon, not a history-specific tuning choice. Earlier long-window results were already inspected; this is a follow-up in known histories, not a blinded or independent-cohort validation. Waiting 24 units does not establish equilibration.

Retain each solver's **own complete post-wait state**, including every neighbor. DOP853 challenges start from the DOP853 waiting endpoint; Radau challenges start from the Radau endpoint. Using the same endpoint for both would hide error inherited through the wait. Retain the original transfer initial state and the two challenge initial states separately.

Each of the 24 preparations receives a new unpulsed control, a negative activator amount pulse and a positive pulse: **72 new chemical trajectories**, each evaluated by two solvers. The independent replication unit is three existing histories. The 72 paths and 54 factorial comparisons are nested interventions, not additional histories.

Keep the original absolute doses: history1101, 0.00041760009181237125; history1102, 0.0004430254169254179; history1103, 0.0005392555844744958. Require each dose to be at most10% of the target activator amount after waiting, in both solver endpoints and every preparation. If any dose fails this rule, stop before registration/execution of challenges and report the failure; do not silently reduce doses or select a different waiting interval. Concentration copies and subsequent pulses are externally supplied interventions, not conservative cell exchanges.

## Outcomes and interpretation

Subtract each pulse's own new unpulsed continuation, multiply target concentration differences by its fixed cell volume, and divide by the absolute delivered activator dose. Compare the two-component response waveforms over the six-unit challenge. The two primary contrasts are late-state separation in the early environment and early-state separation in the late environment: 12 nested comparisons across three histories and both signs. Also report all four state separations, the two state-age effects, two environment-age effects and age interaction:54 total comparisons.

Use the existing RMS effect floor0.01, or five times the DOP853/Radau RMS discrepancy in the relevant contrast, whichever is larger. Require both solvers to agree on whether the effect exceeds the threshold. Report immediate and delayed classifications and descriptive waveform changes without converting effect magnitudes into causal percentages. Preserve unresolved effects as valid outcomes.

Separately track target and unweighted nontarget log-concentration RMS separation between the low/high preparations throughout the wait and unpulsed challenge. These are descriptive diagnostics, without an equilibrium, commitment or identity cutoff. A small initial distinction that grows during the wait must not be described as an identity present at transfer.

Neighbors can acquire different chemical states during the wait. A delayed response difference therefore supports retained **coupled-tissue history dependence**, not cell-intrinsic memory under identical current surroundings. An unresolved response does not prove equality. This frozen assay does not establish moving-geometry persistence, a requirement for polarity, lineage inheritance or biological identity.

## Numerical checks and next decision

Use unchanged Gierer–Meinhardt kinetics and conservative contact transport, DOP853/Radau at rtol1e-12/atol1e-14, and maximum chemical-log and normalized-response discrepancies of1e-5, including inherited waiting error. Verify all accepted input hashes, conservative volume-weighted transport, full-tissue starts, pulse amounts, positive chemistry and time axes.

Before acceptance, perform a separate audit that implements the equations and contrasts independently: integrate every wait from its original transferred state using BDF, pulse that BDF endpoint, then integrate all 72 BDF challenges. Compare whole waiting/challenge paths and normalized responses, reconstruct all 54 classifications and the target/neighbor separation diagnostics. Reusing the original waiting arrays saves computation without excluding their numerical error from validation.

If late-state responses remain resolved after waiting, propose a small moving transfer–wait–challenge confirmation using the accepted optimized GPU backend. If they disappear, report the immediate result as transient at this tested waiting interval and investigate state convergence before expensive moving runs. If initially weak early states acquire distinctions, report new divergence during the wait separately from retention. Do not expand an onset-time grid or automatically launch a 3D run.

New data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/delayed-crossed-age-response`. This small frozen ODE screen runs on CPU; no mechanics kernel or backend is changed. Prepare with `python -m embryo.delayed_crossed_age_response prepare`, then `run`. Preserve the registered protocol and record acceptance separately from execution status.
