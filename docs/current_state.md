# Current scientific decisions

This is the short entry point for the study's current decisions. The
[README](../README.md) defines the model and claims; the
[results ledger](results_ledger.md) records evidence and qualification; dated
execution history belongs in the [lab notebook](lab_notebook.md).

## What is established, and what is not

- **Chemical organization:** the model supports conditional, network-dependent
  chemical differentiation. Initiation and maintenance are different questions.
  The qualified fresh-history evidence is stronger than mature restarts; older
  no-carry results retain their historical-method limitations.
- **Cell identity:** persistent chemical roles and context-dependent responses
  are model behaviors. Autonomous commitment, experimentally validated identity,
  and reliable inheritance are not established.
- **Shape:** contact organization is measurable, but a new tissue axis and
  experimentally calibrated developmental shape are not established. Production
  contact conductances and mechanics still require physical calibration.
- **Prediction:** the reduced N/G circuit fails the early response benchmark's
  joint fraction/rank criteria. Successful label reconstruction is measurement
  validation, not validation of regulatory dynamics. There is no successful
  mechanistic developmental prediction excluded from fitting yet.

## Present bounded question

Does spatial ligand remove the N/G ordering constraint of the shared-ligand
assay? Combining the current intracellular equilibrium equations shows that
all cells with common regulatory coefficients lie on the same strictly
decreasing N/G curve, even with cell-specific signals. The previous suggestion
that spatial ligand alone could remove this equilibrium constraint was wrong.

The [completed analytic and saved-data check](regulatory_constraint_assessment.md)
uses all six first-intact-32-cell preparations from three existing histories, both
source clocks and four previously saved native full-ligand solver variants.
These are three reused independent histories, not six or twenty-four new
experiments. No new ODE integration, equilibrium search, developmental run,
parameter sweep or GPU qualification is needed for this question.

All six preparations end with inverse N/G ranks across the four numerical
variants, despite heterogeneous ligand. Sixteen of 24 endpoints pass both
strict stationarity gates; history 1201's eight endpoints narrowly miss the
absolute-rate gate. The analytic constraint is exact; these saved paths are a
supporting check. Independent reconstruction passes. Spatial ligand alone is
therefore closed as a proposed remedy for equilibrium ordering.

The check must retain numerical and rank qualifications. A near-stationary
finite-time state is not an accepted equilibrium; agreement of an algebraic
curve residual with zero does not itself establish stationarity. Two source histories fail
their whole-trajectory source-clock comparison, even though the selected
frozen native integrations pass their individual numerical gates.

## Closed work and external dependencies

- The four early Saiz litters and NG-2/4/5/7 are development/calibration data,
  including the adaptively reused rank observations. Late Saiz outcomes and
  reserved live-reporter outcomes remain closed.
- ICM-specific live forecasts need verified forecast-time membership labels.
  Terminal membership is not an acceptable substitute. A local request draft
  exists; no request has been sent.
- Physical contact calibration needs sample-linked pressure brackets, pipette
  radii and a reliable sample crosswalk. The bounded public-file search is
  closed. Retrospective radius/area predictors do not supply those inputs.

## Work rule and next decision

Use one question, one bounded analysis and one report. Reuse existing equations
and saved states, checkpoint the relevant source, and stop once the decision is
resolved. Do not create another assay chain to answer an algebraic question.
If the structural constraint is confirmed, a changed intracellular mechanism
needs independent biological motivation and a declared observable before any
refitting; increasing ligand resolution alone is not a remedy.
