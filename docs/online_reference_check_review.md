# Interpretation of the native-geometry reference check

**The registered follow-up remains failed.** Explicitly resolving every native
geometry interval reduces the original discrepancy, and all tighter-tolerance
solver pairs pass. However, both original-tolerance near-uniform solver pairs
and both corresponding BDF tolerance-refinement comparisons fail. The
[complete assessment](online_reference_check_assessment.md) retains all eight
cases; neither failed reference study is retroactively accepted.

## What the intervention establishes

The check changes only how the independent CPU reference integrates the saved
geometry. Both solvers now stop at every volume-slope boundary and use the
appropriate one-sided dilution rate. The chemistry, initial states, mechanical
paths, division rules, time window and acceptance limits are unchanged. Both
original and tenfold tighter tolerances were specified before running.

| Near-uniform preparation | Fine mechanical clock | Refined mechanical clock |
| --- | ---: | ---: |
| Original audit: Radau/BDF error at saved observations | 3.7874e-5 | 8.5024e-5 |
| Native boundaries, original tolerances: Radau/BDF error | 1.6160e-5 | 3.2592e-5 |
| Native boundaries, tighter tolerances: Radau/BDF error | 1.7658e-6 | 3.3153e-6 |
| Radau original/tighter tolerance error | 6.6585e-10 | 3.3001e-10 |
| BDF original/tighter tolerance error | 1.4394e-5 | 2.9277e-5 |

The limit is 1e-5. The new comparisons cover **every native geometry boundary**
and both sides of each division, a denser screen than the old audit's 0.075-unit
observations. All four patterned-start solver comparisons pass, as do their
tolerance-refinement checks.

This supports a numerical reference-integration explanation for the discrepancy.
The remaining error is strongly dependent on BDF tolerance: tightening by ten
reduces its disagreement with Radau by approximately ten, while Radau changes
by less than 7e-10. The finer mechanical clock also doubles the number of BDF
restarts, from 6,400 to 12,800 per path. Accumulated multistep startup error is
therefore a plausible explanation for its larger discrepancy on the finer
geometry. This mechanism has not been isolated in a separate controlled test;
do not attribute the entire old failure solely to missed volume-slope knots.

## Checks that remain satisfactory

All sixteen reference trajectories (eight cases × two solvers) are positive
and finite at accepted internal steps. Every conservation, event and
online-reference comparison passes. The maximum ligand-budget residual is
1.04e-11 against 1e-8; the maximum online half-step/reference log difference is
3.28e-5 against 0.001. Near-uniform online/reference errors against the stable
Radau solution are 4.77e-6 and 4.06e-7 at the two mechanical clocks. The original
mechanical, preflight, online-substep and cross-clock checks remain intact.

All new numerical paths agree cellwise with the saved online endpoint
classification at all three threshold pairs. The near-uniform starts yield
16 N-high/16 G-high profiles; patterned starts yield 18/14, with all 32 daughters
retaining their initial maternal profile class. These observations do not
override the failed numerical gates or add independent histories. This is
still one reused history, 1101, over physical time 258–270, with no regulatory
feedback to mechanics or claim of autonomous identity.

## Decision

Keep the adapter's full qualification open and stop before adding feedback.
Do not select only the passing tighter runs, relax the limit or automatically
launch another tolerance ladder. A useful next reference-only check would
compare the stable interval-resolved Radau concentration solution with an
independently implemented amount-form reference that integrates continuously
within division epochs. Amount equations avoid the discontinuous dilution
coefficient and the need for thousands of BDF restarts. That would test the
reference formulation directly without rerunning GPU mechanics. Its solver
and refinement criteria should be fixed before execution.

## Reproduction and execution record

The [protocol](online_reference_check.md) pins 161 source/input/reference files.
Six focused checks pass, including one-sided volume derivatives, exact
piecewise dilution and an independent amount-equation comparison. Eight CPU
workers completed the full calculation and assessment in 108.4 seconds on
29 October, 07:09–07:11 America/New_York. No GPU was used and no further job
was queued. Sources and arrays are in the selected data4 output folder under
`studies/online-regulation/native-knot-reference`.

The coordinator log retains two SciPy BDF warnings at its internal difference
array update. The installed implementation allocates higher differences with
`numpy.empty`; the first-step update reads a higher difference before that
scratch row is replaced, and returns before using it for order selection.
No library code or warning filter was changed. All returned solution states
and all numerical gates were checked explicitly; the reference failures remain
reported independently of those warnings.
