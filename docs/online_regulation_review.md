# Review of the completed online regulatory test

**The full test remains unqualified.** Both patterned-start branches pass all
registered gates. Both near-uniform branches fail only the independent
Radau–BDF agreement gate. Preserve the original
[assessment](online_regulation_assessment.md), [audit](../archive/study-reviews/2026-10-28-online-regulation/review.json)
and [protocol](online_regulation.md); this review changes no limit or result.

The experiment reuses **one history, 1101**, over physical time 258–270.
Near-uniform and patterned N/G/F preparations are placed into its mature
16-cell geometry, which divides to 32 cells. Chemistry runs online as mechanics
produces geometry, but the new regulatory circuit does not influence mechanics
or polarity. The two mechanical timesteps are numerical repeats, not additional
histories.

## What passed

- At each mechanical timestep, all 161 saved geometry observations, all sixteen
  division audits and the complete mechanical endpoint reproduce the accepted
  source trajectory bitwise. Physical quality checks pass.
- Online chemistry remains positive without clipping. Maximum cumulative
  ligand-budget error is 3.52e-16, against 1e-10. Division amount/capacity
  conservation and birth-concentration checks also pass.
- Maximum full/half chemistry-step discrepancy is 1.38e-5, against 0.001.
  Fine/refined mechanical-clock discrepancies are 0.00644 for near-uniform
  and 0.00184 for patterned starts, against 0.01.
- Online chemistry agrees with both independent references within its 0.001
  gate, and with the earlier accepted recorded-geometry replay within 0.01.
  These passes do not override the separate reference-consistency failure.

## The failed check

Errors below are maximum absolute log concentration ratios over the saved
observations and both sides of division, not differences in final cell counts.

| Preparation | Mechanical timestep | Radau–BDF discrepancy | Limit | Branch result |
| --- | ---: | ---: | ---: | --- |
| Near-uniform | 0.001875 | 3.7874e-5 | 1e-5 | Fail |
| Near-uniform | 0.0009375 | 8.5024e-5 | 1e-5 | Fail |
| Patterned | 0.001875 | 5.2723e-7 | 1e-5 | Pass |
| Patterned | 0.0009375 | 7.6921e-7 | 1e-5 | Pass |

For the near-uniform preparations, the first saved exceedance occurs at elapsed
5.10/5.175. Both discrepancies peak at elapsed 8.40 (physical 266.40), in
regulator G of cell 61, when all 32 cells are present. Final discrepancies are
2.25e-5/5.22e-5. Halving the mechanical timestep therefore does not resolve this
reference disagreement. The location of the maximum is not proof of where the
numerical error originated, or which solver is more accurate.

One concrete issue to investigate is reference integration across geometry
knots. The audit linearly interpolates native-step volumes and conductances,
so the dilution rate changes discontinuously at each volume-slope knot. Radau
and BDF restart at divisions, but can step across multiple native geometry
intervals: their maximum step is 0.01875, versus mechanical intervals of
0.001875/0.0009375. Small errors can also amplify during formation. These are
possible explanations, **not demonstrated causes** of the failed check.

## What the profiles show

An additional saved-data analysis follows actual parent/daughter IDs rather
than inferring inheritance from population counts. It checks both online
chemistry paths and both independent solvers, using all three registered
threshold pairs: 0.15/0.85, 0.20/0.80 and 0.25/0.75.

The patterned preparation starts with nine N-high and seven G-high mothers.
At the endpoint, **32/32 daughters retain their initial mother's profile
class**, yielding eighteen N-high and fourteen G-high cells. Cellwise labels
agree across all four numerical paths, both mechanical clocks and all three
threshold pairs. This supports conditional profile retention over this bounded
division window. Copied initial concentrations, inherited secretion/uptake and
continued network support remain part of the experiment; autonomous identity,
commitment or long-term lineage memory do not follow.

The near-uniform preparation begins with sixteen intermediate profiles and
ends with sixteen N-high and sixteen G-high cells, with identical cellwise
classifications across the same numerical comparisons. This is a consistent
**descriptive outcome**, but the failed trajectory gate excludes these branches
from full numerical acceptance. It does not weaken the separate, previously
accepted offline replay, nor does that replay repair this failed audit.

The twelve-unit N/G/F result is not a matched improvement over the older GM
inheritance experiment: chemistry, preparation and follow-up duration differ.
No new developmental history or regulatory development from a zygote is tested.

## Next decision

Before adding regulatory feedback, perform a separately specified **CPU-only
reference check on the existing native geometry**. Compare references that
respect every volume-slope knot, retain both sides of divisions and independently
audit the ligand budget. Keep the same equations, initial conditions, horizon
and 1e-5 agreement limit. Record any further refinement as a new result, retaining
the present failure. Repeating GPU mechanics is unnecessary for that check.
No further simulation was launched during this review.

The live stage took 32.1 minutes and the independent audit 53.1 seconds; the
pipeline finished on 28 October at 23:35 America/New_York. The review rechecked
153 pinned source/input/output/reference hashes and calculated the cellwise
diagnostics without new ODE solves. Reproduce that analysis with
`archive/study-reviews/2026-10-28-online-regulation/diagnose.py`; its
[machine-readable output](../archive/study-reviews/2026-10-28-online-regulation/diagnostics.json)
retains per-sample discrepancies and per-method profile counts.
