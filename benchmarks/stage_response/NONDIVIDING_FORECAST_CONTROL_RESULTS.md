# Matched nondividing controls: extra forecast error is associated with division

Date: 2026-11-08. On the matched development subset, linear extrapolation incurs
an additional **9.24 percentage-point penalty across division** relative to
uninterrupted control tracks. This contrast is positive in all four embryos for
both NANOG and GATA6. It is a division-associated fluorescence finding, not proof
of a causal regulatory reset or a successful mechanistic model prediction.

[Registered protocol](NONDIVIDING_FORECAST_CONTROL.md),
[previous forecast comparison](DIVISION_FORECAST_BASELINES_RESULTS.md).

## Matching and coverage

Controls come from the same embryo and exact recording frame as each target
mother. Each control has one uninterrupted four-hour path, with no division
crossed inside the window. Its pre-observations and scored times exactly match
the target's finite native schedules. No matching on signal amplitude, slope,
fate, spatial position or postwindow survival was performed. Quality masks,
forecasts, normalization and hour weights are unchanged.

| Development embryo | Original targets | Matched targets | Target-control pairs | Unique control windows |
| --- | ---: | ---: | ---: | ---: |
| NG-2 | 64 | 60 | 1,654 | 1,197 |
| NG-4 | 22 | 22 | 353 | 330 |
| NG-5 | 61 | 60 | 1,366 | 1,044 |
| NG-7 | 54 | 54 | 1,282 | 877 |
| Total | 201 | **196** | 4,655 | 3,448 |

Five divisions remain unmatched and are explicitly listed in the ledgers.
All losses in the paired contrast use the same 196 targets. Their joint
constant/linear errors are 7.31%/18.33%, compared with 7.29%/18.26% for all
201 targets in the earlier report. No unmatched loss was replaced with zero.

A control's single trace is evaluated under the target's two half-weight daughter
time schedules. Repeated timestamps refer to the same observed cell, not two
control daughters or extra independent observations. There are 997 control
windows reused across targets, with maximum reuse five; adjacent windows may
also overlap. The ledgers identify 9,958 unique scored control node observations.
Controls are averaged within target, targets within embryo, then embryos equally.
Four embryo recordings remain the reporting units, not 4,655 independent pairs.

## Forecast scores and main contrast

Errors are mean absolute raw fluorescence residuals as a percentage of each
mother/control prewindow median. Joint N/G weights the two reporters equally.

| Matched group | Constant forecast error | Linear forecast error | Linear minus constant |
| --- | ---: | ---: | ---: |
| Dividing targets | 7.31% | 18.33% | +11.03 points |
| Nondividing controls | 4.92% | 6.71% | +1.79 points |
| Difference of penalties | | | **+9.24 points** |

This difference of penalties is the registered primary contrast; the raw
18.33% versus 6.71% comparison alone does not account for the groups' different
constant-forecast errors. Excess penalty is +5.68 points in the first hour and
+12.80 points in the second hour.

| Embryo | Division linear penalty | Control linear penalty | Excess across division |
| --- | ---: | ---: | ---: |
| NG-2 | +6.43 | −0.50 | +6.93 |
| NG-4 | +17.20 | +3.01 | +14.20 |
| NG-5 | +11.06 | +2.49 | +8.57 |
| NG-7 | +9.42 | +2.16 | +7.27 |

Values are percentage points of the respective raw prebaseline. Negative control
penalty in NG-2 means linear outperforms constant there; constant is not uniformly
better for every nondividing embryo. Across embryos, NANOG's excess penalty is
+11.30 points and GATA6's +7.18, each positive in 4/4. Companion Histone gives
+7.52 points overall, positive in 3/4, using its explicitly available pairs.
All four embryos have Histone-usable matched targets, but not every primary
control pair necessarily has usable Histone.

## Interpretation

A general inability to extrapolate these signals is insufficient to describe the
whole result: under the registered matching, the linear penalty is substantially
larger across division. However, this does **not** distinguish biological
regulation from division-associated reporter, nuclear segmentation or imaging
changes. Dividing and uninterrupted cells differ in cell-cycle phase and may
also differ in state, position and ancestry. Both selection rules depend on
future track coverage and missingness. Normalized error remains sensitive to
additive fluorescence background. No randomized intervention or population
significance claim is made.

The result supports prioritizing a division-aware observation hypothesis rather
than immediately retuning GRN degradation or response constants. It does not
identify such constants, prove an activator–inhibitor mechanism, or establish
cell identity. The persistent importance of the simple constant reference must
be carried into any subsequent predictive comparison.

## Verification

Twenty-one targeted tests pass (eight new matching tests and thirteen forecast
tests). A separate implementation reconstructs structural candidate sets, all
marker eligibility decisions, 4,655 accepted control pairs, 27,890 channel/model
forecasts and 247,032 predicted values. Maximum discrepancies are 2.84e-13 for
coefficients/predictions and 1.21e-15 for scores, within the fixed 1e-12 gate.
It verifies 24 pinned inputs, four output ledgers, unchanged target scores and
all weighted aggregates. Aggregate contrast signs were also checked against
per-embryo results.

Only canonical NG-2/4/5/7 observations were opened. NG-1/3 remain reserved and
NG-6 quarantined. Earlier schema exposure of evaluation embryos remains disclosed.
No original late outcomes, treated recordings, mechanistic fits or new GPU runs
were used. Computation took 9.03 seconds; no job remains running.

## Next decision

Register one minimal division-aware fluorescence forecast and compare it with
constant continuation using leave-one-development-embryo-out evaluation. A shared
postdivision adjustment per reporter/hour, learned only from the other embryos,
is a candidate observation hypothesis; do not choose its form or thresholds on
NG-1/3. Carry this control result as development evidence, not an independent
validation of that candidate. Require predictive improvement before treating the
added observation structure as useful. This is the next step before any change
to the biological GRN kinetics; the reserved embryos remain closed until a full
forecast and acceptance protocol is frozen.

## Artifacts

Data root:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/nondividing-forecast-control-v1/`.
Contains registration, four detailed pair ledgers, `result.json` and `review.json`.
Implementation: `nondividing_forecast.py`, `run_nondividing_forecast.py`,
`review_nondividing_forecast.py`; tests: `tests/test_nondividing_forecast.py`.
Result SHA256:
`79cff213608b343a60bb44e67de1998679a1a5f4d9f3cc8ab035b8f5220a8623`.
