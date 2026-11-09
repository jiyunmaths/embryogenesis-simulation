# Shared postdivision adjustment: registered development test

## Question and boundary

Can a shared reporter/hour adjustment transfer across development embryos and
improve constant mother-baseline continuation? This follows the completed
division and nondividing forecast comparisons. Those development summaries
already informed model selection: leave-one-embryo-out (LOEO) performance here
is development cross-validation, not untouched external validation.

Use only NG-2/4/5/7 canonical raw observations and their frozen division-event
ledgers: all 201 primary-eligible events, not the 196 matched-control subset.
Keep NG-1/3, NG-6, treated recordings and the original late evaluation closed.
Previous schema exposure of NG-1/3 remains disclosed. No kinetic fitting,
normalization using future extrema, cell-fate labels, or GPU runs.

## Frozen model and estimator

For event e and reporter m, B is the existing positive median of raw mother
observations in the two hours before division. In postdivision hour h, predict

$$\widehat F_{e,m,h}=B_{e,m}(1+\delta_{m,h}).$$

Constant continuation is the unchanged delta = 0 reference. Learn two offsets
per reporter (hours (0,1] and (1,2]); Nanog and Gata6 are primary, Histone is an
independent companion. This is a piecewise constant observation forecast,
not a cytokinesis mechanism or an estimate of gene-network resetting.

For each omitted embryo, train on the other three only. Within a reporter/hour,
take the weighted median of training relative observations F/B - 1. Each embryo
has weight 1/3; its events share that weight equally; each daughter has half an
event's weight; native observations within that daughter's hour share equally.
This minimizes training MAE under the scoring hierarchy. Use exact rational
weights and the midpoint when an interval of weighted medians exists. No
cross-hour smoothing, trend, clipping, tuning or embryo-specific adjustment.
Record all learned offsets, counts, objective values and prediction positivity.

Score abs(prediction - observation)/B, averaging observations within each
daughter/hour, daughters, hours, events within embryo, then embryos equally.
The joint endpoint weights Nanog and Gata6 equally. Retain signed bias, each
hour, reporter and embryo; events are nested, not independent replicates.

## Decision before seeing this test's effects

Development advancement requires (tolerance 1e-12): strictly lower aggregate
joint MAE, no omitted embryo's joint MAE increased, and neither primary
reporter's aggregate MAE increased. This is a consistency screen, not a
statistical significance test or an externally calibrated biological threshold.
Report effect sizes even on failure. No automatic evaluation-set opening or
kinetic change follows either outcome. Failure keeps the constant reference;
success permits freezing a separate reserved-evaluation protocol.

## Verification and provenance

Register source/config/test hashes and the passing synthetic-test count before
opening the four canonical observation arrays. Verify earlier result reviews,
artifact hashes and expected eligibility. Preserve earlier files unchanged.
Tests cover hierarchy weighting, offsets, gain invariance, excluded-embryo
leakage, degenerate medians and invalid inputs. A separate audit reconstructs
training distributions and all forecasts from raw rows; certifies each offset
as a weighted-absolute-loss minimizer; reproduces scores, the gate and constant
predictions; and checks hashes and the four-array access declaration. Numerical
acceptance is distinct from predictive or biological acceptance.
