# Predivision forecasting baselines v1

## Fixed scope

Compare constant fluorescence continuation with linear predivision extrapolation
on the already registered raw-division development cohort. Use only NG-2/4/5/7,
with the same 201 eligible divisions, native observation indices, quality masks,
predivision baselines and two daughter-hour bins. No recomputation of eligibility,
new exclusions, alternative windows, clipping, interpolation, background removal,
fate labels or mechanistic fitting. Missing Histone would affect its companion
score only, not select the primary N/G cohort. Preserve all prior artifacts.

NG-1/3 remain reserved and NG-6 quarantined. This runner and its audit may open
only the four canonical development observation NPZ files from raw-division-v1.
No original MAT/NPZ recordings, treated arrays or original late outcomes are
needed. Earlier schema exposure of the reserved embryos remains disclosed.

Register protocol, configuration, implementation, tests and input hashes before
computing the new forecasting errors. Prior descriptive postdivision changes
were already inspected; this is a development comparison, not blind validation.

## Forecasts

For each event/channel, use only finite mother observations in [-2,0] hours,
where zero is the last observed mother frame. Keep the existing positive median
baseline B. Both daughters receive the same forecast, evaluated at each actual
native postdivision observation time in (0,2] hours.

1. Constant: predicted raw fluorescence is B at all future times.
2. Linear: fit an intercept and slope by unweighted ordinary least squares to
   the mother's raw observations against elapsed hours; extrapolate that line.
   No anchoring at the last point or at B, no slope regularization or clipping.

At least two distinct finite predivision times are required. With two points,
the line is exactly determined; label the count and do not hide its uncertainty.
If the existing eligible cohort cannot satisfy this, fail the comparison rather
than dropping events or changing to a fallback. Record coefficients and any
nonpositive predictions. Extrapolated negative values remain scored; they are
not physical concentration estimates. Both methods use the same observations.

## Scores and weights

At each daughter observation, define normalized residual

$$
e(t) = \frac{\widehat F(t)-F(t)}{B}.
$$

Primary loss is mean absolute residual. First average absolute residuals within
each daughter/hour bin; then average the two daughters equally. Keep separate
hour-1 and hour-2 scores; the combined event score averages the hours equally.
Average event scores within each embryo, then average the four embryo scores
with equal weights. Report each channel and embryo. The joint primary N/G score
is the equal mean of the NANOG and GATA6 scores; Histone is a companion only.

Report signed residual means under the same weights as a bias diagnostic.
Report constant-minus-linear paired loss difference (positive favors linear),
predivision sample-count distribution and nonpositive forecast counts. Do not
use a ratio when a denominator is zero. Do not use per-cell p-values, population
confidence intervals or a biological-validation threshold. Identify lower
empirical loss only; a tie is absolute difference <= 1e-12.

The comparison estimates conditional predictive error for observed, eligible
mother/daughter windows. Cohort eligibility depends on future coverage; it is
not an unconditional prospective prediction of division, survival or fate.
Events remain dependent within embryos. Unknown litter relatedness limits
population inference. Relative fluorescence errors remain sensitive to additive
background and reporter dynamics.

## Checks and decision

Synthetic tests: exact linear and constant signals, pre-only fitting, rejection
of future/duplicate/insufficient training times, prebaseline verification,
equal daughter/hour weighting, gain invariance and retained negative forecasts.
Independently reconstruct all forecasts with a separate linear algebra routine,
then recompute scores from saved observations and compare within 1e-12. Check
hashes, eligibility IDs, sample indices and the four-file access list.

Stop after the paired development comparison and a report. No new model fit or
reserved-embryo evaluation in this test. Use its findings to choose a simple
baseline for a subsequently registered observation-model test; acknowledge this
choice uses development data. If linear extrapolation fails to improve on
constant continuation, do not treat a more complicated fit as justified without
an explicit hypothesis and identifiability check. Numerical agreement is not
a successful biological prediction.
