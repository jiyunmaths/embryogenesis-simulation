# Same-time nondividing forecast control v1

## Question and frozen scope

Is the excess error of linear over constant continuation larger across division
than along uninterrupted cell tracks at the same recording time? Use only the
four development embryos NG-2/4/5/7, canonical raw observations and the registered
201 eligible target divisions. Preserve all prior windows, forecasts, quality
masks and exclusions. NG-1/3 remain reserved, NG-6 quarantined. No other array
inputs, new kinetics, parameter sweep, smoothing or amplitude-based matching.
This is a development association test, not a randomized causal intervention.

Pin protocol, implementation, tests and input hashes before calculating control
errors. No numerical results of this new comparison may select its match rules.

## Exact matching and control eligibility

For each target division, examine every cell observed at the target's last
mother frame in the same embryo. A structural control must have a single
uninterrupted path covering frames f-8 through f+8 (two hours either side).
Every link within this interval must advance exactly one frame, with a unique
parent and only one forward child; no division may be crossed. A division after
the last window node is outside this interval. Reject incomplete paths and any
quality-flagged window. There is no spatial, fate, signal-size, trend, or eventual
survival matching. The dividing target itself cannot qualify.

Match actual native observation times, not interpolated grid entries. For each
marker, select control pre-observations at exactly the target mother's finite
pre-observation frames. Its forecast is scored at exactly the target daughters'
finite observation frames in each hour. Require finite control values at all
requested times and a positive median prebaseline. Extra available control
observations are unused. A missing requested value invalidates that marker's
match; no imputation or fallback. A target-control pair is primary-eligible only
if both N/G markers match. Histone may be absent without changing the primary
pair set. Record missingness and baseline failures, never replace the source.

When target daughters have different sampling masks, apply the two original
half-weight schedules to the **same control cell's** observed trace. This exactly
matches temporal weighting; it does not create two biological control daughters.
Overlapping times refer to the same canonical observation. Record unique control
windows, target-control pair counts, reused windows and unique scored observations.
Do not count duplicated schedule entries as independent samples.

Use all eligible controls, with no top-k selection or best-error matching. Targets
with no controls are retained as unmatched. Do not extend the time window or
switch embryos to obtain a match. Compare division and control errors on the
same matched target subset; separately report how this subset differs in count
and original forecast error from the full 201-event cohort.

## Models, scores and hierarchy

Reuse the fixed median-constant and unweighted pre-only OLS forecasts, actual
native times, mother/control prebaseline scaling, unclipped predictions, separate
hour scores and equal hour weighting. The control baseline comes solely from its
own matched pre-observations. Keep the target's existing forecast scores exactly.

For each target, average eligible control losses equally. Then average matched
targets equally within embryo and embryos equally. Joint loss equally averages
NANOG/GATA6. Report individual embryos and marker/hour scores; no pooled-cell
p-values or population confidence intervals. Histone uses only targets with at
least one Histone-usable primary control and a usable target, with its own
reported denominators and paired target subset.

Define the linear penalty as L_linear - L_constant. The main contrast is

$$
E = (L_{\mathrm{linear}}-L_{\mathrm{constant}})_{\mathrm{division}}
  - (L_{\mathrm{linear}}-L_{\mathrm{constant}})_{\mathrm{control}}.
$$

Positive E means crossing division is associated with a larger linear penalty
under these matching rules. Report E for each marker and embryo, both hours and
combined; primary summary is the equal-embryo joint combined E. Count positive,
negative and tied embryo contrasts with tie tolerance 1e-12. If an embryo has no
matched targets, report that and omit its undefined mean with the denominator
explicit; do not silently claim all four embryos. No biological acceptance
threshold or proof of causality is attached to the sign.

## Audit and limitations

Synthetic tests verify complete uninterrupted paths, rejection of a division
inside the window, boundary conventions, exact timestamp selection, missing-value
rejection, unequal target schedules, future-amplitude independence of forecasts,
and equal target weights despite different control-pool sizes.

A separate audit reconstructs structural candidate sets and match eligibility
from graph edges and raw values, verifies every paired target/control schedule,
recomputes control forecasts with least squares and every aggregate contrast
within the existing 1e-12 absolute gate. Verify source hashes, unchanged target
scores and the four-array access list.

Selection uses future track coverage and missingness; dividing and nondividing
cells differ in cell-cycle phase and can differ in position, state and lineage.
Same embryo/time and sampling reduce some confounding but do not resolve it.
Optics, segmentation, reporter behavior and true regulation remain alternative
explanations. Raw fluorescence is not calibrated protein concentration. A control
window may be reused across targets; events and cells remain nested within embryo.
Prior descriptive/forecast exposure makes this a development test only.

Stop after assessment. If E is consistently positive, prioritize a division-aware
observation hypothesis over immediately fitting faster/slower GRN kinetics. If
not, investigate general forecast instability and sparse measurements instead.
Either route requires a separate fixed specification before any reserved-embryo
scoring. No new tests or mechanistic fits are automatically launched here.
