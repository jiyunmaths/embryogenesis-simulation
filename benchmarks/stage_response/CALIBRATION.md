# Conditional early-response calibration

This is the next test of the experimental-prediction milestone. Use only the
previously exported early calibration tables. Do not read the full source table
or any late-stage measurements. Retain the original benchmark and split unchanged.
The fit specification below is fixed before optimization. Code/reference tests
precede fitting, with no changes to limits after seeing fit outcomes.

## Question and scope

Can the existing intracellular kinetics reproduce early control and inhibitor
responses, given the distribution of expression in untreated starting
littermates? This conditional test is deliberately easier than predicting
response from stage metadata alone. Failure blocks late evaluation; success
still requires an initial-state/age model before the original metadata-only
late prediction is eligible. The sampled starting embryos are not the same
embryos followed to endpoints. Predictions marginalize over their observed
profiles rather than pairing unrelated cells.

Treat every measured ICM starting embryo as a separate well-mixed population.
Cells retain continuous N and G, and share one dynamic extracellular ligand F:

$$
\dot N_i=\frac{10}{1+(r F G_i/0.9^2)^2}-N_i,\qquad
0.1\dot G_i=\frac{rF}{1+N_i^2}-G_i,\qquad
0.1\dot F=\overline{N}-F.
$$

Here r=1 for control; one fitted r in [0.0001,1] applies to every treated
population. F has production and turnover and is integrated throughout; it is
not replaced by its steady value. Equal volumes, common exposure, fixed cell
number and mean secretion are reduced-model assumptions, not measured transport.
No contact reconstruction, mechanics, division, cell loss, differentiation lock
or stage-dependent material parameters are introduced. Any mismatch can arise
from these assumptions as well as from the intracellular equations.

A fitted k in [0.02,1] converts actual exposure hours into model time, t=k*h.
This is an effective kinetic conversion, not an independently measured clock.
The two additional fitted parameters are common fluorescence-to-concentration
multipliers for N and G, each in [0.5,2]. Alpha, K and both relative turnover
times retain the published comparator values. A bounded search of this model
family is not a theorem about every possible regulatory model.

## Observation bridge

The author's `identities.R` explicitly distinguishes acquisition scales for
starting littermates and cultured endpoints. Do not equate their raw intensity
values or interpret intensity as an absolute protein concentration. Use only
starting-sample corrected log intensities to initialize concentrations.

For each channel, map log intensity affinely into log concentration. Anchors are
median intensities of the author-labeled EPI and PRE starting cells. For N,
map their low/high medians to 0.05*alpha and 0.95*alpha; for G, to 0.25*G_star
and 4*G_star. G_star is the unchanged comparator's uniform-state G. Medians are
weighted so embryos within a litter and litters with that class contribute
equally. No clustering or published labels are refitted. The anchor targets
are modeling conventions, not experimental concentrations. Multiply by the
fitted common N/G gains, which do not differ by stage or treatment.

Convert a continuous state to a soft EPI readout with

$$
p_i=\operatorname{sigmoid}\!\left[\frac{\log(N_i/N_{\rm cut})}{w}\right]
\operatorname{sigmoid}\!\left[\frac{\log(G_{\rm cut}/G_i)}{w}\right].
$$

Use the project's N_cut=0.8*x_M and G_cut=G_star, with w=0.25 log units.
This smooth observation model avoids fitting discontinuous integer jumps. It
is not a probability of irreversible commitment. Also report the unchanged
hard EPI criterion, plus w=0.15/0.4 sensitivity without refitting. PRE, DP and
DN are retained in experimental denominators; this first objective fits EPI
fractions only and does not validate a four-class observation model.

F(0)=mean N is an explicit unmeasured initial-stock assumption. Repeat the
best fit at F(0)=0.5/2 times this value without refitting. Initial continuous
expression is measured conditionally; this assay does not test emergence from
a zygote or establish a stage-only initial-state generator.

## Loss, cross-validation and decision

For each litter, average fractions equally over starting embryos. Compare
with each arm's mean endpoint embryo fraction at its actual exposure duration.
The loss is the equal mean across litters of squared errors in initial EPI
fraction, control endpoint fraction and treated endpoint fraction. The
initial term constrains the observation bridge. The drug-minus-control effect
is reported but not counted again in the objective.

Optimize the four log parameters using the two prespecified differential-
evolution seeds, bounds and work limits in `calibration_protocol.json`.
Keep all searches and choose the lowest training loss without an adaptive
extension. Repeat with each litter's endpoints withheld. For these four folds,
refit the fluorescence anchors and parameters using the other three litters.
The excluded litter's untreated raw starting intensities are permitted as
prediction inputs; its labels and endpoints are excluded from fitting.
Thus these are conditional leave-one-litter-out checks, not the reserved
stage-only test. The four calibration litters also have distinct collection
dates, so these folds separate collection dates.

Require initial and each endpoint arm error <=0.10 and within-litter treatment
effect error <=0.10 for all four litters, both in the full fit and in conditional
cross-validation. These conservative pilot gates are numerical fractions,
not confidence-based biological equivalence. Report all discrepancies and
simple constant/zero-response baselines. Cells are never counted as independent
replicates; the model runs reuse nine starting samples from four litters.

For a coarse practical-identifiability screen, hold k or r at each of its two
search bounds and reoptimize the remaining parameters. A boundary fit within
0.0025 mean squared loss of the best fit flags weak constraint at that bound.
This is not a likelihood confidence interval; failures to find a boundary fit
do not prove identifiability. Report the parameters, both-search agreement and
all boundary losses rather than interpreting a single best rate as measured.

Reference-check the selected full fit and each fold prediction with independent
Radau and BDF integrations and a tighter LSODA tolerance. Require full sampled log-state
agreement <=1e-4 and EPI fraction discrepancy <=1e-4. The initial and endpoint
reference checks, positivity and no-clipping policy remain distinct from
experimental fit success. Also report duplicate-row, initial-stock and readout
sensitivity; sensitivity beyond 0.10 blocks promotion even if the central fit
passes. No automatic retries, altered thresholds, new kinetics or late scoring.

Save compact inputs, predictions, objective traces, source hashes and the result
on data4. Only a fitted conditional-response result is possible in this test;
`late_evaluation_allowed` remains false even if every check passes.

## Preflight correction, before fitting

The initial RK4 step 0.01 failed the prespecified extreme-state reference check
(maximum endpoint log error 0.00367 against 0.0001). The failed test output is
preserved in `calibration_preflight_initial.txt`. Reduce the optimization step
to 0.0025 before any parameter optimization; numerical limits are unchanged.
Disable Numba disk caching for this standalone script to avoid import-alias
cache incompatibility between pytest and execution. Four independent
cross-validation folds may run on four one-thread CPU workers; no GPU is used.


The reduced fixed step also failed before fitting: the extreme-state check
still had log error 0.000803, and actual calibration starting profiles reached
0.0482 disagreement at a fixed preflight parameter point. Preserve those
outputs and the trial implementation as `calibration_preflight_refined.*` and
`calibration_fixed_step_preflight.py.txt`. Abandon the fixed-step optimization
shortcut. The fitter now uses adaptive LSODA (rtol=1e-8, atol=1e-10), with
Radau/BDF and tighter LSODA checks at the selected fits. No parameter fit or
late evaluation occurred during these solver preflights. No solver tolerance
or experimental acceptance margin has been relaxed.


The first LSODA tolerance gave one sampled log discrepancy 0.00010494 against
0.0001 (fraction discrepancy only 2.1e-11). Preserve that preflight separately.
Before fitting, tighten optimizer tolerances to rtol=1e-10, atol=1e-12; its
sensitivity reference uses another 100-fold tightening. Radau/BDF tolerances
and all error gates remain unchanged. Execution requires a passing preflight
for the exact code and configuration hashes.
