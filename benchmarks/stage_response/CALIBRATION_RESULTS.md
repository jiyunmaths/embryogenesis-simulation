# Early calibration failed; repair the observation bridge before testing biology

The bounded conditional-calibration test completed in **308 seconds**. It does
not qualify the candidate for later-stage prediction. Four early litters supplied
26 endpoint embryos and nine untreated starting samples; no late-stage response
outcomes were read. There are no new developmental histories or production changes.

The most important finding is a problem with the calibration construction,
not evidence that another gene or a fate lock is needed. The intensity-to-state
mapping introduced for this test produces starting concentrations that cannot
arise from the model's usual bounded developmental starts. The soft observation
rule also imposes an artificial upper limit on the EPI fraction after relaxation.
These choices must be corrected before interpreting a failure mechanistically.

## Fit and conditional prediction

| Error in EPI fraction | Full-data fit | Leave-one-litter-out prediction |
|---|---:|---:|
| Largest initial-state error | 3.17 percentage points | 5.45 percentage points |
| Largest endpoint-arm error | **14.65 points** | **23.25 points** |
| Largest treated-minus-control error | **16.36 points** | **34.18 points** |
| Mean absolute treatment-effect error | 11.88 points | 14.87 points |

The declared individual-error limit was 10 points. The largest cross-validation
failure is the early `041114_R5` litter's treatment effect. The fitter used the
same kinetic constants and one time/drug/mapping parameter set across stages;
it did not assign separate fate rules or parameters to each litter.

Cross-validation is conditional on the excluded litter's untreated starting
intensities, with its labels and endpoints excluded from fitting. This is easier
than the planned stage-only late prediction. It does not qualify a model for
predicting unseen starting distributions from developmental stage.

Cross-validated effect error is 14.87 points for this candidate, versus 36.90
for zero response, 23.09 for a constant response fitted to the other three
litters, and **13.78 for a duration-only linear baseline**. The candidate does
not improve on the duration baseline. Four litters are too few for a general
accuracy or population-level biological claim.

[Comparison figure](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/calibration-v1/calibration.png)
shows litter-mean measurements, full-data fits and conditional withheld-litter
predictions. It displays corrected collection stages, not stage suffixes in
litter names; symbols are means, not confidence intervals.

## What is numerically established

The selected objective values, full predictions and all withheld-litter
predictions reproduce exactly from saved inputs and parameters. All 13 source
pins verify, and all 31 focused tests pass. These facts do not erase the
registered trajectory failures:

- **Two of 36 reference paths fail** the sampled log-state comparison. The
  maximum discrepancy is 0.002029 against 0.0001, involving very small expression
  values in the `032514_R4` validation fold (corrected collection regime R3).
- The maximum discrepancy in the scored endpoint fractions across LSODA,
  tighter LSODA, Radau and BDF is **2.44e-10**.
- Substituting Radau, BDF or tighter-LSODA endpoint fractions independently
  preserves both the training and cross-validation rejections. In particular,
  the maximum validation effect error remains 0.341762356 to the displayed digits.

Thus the candidate's failure on the scored fractions is reproducible, while
full trajectory qualification remains failed. No error threshold was relaxed.
The failed fixed-step and initial adaptive preflights are retained. No extra
solver-qualification study is needed to establish this candidate's poor endpoint
fit; a future corrected candidate still needs its own numerical checks.

## Why this is not a clean rejection of the biology

A post-fit diagnostic of the observation bridge found:

1. **Unreachable starting-state scale.** The fitted mapping puts 134 of 190
   sampled starting cells above N=alpha; its median N/alpha is 52.6 and maximum
   about 205,758. These cells are nested measurements, not independent replicates.
   For the fixed kinetics, dN/dt <= alpha-N. A trajectory started with N<=alpha
   cannot generate N>alpha without another mechanism or imposed initial condition.
   Conditioning on such large states is mathematically allowed, but is not a
   consistent initialization for the model's standard developmental history.
2. **Unstable fluorescence conversion.** The log-intensity-to-log-concentration
   slope for N changes from 3.95 in the full fit to 1.42–5.92 across omitted-litter
   fits. Univariate class medians are not a reliable absolute molecular scale.
3. **Observation ceiling.** For N<=alpha, the chosen soft EPI rule has an upper
   bound of 0.77843 even as G approaches zero. Its width was a modeling
   convention, not a measured classification-error distribution. The calibration
   data include a treated litter mean of 0.97411. The rule therefore prevents
   a relaxed, bounded population from representing a nearly pure EPI endpoint.
   This ceiling is a readout property, not a limit of the underlying hard
   marker criterion or a biological ceiling.

These diagnostics are explicitly post hoc. They do not replace the original
protocol or turn failure into acceptance. They identify design problems to
remove before another biological model is selected.

The central fit's rate is 0.1908 model units/hour and remaining signal 0.002416;
these are unqualified effective parameters, **not measured turnover or drug
potency**. The remaining-signal lower-bound fit lies within the prespecified
near-optimal loss increment, flagging weak constraint. Both expression gains
are close to the upper search bounds. Holding out litters changes the fitted
rate from 0.0344 to 0.3247, rather than supporting a precise conversion to hours.
The bounded searches do not prove that every parameterization fails.

Changing initial ligand stock by factors 0.5 or 2 changes endpoint fractions
by at most 0.000131; that assumption is not the main problem in this test.
Changing the observation width moves fractions by as much as 0.0641. Removing
the exact duplicated source row is reported separately and does not repair the
failed calibration. Full dynamic ligand was retained throughout.

## Decision and next test

Follow-up: the [bounded starting-sample observation test](OBSERVATION_BRIDGE_RESULTS.md)
is now complete and passes its measurement gates. It does not repair or replace
the failed response results above; time/drug calibration must still be repeated.

Keep all late outcomes closed. Do not add a commitment variable, modify the
regulatory kinetics or run new developmental simulations on this evidence.

The next test should validate a **bounded observation bridge** on the early
starting samples first: a continuous mapping into the model's reachable state
range, with a classification rule that can represent both nearly pure marker
populations. Fit or validate that mapping using early measurements only; do not
clip large concentrations after mapping or assign fixed cell identities. Report
initial-label reconstruction and omitted-litter transfer before fitting response
dynamics again. The physical time and drug-effect calibration must then be
repeated with this bridge, not reused from this failed attempt.

Even a successful conditional response fit would still require a stage-to-
initial-state model before the original metadata-only late benchmark can open.

## Evidence

Protocol and implementation: [CALIBRATION.md](CALIBRATION.md),
[calibration_protocol.json](calibration_protocol.json), [calibrate.py](calibrate.py).
Saved-data review: [review_calibration.py](review_calibration.py).
Mapping diagnostic: [diagnose_calibration_mapping.py](diagnose_calibration_mapping.py).
Data root:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/calibration-v1/`.
The root contains `result.json`, `review.json`, `mapping_diagnostic.json`, all
five objective traces, both optimizer starts for each fit, four boundary profiles
and the figure. Original benchmark sources and preparation remain unchanged.
