# Early predictors of later chemical roles

**The initial chemical fluctuations, propagated through the full contact
network, are informative about later relative chemical roles. The tested
individual geometry and polarity attributes provide little predictive value
across histories at this parameter point.** Sisters generally develop
contrasting roles rather than matching ones. These are exploratory associations
within three existing histories, not causal selection rules or biological
identities.

[Analysis specification](cell_role_predictors.md),
[configuration](cell_role_predictors_config.json),
[assessment data](cell_role_predictors_assessment.json),
[separate numerical audit](../archive/study-reviews/2026-10-26-cell-role-predictors/review.json).
All simulation data were reused; no GPU job, new history or new integration
was needed. New derived data are in
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/cell-role-predictors`.

## What was predicted

Measure attributes at physical t=18, when log-activator SD is only
0.0019–0.0036 and no declared pattern has formed. Predict each cell's mean log
activator relative to its contemporaneous cell mean during t=54–78. Repeat
with t=234–258 for maintenance. These are continuous relative activities,
not a prescribed high/low identity switch. Cells do not divide during either
outcome window.

Fit on two histories and hold out the third, including all its cells and
mechanical branches. The four contexts are nested; two source clocks are
numerical checks. There are **three independent histories**. All 22 fixed
models are reported below, with no hyperparameter tuning. The known prior
results make this an exploratory reuse of data, not a blinded test set.

## Chemistry and the contact network predict better than scalar geometry

The theory-based predictor advances the uniform-state linearization for a
fixed 12 units on the initial conservative graph, starting from the actual
small activator/inhibitor fluctuations. It uses no future geometry, onset
time or labels. A single amplitude coefficient is fitted on the other two
histories, so this is a **scaled linear forecast**, not a parameter-free
prediction of the later nonlinear concentrations.

| Held-out history | Initial chemistry R² | Scaled graph forecast R² | Forecast rank correlation | Forecast balanced role accuracy |
| --- | ---: | ---: | ---: | ---: |
| 1101 | 0.447 | 0.338 | 0.784 | 92.3% |
| 1102 | 0.266 | 0.377 | 0.769 | 100.0% |
| 1103 | -0.011 | 0.384 | 0.673 | 78.1% |

R² compares squared error with predicting zero relative activity; negative
values mean worse than that baseline. Rank correlation is averaged over four
contexts. Role accuracy averages high/low recalls, then contexts, using a
0.1-log-unit deadband. One history1101 formation cell/context is unresolved;
the other contexts have no exclusions. At deadband0.05 the history1101 forecast
accuracy is90.9%; the other two histories are unchanged. At0.2 the primary
accuracies are unchanged. Accuracy is descriptive, not a binomial population
estimate from independent cells.

The forecast has positive held-out R² in all three histories, while the
initial-chemistry regression transfers poorly to history1103. It does **not**
beat that baseline in amplitude R² for history1101. Adding both chemical
covariates to the forecast also fails to improve every history. This variability
and the modest R² show that much nonlinear outcome amplitude remains unexplained.
The secondary maintenance forecast has R²0.335,0.390,0.364 and balanced accuracy
94.1%,100%,78.1%, respectively.

Across both windows and all held-out histories, the nine individual geometry,
surface, polarity and unsigned spectral-loading models have R² between
-0.021 and 0.005. None adds a consistent
improvement to the initial-chemistry baseline across all three histories.
This rules out a useful **simple linear predictor in this screen**, not geometry
as a mechanism or a nonlinear joint relationship. The graph forecast itself
uses geometry through transport. Unsigned growing-subspace loadings describe
where modes have support; they cannot specify the sign of a chemical fluctuation.
All initial graphs support eight or nine growing modes.

![Held-out prediction comparisons](../archive/study-reviews/2026-10-26-cell-role-predictors/predictors.png)

## Sisters often separate into different chemical roles

The ratio below compares mean squared differences within sister pairs against
all nonsister pairs, first within each context and then averaging the four
contexts. One means equal differences; greater than one means sisters are
more dissimilar. Parent IDs are categorical relationships, never ordinal
regression covariates.

| History | Initial ratio | Formation ratio | Maintenance ratio |
| --- | ---: | ---: | ---: |
| 1101 | 1.500 | 1.844 | 1.887 |
| 1102 | 1.282 | 1.989 | 1.992 |
| 1103 | 1.428 | 1.974 | 1.985 |

An additional descriptive count, calculated after the registered fits, finds
seven of eight sister pairs in opposite resolved roles in every history1101
formation context, and eight of eight in every history1102/1103 formation
context (deadband0.1). During maintenance, history1101 has eight opposite pairs
in feedback-off and tension/adhesion, and seven in polarity/full; the other
two histories retain eight. These nested pairs are not extra histories.

**The preparation already favors daughter differences:** the division rule
adds compensating, amount-preserving fluctuations to the two daughters,
and sister dissimilarity is already elevated at t=18. Nearby sisters also
share a network context. This analysis does not separate partition noise,
contacts and reaction amplification. It is not evidence of inherited cell
identity: there is no further division after the pattern forms. Before an
inheritance claim, compare post-pattern daughters against appropriate
noise-partition and neighborhood controls.

![Sister differences](../archive/study-reviews/2026-10-26-cell-role-predictors/sisters.png)

## Numerical checks and limits

Seven software tests cover conservative mass weighting, permutation behavior,
sign/degenerate-basis invariance, exposure, outcome centering, training-only
scaling and held-out-outcome isolation. All72 consumed files match accepted
source hashes:48 compact histories and24 initial checkpoints. No full-field
checkpoint was copied. Each initial surface stack was extracted once; the
audit reread three selected fine polarity starts, one per history, to check
the surface calculation independently.

The separate NumPy/SciPy audit imports no predictor or simulation module.
It reconstructs all48 outcome windows and24 compact feature sets, checks
264 fitted comparisons using augmented least squares, uses generalized
mass-weighted eigenproblems and an alternative matrix exponential, and
recomputes role scores and sister ratios. The three surface checks use an
independent finite-difference stencil. All audit discrepancies are below
1.1e-14. The diffuse exposed area remains an operational estimate; this
agreement does not qualify it as exact physical surface area.

Both clocks agree on every relative-role classification at all three deadbands.
The largest outcome discrepancy is 0.00126708 log units (<0.01);
the largest held-out R² discrepancy is 3.78608e-05 (<0.02).
The extraction took 109.0s, fitting 1.0s,
and the separate audit 28.1s. These checks validate the
calculation, not population generality. All four mechanical contexts remain
nested within each of the three histories.

## All prespecified regression comparisons

Fine-clock held-out R². Each column excludes its whole indicated history from
training. `chemistry plus` adds only that single attribute to the two initial
chemical covariates. Zero predictions abstain from high/low assignment; their
role score is not used as a chance classifier.

| Model | Formation1101 | Formation1102 | Formation1103 | Maintenance1101 | Maintenance1102 | Maintenance1103 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zero | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| initial chemistry | 0.447 | 0.266 | -0.011 | 0.447 | 0.281 | -0.041 |
| degree | -0.013 | 0.004 | 0.005 | -0.014 | -0.003 | -0.003 |
| chemistry plus degree | 0.432 | 0.274 | -0.010 | 0.430 | 0.280 | -0.040 |
| log strength | -0.018 | 0.002 | 0.003 | -0.017 | -0.005 | -0.007 |
| chemistry plus log strength | 0.429 | 0.276 | -0.008 | 0.427 | 0.281 | -0.040 |
| log volume | 0.001 | -0.002 | 0.002 | 0.000 | 0.000 | -0.007 |
| chemistry plus log volume | 0.445 | 0.267 | -0.004 | 0.442 | 0.281 | -0.043 |
| unstable loading | -0.010 | 0.004 | 0.004 | -0.010 | -0.003 | -0.002 |
| chemistry plus unstable loading | 0.434 | 0.274 | -0.009 | 0.433 | 0.280 | -0.040 |
| polarity magnitude | -0.004 | 0.000 | -0.008 | -0.004 | -0.001 | -0.003 |
| chemistry plus polarity magnitude | 0.447 | 0.259 | -0.054 | 0.447 | 0.278 | -0.073 |
| radial alignment | -0.017 | 0.001 | -0.001 | -0.015 | -0.003 | -0.019 |
| chemistry plus radial alignment | 0.434 | 0.273 | -0.003 | 0.431 | 0.281 | -0.044 |
| radius | -0.021 | 0.000 | 0.001 | -0.018 | -0.008 | -0.010 |
| chemistry plus radius | 0.431 | 0.273 | -0.010 | 0.429 | 0.279 | -0.040 |
| exposure proxy | -0.019 | 0.002 | 0.004 | -0.018 | -0.006 | -0.006 |
| chemistry plus exposure proxy | 0.426 | 0.277 | -0.008 | 0.425 | 0.281 | -0.039 |
| log free area | -0.015 | 0.003 | 0.004 | -0.014 | -0.003 | -0.006 |
| chemistry plus log free area | 0.429 | 0.276 | -0.006 | 0.427 | 0.282 | -0.039 |
| linear forecast | 0.338 | 0.377 | 0.384 | 0.335 | 0.390 | 0.364 |
| chemistry plus linear forecast | 0.261 | 0.379 | 0.237 | 0.250 | 0.390 | 0.179 |

## Decision

Accept this bounded exploratory analysis and stop the predictor grid. The next
planned decision is **transport interpretation**: compare the existing
area/distance conductance with membrane-limited conductance, matching a
reference transport timescale before frozen formation screens and selected
moving checks. Preserve the sister-noise confound as a required control for
future inheritance experiments. No new long simulation is launched here.
