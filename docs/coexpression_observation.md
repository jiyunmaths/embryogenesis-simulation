# A measurement-aware coexpression scorecard

The next comparison should ask whether a circuit predicts the observed mixture
of marker profiles, including double-positive cells. It first needs an
observation law. Model activities are in arbitrary units, and a simulated
intermediate state is not automatically an experimentally classified
double-positive (DP) cell.

This bounded analysis prepares that comparison using only the existing early
Saiz calibration export. It does not fit a circuit, choose a noise amplitude or
open late Saiz or reserved NG-1/3 outcomes. The 9 November reviews and an earlier
exploratory diagnostic already inspected these calibration fractions and ranks.
The present registration freezes the scorecard and methods; it is not a new
independent validation dataset.

## The observable and its units

For each experimental embryo, count the author labels EPI, PRE, DP and DN and
divide each count by that embryo's number of ICM rows. Average embryos equally
within each litter, sampling point and arm; then average the four litter means
equally. Cells are nested observations. **The replication units are four
experimental litters**, not hundreds of independent cells or new simulated
histories.

The discriminating component is DP fraction, assessed with the complete
four-class vector. An apparent DP match should not hide an incorrect allocation
between EPI, PRE and DN. The endpoint treatment observable is the four-component
PD03_1-minus-Control difference within each litter. Published row counts are
retained for continuity; an exactly deduplicated sensitivity is also reported.
No classifier is refitted for that sensitivity.

The source fields are `TE_ICM`, `Xpoint`, `Treatment`, `Experiment`,
`Embryo_ID`, `Cell_ID` and `Identity.km`. Corrected-log marker channels are
`CH5.ebLogCor` for NANOG and `CH4.ebLogCor` for GATA6, matching the existing
observation bridge. These are processed fluorescence coordinates, not measured
intracellular concentrations.

Starting littermates and cultured endpoints use different classification and
normalization scales and are different embryos. Their DP fractions describe
two cross-sectional populations. Subtracting them does **not** measure a
same-cell DP-to-EPI/PRE transition, inheritance or a lineage-transition rate.
The endpoint treatment contrast has a more directly shared observation scale,
but it still compares separate embryos.

## What ranks can and cannot establish

The scorecard retains all-ICM Spearman correlations, within-author-class
descriptives, channel ranges and numerical tie sensitivity. Each class remains
in the composition vector even when it has too few cells for a meaningful rank.
A rank is unavailable with fewer than five cells, insufficient channel range,
undefined tied ranks or excessive sensitivity to declared near-tie collapsing.
Every such group is counted and explained; an unavailable statistic is never
replaced by zero.

An additional decomposition uses the **original all-ICM ranks**. Their normalized
covariance equals a within-class component plus a between-class component.
These components sum exactly to the pooled Spearman correlation. They differ
from re-ranking each class and averaging its Spearman coefficients. Because
the author classes were assigned using these marker channels, conditioning on
class is descriptive and can introduce selection and range restrictions. It is
not an independent validation target.

For the current two-gene equations with common kinetic parameters, positive
stationary states obey

$$
G_*(N)=\frac{K(\alpha/N-1)^{1/4}}{\sqrt{1+N^2}},\qquad 0<N<\alpha.
$$

This curve is strictly decreasing regardless of the local positive signal.
Distinct noiseless points on it therefore have inverse ranks. The theorem
does not establish biological fluorescence ranks after measurement noise,
processing or cell-specific parameter variation. It also does not prove a DP
fraction of zero: the meaning of "high in both" depends on a calibrated
observation rule. See [the constraint assessment](regulatory_constraint_assessment.md).

For the published De Mot comparator, the **three found roots** are inversely
ordered. The global positive-partial monotonicity argument applies to its
no-autoactivation ablation; adding self-activation changes that argument.
There is no general theorem here that all self-activating stationary states or
parameter sets must have rho = -1. Its verified intermediate stable root is a
model coexpression state, whose connection to an experimental DP label remains
unidentified. See [the comparator assessment](published_circuit.md#why-this-does-not-yet-resolve-inverse-ordering).

The earlier registered noiseless rank test remains seven evaluable mismatches
and one inconclusive comparison. The registered transient search still failed
its joint criteria. This diagnostic neither relabels those results nor uses
unspecified noise to declare agreement. Their biological interpretation is
conditional on their observation assumptions.

## Declared sensitivity illustration

A strictly inverse latent curve is sampled in two separated groups. Three
fixed independent-uniform marker perturbations are shown, including zero
perturbation. Their amplitudes are declared in the protocol and are **not**
estimated technical noise, fitted uncertainty or evidence of realistic noise.
They illustrate why monotone-scale invariance does not imply noise invariance.

For opposite separated rank blocks of sizes `m` and `n-m`, independent random
ordering within each block gives expected Spearman
`-3*m*(n-m)/(n*n-1)`. This is near -0.75 for balanced blocks. Truly exact
two-state tied values instead have rho = -1. The random-order toy requires
within-group variation; calling it a noiseless two-state prediction would be
misleading.

## Gate before comparing circuits

**Status: blocked on the measurement map.** No current-versus-De-Mot model
predictions are scored here. Before any clock-only comparison:

1. Freeze a justified law connecting each circuit's arbitrary activities to the
   measured channels, with unit conversions fixed independently of scored
   outcomes. Both circuits must use the same endpoint observation classifier.
2. Justify the separate starting-sample initialization map; do not assume the
   starting and cultured normalization scales are interchangeable.
3. Constrain observation uncertainty independently or state its remaining
   non-identification. No rank fitting gate is activated until its observation
   uncertainty model is identified and prospectively registered.
4. Freeze kinetics, treatment intervention and ligand law. Permit at most one
   global time conversion per model on declared training controls, followed by
   omitted-litter and treatment prediction. These early-data assessments remain
   exploratory; the late and reserved cohorts stay closed.

The proposed joint composition gate uses the existing 10-percentage-point
error scale: every class in every required litter/arm, and every within-litter
treatment contrast, must be within 0.10. Missing mapping is **blocked**, not a
model failure or pass. A later executable comparison must register its concrete
map, training rules and bounded clock search first. It gets one comparison and
one report, without another kinetic or noise rescue sweep.

## Reproduction

[Protocol](coexpression_observation_protocol.json),
[runner](../benchmarks/stage_response/coexpression_observation.py),
[tests](../tests/test_coexpression_observation.py).

The runner creates a new output directory and pins sources, this protocol and
the calibration file before scoring. It refuses overwrites and preserves the
first failure. No model solver is imported.

```bash
python -m pytest -q tests/test_coexpression_observation.py
python benchmarks/stage_response/coexpression_observation.py \
  --output /tmp/coexpression-observation-v1 --execute
```

The completed diagnostic report is `result.json`; its model comparison remains
blocked even when all input and arithmetic checks succeed. No scientific claim
or threshold is changed by successful execution of the scorecard.
