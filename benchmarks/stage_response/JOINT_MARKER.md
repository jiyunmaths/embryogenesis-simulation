# Frozen-fit joint-marker ordering test

## Question and scope

Does the already fitted, reduced shared-ligand regulatory model reproduce the
within-embryo association of NANOG and GATA6? This observable was not optimized
in the response fit. Use only the frozen **omitted-litter** fits and their saved
LSODA/Radau/BDF endpoints from `bounded-response-v1`, and the prepared early
experimental endpoint table. No new integration, fitting, label classifier,
kinetic parameter, or late-stage outcome is allowed. Register source/input
hashes before computing experimental correlations.

This is an additional early-data structural diagnostic after the fraction-fit
failure, not a blind discovery, new independent experiment or late prediction.
The model here has one evolving shared ligand per starting-embryo population;
the result must not be generalized automatically to the spatial developmental
model. The experimental endpoint embryos are different individuals from the
untreated starting samples. There is no cellwise or embryo-paired matching.

## Observable and aggregation

For each experimental endpoint embryo, calculate Spearman correlation between
corrected-log NANOG (`CH5.ebLogCor`) and GATA6 (`CH4.ebLogCor`) over all ICM cells,
including EPI, PRE, DP and DN. Do not condition on author marker labels. Use
average ranks for exact ties. For each frozen modeled endpoint, calculate the
same quantity between N and G, primarily using Radau. Strictly increasing,
marker-specific recalibration preserves ordinary Spearman ranks; unknown
absolute concentration cuts are therefore unnecessary.

Require at least five cells and nonconstant experimental channels (range
>1e-12 corrected-log units, a numerical rather than instrument resolution).
Compute mean correlations over embryos within each litter/arm separately for
model and experiment. The modeled means use available starting-embryo
trajectories; experimental means use observed endpoint embryos. Report every
embryo, sample size, raw correlation and exclusion reason. Four litters/four
collection dates are the independent units, not cells or simulation arms.

The descriptive comparison budget is absolute litter/arm error <=0.20 in rho
for all eight pairs. This is a practical diagnostic, not an experimental
equivalence margin. Report signed discrepancies, arm-wise mean absolute error,
and treated-minus-control association change. Compare with zero association
and a fixed rho=-1 baseline. A failure rejects the frozen model-plus-observation
prediction at this observable, not every kinetic or noise parameterization.

## Numerical ranks and missing information

For modeled profiles, require both channel ranges/alpha >1e-5 and at least five
cells. Compare all three saved solvers: the range of their raw correlations must
be <=0.02. Also collapse near-ties within an absolute span of 1e-7*alpha using
sorted blocks anchored at each block's smallest value (no transitive chaining);
assign average ranks within each block. Require raw versus collapsed correlation
difference <=0.05 for each solver. This concentration-based tolerance is a
numerical diagnostic, not an assertion of arbitrary nonlinear-calibration
invariance for tolerance-collapsed ranks. Never clip or jitter profiles to make
correlation defined. Preserve failing correlations descriptively.

A litter/arm is evaluable only if **all** its modeled starting trajectories and
observed endpoint embryos qualify. Otherwise mark that comparison inconclusive;
do not silently drop difficult embryos or replace undefined rho with zero.
Global acceptance requires all eight comparisons evaluable and within budget.
Report numerical qualifications separately from observational discrepancies.

## Sensitivities and uncertainty

Keep the known exact source duplicate in the primary estimate and remove it
in a separate sensitivity without changing any model prediction. Conflicting
duplicate IDs fail input loading. Exact tied fluorescence values receive
midranks; no arbitrary expression noise is added.

As a finite-cell-count sensitivity, sample eight cells without replacement from
each eligible modeled or experimental embryo, 256 times, seed 12081. Use a
separate reproducible generator for each profile. Embryos with fewer than eight
cells are unavailable for this sensitivity. Report mean valid correlation and
undefined draw count; do not hide degenerate draws. Aggregate only complete
sensitivity groups. This is a sample-size diagnostic, not technical-noise
calibration or independent replication.

For arm-wise MAE, bootstrap the four entire paired litter records 10,000 times,
seed 12082, preserving both arms. Report percentile intervals only when all
comparisons are evaluable. They are descriptive with four clusters and do not
include parameter-fit uncertainty; do not treat them as population validation.

Measurement noise, channel cross-talk, within-embryo normalization and unmodeled
biological variation can alter ranks. No technical replicates or independently
measured noise model are available in this assay. Rank invariance does not remove
these effects. A deterministic mismatch cannot identify its cause or prove that
the underlying gene circuit is absent; uncalibrated noise also cannot be invoked
as evidence of agreement. Do not fit noise after seeing the discrepancy.

Stop after saved-data comparison, declared sensitivities and independent metric
reconstruction. Preserve the earlier fraction-fit failure and all late outcomes.
