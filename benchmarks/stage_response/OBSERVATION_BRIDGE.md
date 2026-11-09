# Early-sample observation bridge: registered measurement test

This follows the rejected conditional calibration; it is a correction of its
observation assumptions, not a new test of the regulatory mechanism. The old
protocol, fit and failures remain unchanged. Freeze this protocol and source
hashes before fitting this candidate.

Use only the nine untreated starting ICM samples (190 cells) in the four early
calibration litters. Read the prepared calibration export and split metadata;
do not open late measurements, fit cultured endpoints, or use the author's
published cluster centers. The supplied `Identity.km` labels are themselves
products of an earlier pooled classification pipeline. Held-litter transfer
below therefore assesses agreement with these labels, not independent biological
validation. Starting and cultured fluorescence have different scales; a passing
starting-sample test does not qualify an endpoint measurement model.

Fit one axis-aligned rule: EPI if measured corrected log NANOG exceeds t_N and
corrected log GATA6 is below t_G. PRE, DP and DN remain in the non-EPI denominator;
we do not claim to reconstruct those three classes. Exhaustively search all
midpoint thresholds plus finite exterior thresholds. Minimize balanced binary
classification error, using equal litter weight, equal embryo weight within
litter, and equal cell weight within embryo before balancing the two classes.
Resolve equal minima by greatest minimum distance from either threshold to a
training measurement, normalized by the training channel range; then ascending
t_N, t_G. No stage-specific thresholds or outcome-adaptive model expansion.

Perform four leave-one-litter-out fits. Report each omitted litter's EPI-fraction
error (mean of embryo fractions), its sensitivity/specificity and all embryo
errors. Pooled out-of-fold classification uses the same nested weights; cells
are measurements, not independent replicates. Compare with the training mean
EPI fraction and a constant non-EPI classifier. Practical advancement gates,
fixed before fitting: every omitted-litter fraction error <=0.10 and aggregate
out-of-fold balanced accuracy >=0.80. Report individual-litter classification
metrics even if aggregate gates pass. Four litters are not population validation.

For each fitted rule, construct a family of bounded, monotone mappings:

$$
N=\alpha\,\operatorname{sigmoid}\left[
\operatorname{logit}(N_c/\alpha)+(x_N-t_N)/s_N\right],
\qquad
G=\alpha\,\operatorname{sigmoid}\left[
\operatorname{logit}(G_c/\alpha)+(x_G-t_G)/s_G\right].
$$

Here x denotes measured log fluorescence, alpha=10, N_c=0.8 x_M,
x_M=alpha/[1+(2K)^(-4)], K=0.9, and G_c is the model's homogeneous G
concentration. These are the existing hard EPI classifier's thresholds, not new
kinetic parameters. Use s_N and s_G independently equal to 0.25, 0.5 or 1 times
their training channel interquartile ranges (nine mappings). Zero IQR fails.
Widths change concentrations but not the hard class rule; labels cannot identify
them. In a later response fit these alternatives must be propagated or otherwise
identified, never presented as measured absolute concentrations.

Set initial shared ligand F=mean(N). For 0<=r<=1, the box 0<=N,G,F<=alpha
is forward invariant under the retained full-ligand kinetics: on the lower
faces derivatives are nonnegative; on the upper faces they are nonpositive.
Box membership is a necessary admissibility condition, **not proof that a
particular state is reachable from a zygote**. Require all nine mapped families
to stay in this box and exactly preserve the fitted raw classification. Check
that the unchanged hard readout admits fractions zero and one on bounded
synthetic populations. No trajectories or biological fate assignments are
generated in this test.

Stop after this measurement assessment. If it passes, design a new conditional
early response calibration with mapping uncertainty and the separate cultured
endpoint measurement issue explicit. If it fails, record the limitation; do
not automatically widen the classifier or change kinetics. Late evaluation
remains closed in either case.
