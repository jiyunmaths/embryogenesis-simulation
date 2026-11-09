# Early cultured endpoint observation test

Freeze this protocol and implementation hashes before fitting. Use only the 26
prepared early endpoint embryos from four calibration litters/four collection
dates, with Control and PD03_1 arms. Starting samples, other drugs and later-stage
measurements are excluded. This is a measurement test, not a new dynamics fit.

Fit on **untreated Control cells only**, omitting one entire litter at a time;
evaluate both arms of the omitted litter. No withheld labels or treated labels
enter threshold/centroid fitting. Also report an all-control fit descriptively.
Use author Identity.km, retaining PRE, DP and DN in the ICM denominator. Those
labels came from an earlier pooled classification procedure; cross-validation
here measures agreement with that procedure, not independently adjudicated fate.
Never import the author's cluster centers or assume starting and cultured
fluorescence share a scale.

Two models are specified in advance; do not choose a winner to revise the target:

1. Primary: the existing rectangular EPI rule (high corrected log NANOG,
   low corrected log GATA6). Fit by exhaustive balanced binary error minimization
   and the same deterministic margin tie-break as the starting bridge.
2. Comparator: joint two-marker nearest class centroid for EPI, PRE, DP, DN.
   Use each training channel's pooled IQR for distance scaling. Compute each
   class center with equal-litter/equal-embryo/equal-cell base weights,
   renormalized within that class. Fit only classes actually present; absent
   classes are explicitly unsupported, not assigned synthetic centers. Break
   distance ties in fixed EPI, PRE, DP, DN order. This comparator evaluates
   measurement geometry, not simulated cell identities.

Report binary EPI sensitivity/specificity and balanced accuracy for each arm,
all per-embryo and per-litter arm errors, and treated-minus-control error. Weight
litters equally and embryos equally within each litter/arm. Report the joint
classifier's complete confusion table, per-class recall and unsupported classes;
do not treat cells as independent experimental replicates. Include a non-EPI
binary baseline and the training-control mean fraction applied to both arms.

Primary measurement advancement requires every omitted-litter arm and effect
error <=0.10, and each arm's combined out-of-fold balanced accuracy >=0.80.
Score the comparator by the same binary criteria but separately: it cannot
retroactively rescue the primary gate. No four-class validation gate is claimed.
These are practical criteria, not uncertainty intervals or biological validation.

Keep the exact duplicate source row in the primary analysis. Detect conflicting
duplicate IDs and fail. Refit the entire measurement analysis after removing
exact duplicate rows, and report its sensitivity separately.

For the rectangular rule, quantify endpoint sensitivity to a +10% model N cut
under each previously declared bounded mapping width. Pull back the change to
raw fluorescence through the sigmoid mapping; do not call a 10% change in
model concentration a 10% fluorescence perturbation. Report fraction changes
relative to each nominal classifier, rather than calling this an instrument
noise estimate. This mapping remains hypothetical.

Explicitly test non-identification: for N/G concentration cuts independently
multiplied by 0.9, 1, 1.1 and width factors independently 0.25, 0.5, 1, re-anchor
the bounded mapping at the same fitted raw thresholds. All 81 choices must
remain bounded and preserve the same nominal marker classification. This is
the algebraic freedom to change concentration calibration while preserving
labels, not 81 experimentally supported concentration measurements. If the
rule transfers, that result still cannot identify its absolute N/G cuts.

Stop after classification, the declared duplicate/readout sensitivities and
saved-data reconstruction. No dynamics refitting, new mechanism, GPU run,
late-outcome score, or automatic classifier expansion follows.
