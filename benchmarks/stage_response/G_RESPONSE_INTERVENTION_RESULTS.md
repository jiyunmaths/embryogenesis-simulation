# Slower G changes marker ordering but worsens the joint fit

The controlled intervention is complete and numerically qualified. Increasing
G response time from 0.1 to 1 improves marker-correlation agreement in seven of
eight early litter/arm comparisons, but worsens cell-fraction error in all eight.
**Slower G alone does not repair the joint mismatch at the frozen fitted settings.**

This is a paired mechanistic sensitivity test, not a new fit or an unfitted
experimental prediction. Four experimental litters are the comparison units;
the nine initialized embryo populations, two arms, three solvers and sampled
time points are not additional independent litters. Late outcomes remain closed.
See the preregistered [protocol](G_RESPONSE_INTERVENTION.md).

## Intervention and numerical qualification

Only tau_G changed. Initial states came directly from the previous full-fit
reference arrays. The clock (0.00865752), remaining drug reception (0.273842),
mapping widths (1,1), alpha=10, K=0.9, tau_F=0.1, dynamic ligand, readout cuts and
exposure durations stayed fixed. The altered system received no compensating
clock extension or parameter refit. The intervention therefore tests the effect
of slowing G at the same exposure time; it does not exclude all slower-G models
with independently calibrated settings.

Cached qualified baseline arrays were preserved exactly. The new branch used
54 integrations: nine initial populations, two arms and LSODA/Radau/BDF.
All state, fraction and rank gates pass at endpoints and throughout the 13
sampled times. Maximum state discrepancy /alpha is 3.21e-10, below 1e-7.
An independent review reconstructed 1,404 solver/time samples across both
branches, verified 13 pinned inputs and confirmed the frozen settings.

Nine tests passed (four new intervention tests and five source-feasibility
tests). The independent review initially required bitwise-identical solver
outputs at t=0; cached methods differ there by at most 1.78e-15 from floating
point interpolation. The review now permits only eight machine epsilons times
alpha for this output check. The initial input is copied directly, cached
baseline arrays remain bitwise identical to their source, and no scientific
acceptance limit or trajectory was changed. Runtime was 6.14 seconds, excluding
review. No job remains running for this test.

## Measured effects

The table compares the same full-fit early data in both branches. Fraction
errors are percentage points. Correlation errors use Spearman rho units.

| Endpoint measure | tau_G=0.1 | tau_G=1 |
| --- | ---: | ---: |
| Mean absolute arm-fraction error, eight litter/arm pairs | 6.36 | 43.57 |
| Largest absolute arm-fraction error | 9.95 | 81.16 |
| Mean absolute treated-minus-control effect error, four litters | 12.72 | 31.79 |
| Mean absolute marker-correlation error, eight pairs | 0.2097 | 0.1574 |
| Largest absolute marker-correlation error | 0.3569 | 0.3745 |
| Worst normalized fraction/effect discrepancy | 1.3537 | 8.1161 |
| Worst normalized correlation discrepancy | 1.7845 | 1.8725 |
| Joint discrepancy, acceptance <=1 | 1.7845 | 8.1161 |
| Litters passing all endpoint constraints | 0/4 | 0/4 |

These are full-fit descriptive errors, **not** the previous omitted-litter
scores. In particular, the baseline effect MAE here is 12.72 points; the earlier
11.62-point figure came from four separately fitted omitted-litter predictions.
A lower average correlation error does not pass the worst-case criteria.

| Litter | Control EPI fraction, baseline → slow G | Treated EPI fraction, baseline → slow G | Absolute treatment-effect error, baseline → slow G (points) |
| --- | ---: | ---: | ---: |
| 032514_R4 | 0.4245 → 0.3338 | 0.4615 → 0.3338 | 12.38 → 16.09 |
| 041114_R5 | 0.3188 → 0.0313 | 0.8875 → 0.1625 | 11.93 → 55.68 |
| 051514_R3 | 0.4599 → 0.0167 | 0.8262 → 0.0690 | 13.54 → 17.86 |
| 072814_R3P | 0.3864 → 0.1250 | 0.9129 → 0.1458 | 13.02 → 37.55 |

The measured early EPI fractions do not change. Historical source suffixes in
these identifiers are not stage assignments; the corrected Regime field remains
the source for stage.

All eight litter-mean correlations become less negative. Seven move closer to
their observed targets. The exception is the 041114_R5 control: rho changes
from -0.6554 to -0.2296 against an observed -0.6041, overshooting the measured
association. This increases the maximum rank error even while its overall mean
falls. All eight fraction comparisons and all four treatment-effect errors
worsen. The required simultaneous improvement of both worst errors fails.

## What this establishes, and what it does not

The G response time causally changes model trajectories and marker ordering
under this isolated intervention. Relaxing the imposed fast response can weaken
the overly inverse association, but it also changes the fraction response much
more severely. The hypothesis that simply slowing G would fix both observables
is not supported at these frozen settings.

Changing tau_G leaves the algebraic steady-state equations unchanged; it does
not imply unchanged transient dynamics or attractor stability. No attractor
stability analysis or long-time convergence claim is made in this test.
Likewise, this comparison does not determine a real GATA6 response time, prove
that the whole regulatory model class fails, or justify arbitrary measurement
noise. The observation mapping, shared-ligand assumption and omitted biological
processes remain possible sources of mismatch.

## Decision

Close this registered intervention. Do not automatically sweep tau_G or adjust
the clock after seeing the result. Further parameter tuning needs independent
constraints: first identify which response times, fluorescence-to-activity
mapping features and measurement-noise bounds can be supported by independent
experiments or source assay metadata. Use that evidence to specify a justified
model/observation revision and its calibration test. The current reduced assay
has not earned a late-stage prediction evaluation, and no late outcomes should
be used to choose that revision.

## Artifacts

Runner: [g_response_intervention.py](g_response_intervention.py).
Review: [review_g_response_intervention.py](review_g_response_intervention.py).

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/g-response-intervention-v1/`.
Contains registration, both branches' solver arrays, paired observations and
errors, time-resolved diagnostics, final result and independent review.

Result SHA256: `2311d54751213b96a97af846d3f33c6399ed17e6e3f428ae9b5a35479f2f267f`.
