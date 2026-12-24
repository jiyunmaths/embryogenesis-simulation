# Most state selection follows the applied reception cue

11 November 2026. Saved-data, **post-hoc** diagnostic; zero new integrations.

The [evening review](../reviews/2026-11-11-claude-evening-updates-review.md) identified
an approximate cue-to-state rule that substantially sharpens the interpretation
of the qualified formation experiments. We independently reproduced it, then
saved a standalone diagnostic and verified its per-cell export. These are
previously inspected outcomes, not held-out predictions or a newly discovered
universal bifurcation threshold.

## Data and rules

Use the qualified composed n16 six-amplitude matrix, plus only n8/n32 from the
two-amplitude size comparison. Exclude zeros and do not duplicate n16. The BDF
primary data contain 120 random preparations and 2,112 cells per transport
context. They come from the same twelve seed families, paired across amplitudes,
sizes and transports. Cells are not independent replicates.

Evaluate the review's fixed rules without optimizing any new cut: predict
N-dominant if the cue gain is below 0.975 in the shared pool, or below 0.938 in
the local ring. Thus the deviations are -2.5% and -6.2%. The gain refers to the
finite pulse 0–10; after 10 all gains are one. Targets are the existing fixed
N-dominant activity band, not measured lineage labels.

| Context | Exact population counts | Misclassified cells | Cell agreement | N-containing preparations | Lowest-gain rank violations |
|---|---:|---:|---:|---:|---:|
| well_mixed | 101/120 | 25/2112 | 98.816% | 106 | 0 |
| local | 93/120 | 38/2112 | 98.201% | 55 | 11 |

A rank violation means the actual N-dominant cells are not precisely the
lowest-gain k cells, where k is their observed count. The shared pool has zero
violations in all 106 preparations containing that band. The local rule is less
exact, consistent with a role for neighborhood context; high accuracy alone
does not identify its causal mechanism.

For the shared pool at 3%:

| Cells | Actual mean N-dominant % | Predicted from saved gains % | Cell errors |
|---:|---:|---:|---:|
| 8 | 16.667 | 16.667 | 0/96 |
| 16 | 18.750 | 18.750 | 0/192 |
| 32 | 19.792 | 20.052 | 1/384 |

The cell-number result therefore needs no active composition-restoration
mechanism to explain its approximately similar fractions. A fixed gain cut
selects the tail of the imposed input distribution. Sample mean centering gives
marginal variance sigma^2(1-1/n), and larger populations also change gain extremes.
This describes the qualified outcomes; it does not prove that population feedback
is absent. Threshold exceptions at stronger cues and the difference between
local and shared contexts still leave a role for evolving ligand coupling.

The Gaussian-tail argument can be stated directly. Let $z_i$ be independent
standard-normal draws before sample centering, $n$ the cell count, $\sigma$ the
nominal amplitude, and $c=0.025$ the post-hoc shared-pool gain deficit. Then

$$
\operatorname{Var}(z_i-\bar z)=1-\frac{1}{n},
\qquad
\mathbb{E}\!\left[\frac{N_{\mathrm{pred}}}{n}\right]
=\Phi\!\left(-\frac{c}{\sigma\sqrt{1-1/n}}\right),
$$

where $\Phi$ is the standard-normal cumulative distribution function and
$N_{\mathrm{pred}}$ counts gains below $1-c$. At 3% amplitude, this predicts
expected fractions 18.65%, 19.47%, 19.86% for n=8,16,32. The finite twelve saved
families yield the separate empirical predictions in the table above. No
population-restoration law is needed for this approximate size consistency.
The centered gains are correlated, so the cells cannot be treated as independent
binomial trials even though the expected-fraction formula holds.

![Reception gain versus final N activity](images/gain-state.png)

## Interpretation and next test

The supported result is **nonlinear amplification of imposed temporary reception
differences into persistent regulatory profiles**. Do not infer spontaneous
identity selection, regulated proportions or two mature lineages. The majority
coactive population remains part of the result. A threshold measured for a pulse
during the initial rise from zero need not apply to another starting state,
pulse duration or cue distribution.

The previously recommended withdrawal-only removal assay is now low priority.
Its surviving coactive cells are nearly equal and the unforced uniform endpoint
is locally stable in the existing numerical diagnosis, making no recovery a
reasonable forecast. Near-equality is not exact permutation symmetry, however,
and this saved-data diagnostic adds no validated removal result. The review's
three-seed removal and cue-timing integrations remain exploratory forecasts.

The [bounded cue-timing comparison is now complete](cue_timing_assessment.md):
with the same gains and matched exposure, shared 3% formation falls 12/12→1/12
at uniform time 100 preconditioning. This establishes that the early descriptive
rule is preparation dependent. Full ligand and both transport contexts were
retained. The next candidate is persistent-cue removal,
with the withdrawn arm as a predicted control. Standing heterogeneity changes
the modeling assumption and is not adopted merely because it gives recovery.

## Reproducibility and limits

Source: `benchmarks/stage_response/formation_gain.py`. Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/formation-gain-diagnostic-v1`.
`registration.json` identifies source hashes, parent results and the review as
threshold origin; `cells.csv` contains all 4,224 cell observations; `result.json`
contains each preparation's observed/predicted count. Separate CSV counting
recovers 25 shared and 38 local errors. Parent/source hashes are verified, and the
figure was visually inspected for this report. The original immutable receipts
are preserved. The 115 focused tests include the diagnostic and timing wrapper.
No new threshold was fitted here and no predictive validation is claimed.
